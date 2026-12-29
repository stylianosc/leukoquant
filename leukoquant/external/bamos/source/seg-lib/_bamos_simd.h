// [leukoquant] SIMD versions of the CPU hot loops, with exactly the arithmetic of the scalar code.
//
// Every operation of these loops is an IEEE add, multiply, subtract, convert or (for expf) fused multiply-add, and
// SIMD lanes do each of them with the same rounding as the scalar instruction. So computing four or eight voxels at
// once gives, voxel by voxel, the same bits as the scalar loop. Products and sums are written as separate
// _mm256_mul/_mm256_add (never fused) where the scalar code is not fused, so no compiler contraction can change them.
// Each function has a scalar reference (…Scalar) that is the code it replaces; test_bamos_simd compares the two
// bit for bit, and the exp function over all 2^32 inputs.
// The version is chosen at run time, so one binary runs everywhere with the same results:
//   AVX2 and FMA (Intel Haswell, 2013, and later)     everything below at full speed
//   AVX only (Sandy Bridge and Ivy Bridge, 2011-12)   the same loops, and an exp without fused operations (ExpAvx)
//   neither                                           the scalar loops and the scalar exp without fused operations
#ifndef _BAMOS_SIMD_H
#define _BAMOS_SIMD_H

#include "_bamos_expf.h"
#include "_bamos_logf.h"

#include <cstdlib>

#if defined(__GNUC__) && defined(__x86_64__)
#include <immintrin.h>
#define BAMOS_SIMD_AVX2 1
// Mahalanobis, MulAdd, MrfRow and ExpAvx need no more than AVX, and are compiled WITHOUT the FMA instruction set: with it
// enabled, GCC (which contracts a*b+c by default) would fuse their separate _mm256_mul/_mm256_add and change the bits.
// Only ExpAvx2, which fuses exactly where glibc's expf does, gets the FMA target.
#define BAMOS_AVX_TARGET __attribute__((target("avx")))
#define BAMOS_AVX2_FMA_TARGET __attribute__((target("avx2,fma")))
#endif

namespace bamos_simd {

enum Level { kScalar = 0, kAvx = 1, kAvx2 = 2 };

// What this CPU offers. BAMOS_NO_SIMD=avx2 limits it to AVX and any other non-empty value to the scalar loops, to check or
// time those versions on a newer CPU.
inline Level CpuLevel() {
#ifdef BAMOS_SIMD_AVX2
    static const Level Best = [] {
        const char * Off = getenv("BAMOS_NO_SIMD");
        const bool OnlyAvx = Off != NULL && strcmp(Off, "avx2") == 0;
        if (Off != NULL && Off[0] != '\0' && !OnlyAvx) return kScalar;
        if (!OnlyAvx && __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return kAvx2;
        return __builtin_cpu_supports("avx") ? kAvx : kScalar;
    }();
    return Best;
#else
    return kScalar;
#endif
}

// ---- out[i] = expf(x[i]) ---------------------------------------------------------------------------------
// The reference, with fma() (very slow on a CPU without the instruction; used by the tests only).
inline void ExpScalar(const float * x, float * out, int n) {
    for (int i = 0; i < n; i++) out[i] = bamos_expf_host(x[i]);
}

// The same bits without fused operations.
inline void ExpSplit(const float * x, float * out, int n) {
    for (int i = 0; i < n; i++) out[i] = bamos_expf_split(x[i]);
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX2_FMA_TARGET
inline void ExpAvx2(const float * x, float * out, int n) {
    const __m256d InvLn2N = _mm256_set1_pd(bamos_expf_host_detail::BitsDouble(bamos_expf_host_detail::kInvLn2N));
    const __m256d Shift = _mm256_set1_pd(bamos_expf_host_detail::BitsDouble(bamos_expf_host_detail::kShift));
    const __m256d C0 = _mm256_set1_pd(bamos_expf_host_detail::BitsDouble(bamos_expf_host_detail::kC0));
    const __m256d C1 = _mm256_set1_pd(bamos_expf_host_detail::BitsDouble(bamos_expf_host_detail::kC1));
    const __m256d C2 = _mm256_set1_pd(bamos_expf_host_detail::BitsDouble(bamos_expf_host_detail::kC2));
    const __m256d One = _mm256_set1_pd(1.0);
    const __m128i Limit = _mm_set1_epi32(0x42b00000);   // |x| >= 88 (or inf, nan) takes the scalar special cases
    const __m128i AbsMask = _mm_set1_epi32(0x7fffffff);
    const __m256i Low5 = _mm256_set1_epi64x(31);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        const __m128 xf = _mm_loadu_ps(x + i);
        const __m128i Abs = _mm_and_si128(_mm_castps_si128(xf), AbsMask);
        if (_mm_movemask_epi8(_mm_cmplt_epi32(Abs, Limit)) != 0xffff) {
            for (int k = 0; k < 4; k++) out[i + k] = bamos_expf_host(x[i + k]);
            continue;
        }
        const __m256d xd = _mm256_cvtps_pd(xf);
        __m256d kd = _mm256_fmadd_pd(InvLn2N, xd, Shift);          // kd = fma(InvLn2N, xd, Shift)
        const __m256i ki = _mm256_castpd_si256(kd);
        kd = _mm256_sub_pd(kd, Shift);
        const __m256d r = _mm256_fmsub_pd(InvLn2N, xd, kd);         // r = fma(InvLn2N, xd, -kd)
        __m256i t = _mm256_i64gather_epi64((const long long *)bamos_expf_host_detail::kTab, _mm256_and_si256(ki, Low5), 8);
        t = _mm256_add_epi64(t, _mm256_slli_epi64(ki, 52 - 5));
        const __m256d s = _mm256_castsi256_pd(t);
        const __m256d z = _mm256_fmadd_pd(C0, r, C1);
        const __m256d r2 = _mm256_mul_pd(r, r);
        __m256d y = _mm256_fmadd_pd(C2, r, One);
        y = _mm256_fmadd_pd(z, r2, y);
        y = _mm256_mul_pd(y, s);
        _mm_storeu_ps(out + i, _mm256_cvtpd_ps(y));
    }
    for (; i < n; i++) out[i] = bamos_expf_host(x[i]);
}

// bamos_expf_split for four values at a time. AVX has no 256-bit integer operations and no gather, so the scale factor
// 2^(k/32) is put together in two 128-bit halves with the table read one value at a time.
BAMOS_AVX_TARGET
inline __m128d ExpScaleAvx(__m128i ki) {
    using namespace bamos_expf_host_detail;
    const __m128i t = _mm_set_epi64x((long long)kTab[_mm_extract_epi16(ki, 4) & 31], (long long)kTab[_mm_cvtsi128_si32(ki) & 31]);
    return _mm_castsi128_pd(_mm_add_epi64(t, _mm_slli_epi64(ki, 52 - 5)));
}

BAMOS_AVX_TARGET
inline void ExpAvx(const float * x, float * out, int n) {
    using namespace bamos_expf_host_detail;
    const __m256d Upper29 = _mm256_set1_pd(BitsDouble(kInvLn2NUpper));
    const __m256d Rest = _mm256_set1_pd(BitsDouble(kInvLn2N) - BitsDouble(kInvLn2NUpper));
    const __m256d Shift = _mm256_set1_pd(BitsDouble(kShift));
    const __m256d C0 = _mm256_set1_pd(BitsDouble(kC0));
    const __m256d C1 = _mm256_set1_pd(BitsDouble(kC1));
    const __m256d C2 = _mm256_set1_pd(BitsDouble(kC2));
    const __m256d One = _mm256_set1_pd(1.0);
    const __m128i Limit = _mm_set1_epi32(0x42b00000);   // |x| >= 88 (or inf, nan) takes the scalar special cases
    const __m128i AbsMask = _mm_set1_epi32(0x7fffffff);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        const __m128 xf = _mm_loadu_ps(x + i);
        const __m128i Abs = _mm_and_si128(_mm_castps_si128(xf), AbsMask);
        if (_mm_movemask_epi8(_mm_cmplt_epi32(Abs, Limit)) != 0xffff) {
            for (int k = 0; k < 4; k++) out[i + k] = bamos_expf_split(x[i + k]);
            continue;
        }
        const __m256d xd = _mm256_cvtps_pd(xf);
        const __m256d Upper = _mm256_mul_pd(Upper29, xd), Lower = _mm256_mul_pd(Rest, xd);   // both exact
        __m256d kd = _mm256_add_pd(_mm256_add_pd(Upper, Lower), Shift);
        const __m256i ki = _mm256_castpd_si256(kd);
        kd = _mm256_sub_pd(kd, Shift);
        const __m256d r = _mm256_add_pd(_mm256_sub_pd(Upper, kd), Lower);
        const __m128d s0 = ExpScaleAvx(_mm256_castsi256_si128(ki)), s1 = ExpScaleAvx(_mm256_extractf128_si256(ki, 1));
        const __m256d s = _mm256_insertf128_pd(_mm256_castpd128_pd256(s0), s1, 1);
        const __m256d z = _mm256_add_pd(_mm256_mul_pd(C0, r), C1);
        const __m256d r2 = _mm256_mul_pd(r, r);
        __m256d y = _mm256_add_pd(_mm256_mul_pd(C2, r), One);
        y = _mm256_add_pd(_mm256_mul_pd(z, r2), y);
        y = _mm256_mul_pd(y, s);
        _mm_storeu_ps(out + i, _mm256_cvtpd_ps(y));
    }
    for (; i < n; i++) out[i] = bamos_expf_split(x[i]);
}
#endif

inline void Exp(const float * x, float * out, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (CpuLevel() == kAvx2) { ExpAvx2(x, out, n); return; }
    if (CpuLevel() == kAvx) { ExpAvx(x, out, n); return; }
#endif
    ExpSplit(x, out, n);
}

// ---- Gaussian exponent: G[i] += sum over m1 of temp*(d[m1]), temp = sum over m2 of (double)(d[m2]) * Inv[m2+m1*Stride]
// as in TreeEM::MakeGaussianDistribution: d[m] = Data[m][i] - Mean[m] in float, temp in double, G rounded to float after
// each m1. G must hold the starting values (0).
inline void MahalanobisScalar(float * const * Data, const float * Mean, const float * Inv, int Stride, int NumModal,
                              float * G, int n) {
    for (int i = 0; i < n; i++) {
        float Acc = G[i];
        for (int m1 = 0; m1 < NumModal; m1++) {
            double temp = 0;
            const int Shift = m1 * Stride;
            for (int m2 = 0; m2 < NumModal; m2++) {
                temp += (double)(Data[m2][i] - Mean[m2]) * Inv[m2 + Shift];
            }
            Acc = Acc + temp * (Data[m1][i] - Mean[m1]);
        }
        G[i] = Acc;
    }
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX_TARGET
inline void MahalanobisAvx(float * const * Data, const float * Mean, const float * Inv, int Stride, int NumModal,
                            float * G, int n) {
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m128 Diff[8];                                    // d[m] for 4 voxels (float, as in the scalar code)
        for (int m = 0; m < NumModal; m++) {
            Diff[m] = _mm_sub_ps(_mm_loadu_ps(Data[m] + i), _mm_set1_ps(Mean[m]));
        }
        __m128 Acc = _mm_loadu_ps(G + i);
        for (int m1 = 0; m1 < NumModal; m1++) {
            __m256d temp = _mm256_setzero_pd();
            const int Shift = m1 * Stride;
            for (int m2 = 0; m2 < NumModal; m2++) {
                temp = _mm256_add_pd(temp, _mm256_mul_pd(_mm256_cvtps_pd(Diff[m2]), _mm256_set1_pd((double)Inv[m2 + Shift])));
            }
            const __m256d Sum = _mm256_add_pd(_mm256_cvtps_pd(Acc), _mm256_mul_pd(temp, _mm256_cvtps_pd(Diff[m1])));
            Acc = _mm256_cvtpd_ps(Sum);                    // rounded to float after each m1
        }
        _mm_storeu_ps(G + i, Acc);
    }
    if (i < n) {
        float * Shifted[8];
        for (int m = 0; m < NumModal; m++) Shifted[m] = Data[m] + i;
        MahalanobisScalar(Shifted, Mean, Inv, Stride, NumModal, G + i, n - i);
    }
}
#endif

inline void Mahalanobis(float * const * Data, const float * Mean, const float * Inv, int Stride, int NumModal,
                        float * G, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (CpuLevel() >= kAvx && NumModal <= 8) { MahalanobisAvx(Data, Mean, Inv, Stride, NumModal, G, n); return; }
#endif
    MahalanobisScalar(Data, Mean, Inv, Stride, NumModal, G, n);
}

// ---- G[i] = Norm * expf(-0.5 * G[i]); returns how many G[i] were above 1E32 before ----------------------------
inline int GaussianFinish(float * G, int n, float Norm) {
    int Count = 0;
    float Arg[512];
    for (int i0 = 0; i0 < n; i0 += 512) {
        const int nb = (n - i0 < 512) ? (n - i0) : 512;
        for (int b = 0; b < nb; b++) {
            if (G[i0 + b] > 1E32) Count++;
            Arg[b] = (float)(-0.5 * (G[i0 + b]));
        }
        Exp(Arg, Arg, nb);
        for (int b = 0; b < nb; b++) G[i0 + b] = Norm * Arg[b];
    }
    return Count;
}

// ---- Acc[b] += G * Sum[b] over a block (the MRF multiply), then out = expf(-Acc) -----------------------------
// One leaf-pair step: Acc[b] = Acc[b] + G*Sum[b] (product rounded, then the sum rounded).
inline void MulAddScalar(float * Acc, float G, const float * Sum, int n) {
    for (int b = 0; b < n; b++) { float p = G * Sum[b]; Acc[b] = Acc[b] + p; }
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX_TARGET
inline void MulAddAvx(float * Acc, float G, const float * Sum, int n) {
    const __m256 g = _mm256_set1_ps(G);
    int b = 0;
    for (; b + 8 <= n; b += 8) {
        const __m256 p = _mm256_mul_ps(g, _mm256_loadu_ps(Sum + b));
        _mm256_storeu_ps(Acc + b, _mm256_add_ps(_mm256_loadu_ps(Acc + b), p));
    }
    for (; b < n; b++) { float p = G * Sum[b]; Acc[b] = Acc[b] + p; }
}
#endif

inline void MulAdd(float * Acc, float G, const float * Sum, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (CpuLevel() >= kAvx) { MulAddAvx(Acc, G, Sum, n); return; }
#endif
    MulAddScalar(Acc, G, Sum, n);
}


// ---- one row of the MRF multiply: Acc[b] = ((Acc[b] + G[0]*S0[b]) + G[1]*S1[b]) + ... over the leaves l2 -----------------
// Sums is the start of the block in leaf 0's array and Stride the distance (in floats) to the same block of the next
// leaf. Same per-voxel order (l2 = 0, 1, ...) and separately rounded product and sum as MulAdd, but the sums stay in
// registers across the leaves (32 voxels at a time, four independent chains), so the loop is limited by the loads,
// not by reading and writing Acc for every leaf.
inline void MrfRowScalar(float * Acc, const float * G, const float * Sums, size_t Stride, int NumLeaves, int n) {
    for (int l2 = 0; l2 < NumLeaves; l2++) MulAddScalar(Acc, G[l2], Sums + (size_t)l2 * Stride, n);
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX_TARGET
inline void MrfRowAvx(float * Acc, const float * G, const float * Sums, size_t Stride, int NumLeaves, int n) {
    int b = 0;
    for (; b + 32 <= n; b += 32) {
        __m256 a0 = _mm256_loadu_ps(Acc + b), a1 = _mm256_loadu_ps(Acc + b + 8);
        __m256 a2 = _mm256_loadu_ps(Acc + b + 16), a3 = _mm256_loadu_ps(Acc + b + 24);
        const float * S = Sums + b;
        for (int l2 = 0; l2 < NumLeaves; l2++, S += Stride) {
            const __m256 g = _mm256_broadcast_ss(G + l2);
            a0 = _mm256_add_ps(a0, _mm256_mul_ps(g, _mm256_loadu_ps(S)));
            a1 = _mm256_add_ps(a1, _mm256_mul_ps(g, _mm256_loadu_ps(S + 8)));
            a2 = _mm256_add_ps(a2, _mm256_mul_ps(g, _mm256_loadu_ps(S + 16)));
            a3 = _mm256_add_ps(a3, _mm256_mul_ps(g, _mm256_loadu_ps(S + 24)));
        }
        _mm256_storeu_ps(Acc + b, a0); _mm256_storeu_ps(Acc + b + 8, a1);
        _mm256_storeu_ps(Acc + b + 16, a2); _mm256_storeu_ps(Acc + b + 24, a3);
    }
    if (b < n) MrfRowScalar(Acc + b, G, Sums + b, Stride, NumLeaves, n - b);
}
#endif

inline void MrfRow(float * Acc, const float * G, const float * Sums, size_t Stride, int NumLeaves, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (CpuLevel() >= kAvx) { MrfRowAvx(Acc, G, Sums, Stride, NumLeaves, n); return; }
#endif
    MrfRowScalar(Acc, G, Sums, Stride, NumLeaves, n);
}

// out[b] = expf(-Acc[b])
inline void ExpNeg(const float * Acc, float * out, int n) {
    float Arg[512];
    for (int i0 = 0; i0 < n; i0 += 512) {
        const int nb = (n - i0 < 512) ? (n - i0) : 512;
        for (int b = 0; b < nb; b++) Arg[b] = -Acc[i0 + b];
        Exp(Arg, out + i0, nb);
    }
}

// ---- sum of the logarithms of the densities ----------------------------------------------------------------------
// In voxel order; a density below 1E-6 counts as log(1E-6), or not at all. The logf is that of the container's C library on
// every machine (_bamos_logf.h). Fused: with bamos_logf, for a function compiled for FMA, or with bamos_logf_split; same bits.
template <bool Fused>
inline __attribute__((always_inline)) double SumLogDensityLoop(const float * Density, int n, bool CountFloored) {
    double Sum = 0;
    for (int i = 0; i < n; i++) {
        if (Density[i] >= 1E-6) Sum += (double)(Fused ? bamos_logf(Density[i]) : bamos_logf_split(Density[i]));
        else if (CountFloored) Sum += log(1E-6);
    }
    return Sum;
}

inline double SumLogDensitySplit(const float * Density, int n, bool CountFloored) {
    return SumLogDensityLoop<false>(Density, n, CountFloored);
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX2_FMA_TARGET
inline double SumLogDensityFused(const float * Density, int n, bool CountFloored) {
    return SumLogDensityLoop<true>(Density, n, CountFloored);
}
#endif

inline double SumLogDensity(const float * Density, int n, bool CountFloored) {
#ifdef BAMOS_SIMD_AVX2
    if (CpuLevel() == kAvx2) return SumLogDensityFused(Density, n, CountFloored);
#endif
    return SumLogDensitySplit(Density, n, CountFloored);
}

}  // namespace bamos_simd

#endif
