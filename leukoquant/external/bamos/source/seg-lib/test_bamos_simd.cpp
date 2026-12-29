// [leukoquant] Test of the SIMD CPU loops (_bamos_simd.h) against their scalar references, bit for bit:
//   - ExpAvx2, ExpAvx and ExpSplit vs the scalar expf port, for ALL 2^32 float inputs (parallel, 4 at a time);
//   - the sum of log densities, fused and split;
//   - Mahalanobis (1 to 5 modalities, random data and variances, odd lengths), MulAdd and the exp-neg step on random data.
// Build: g++ -O2 -fopenmp -I. test_bamos_simd.cpp -o test_bamos_simd   (the program's flags: no -ffp-contract=off, so
// a fused multiply-add that GCC slipped into a SIMD loop would be caught here)
// Exit code 0 when everything is identical. Run it on a CPU with AVX2 and FMA to test everything. With only AVX, ExpAvx is
// compared with ExpSplit instead (which test_bamos_no_fma ties to the scalar port); without AVX there is nothing to test.
// Ends with the time per value of every exp version, on this CPU.
#include "_bamos_simd.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#ifdef BAMOS_SIMD_AVX2
static bool Same(const float * a, const float * b, int n, const char * what) {
    for (int i = 0; i < n; i++) {
        uint32_t ua, ub; memcpy(&ua, a + i, 4); memcpy(&ub, b + i, 4);
        if (ua != ub && !(a[i] != a[i] && b[i] != b[i])) { printf("MISMATCH %s at %d: %a vs %a\n", what, i, a[i], b[i]); return false; }
    }
    return true;
}

typedef void (*ExpLoop)(const float *, float *, int);

static void TimeExp(const char * Name, ExpLoop Loop, int Repeats) {
    std::vector<float> x(4096), y(4096);
    for (size_t i = 0; i < x.size(); i++) x[i] = -20.f * (float)i / (float)x.size();
    const auto Start = std::chrono::steady_clock::now();
    for (int k = 0; k < Repeats; k++) { x[0] = y[1] - 1.f; Loop(x.data(), y.data(), (int)x.size()); }
    const std::chrono::duration<double, std::nano> Took = std::chrono::steady_clock::now() - Start;
    printf("  %-10s %7.2f ns per value\n", Name, Took.count() / ((double)Repeats * (double)x.size()));
}

int main() {
    const bool Avx2 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    if (!__builtin_cpu_supports("avx")) { printf("no AVX on this CPU: nothing to test\n"); return 0; }
    printf("this CPU has %s\n", Avx2 ? "AVX2 and FMA" : "AVX only");
    long long Bad = 0;
    // 1. exp over every float bit pattern
#ifdef _OPENMP
#pragma omp parallel for reduction(+:Bad) schedule(dynamic)
#endif
    for (int c = 0; c < 4096; c++) {
        std::vector<float> x(1 << 20), a(1 << 20), b(1 << 20), c1(1 << 20), c2(1 << 20);
        for (uint32_t k = 0; k < (1u << 20); k++) { uint32_t u = ((uint32_t)c << 20) | k; memcpy(&x[k], &u, 4); }
        bamos_simd::ExpAvx(x.data(), c1.data(), 1 << 20);
        bamos_simd::ExpSplit(x.data(), c2.data(), 1 << 20);
        if (!Same(c1.data(), c2.data(), 1 << 20, "exp avx/split")) Bad++;
        if (!Avx2) continue;
        bamos_simd::ExpAvx2(x.data(), a.data(), 1 << 20);
        bamos_simd::ExpScalar(x.data(), b.data(), 1 << 20);
        if (!Same(a.data(), b.data(), 1 << 20, "exp avx2/scalar")) Bad++;
        if (!Same(c1.data(), b.data(), 1 << 20, "exp avx/scalar")) Bad++;
    }
    printf("exp, all 2^32 inputs: %lld bad chunks\n", Bad);
    // 2. Mahalanobis, MulAdd, ExpNeg on random data
    std::mt19937 rng(12345);
    std::normal_distribution<float> N(0.f, 1.f);
    std::uniform_real_distribution<float> U(0.f, 1.f);
    for (int Modal = 1; Modal <= 5; Modal++) {
        for (int n : {1, 3, 4, 5, 255, 4096, 4099}) {
            std::vector<std::vector<float>> D(Modal, std::vector<float>(n));
            std::vector<float *> P(Modal);
            for (int m = 0; m < Modal; m++) { for (float & v : D[m]) v = 0.3f * N(rng) + 0.1f * m; P[m] = D[m].data(); }
            float Mean[5], Inv[25] = {0};
            for (int m = 0; m < 5; m++) Mean[m] = 0.05f * N(rng);
            for (int m1 = 0; m1 < Modal; m1++) for (int m2 = 0; m2 < Modal; m2++) Inv[m1 + m2 * 5] = (m1 == m2 ? 5.f : 0.f) + N(rng);
            std::vector<float> A(n, 0.f), B(n, 0.f);
            bamos_simd::MahalanobisAvx(P.data(), Mean, Inv, 5, Modal, A.data(), n);
            bamos_simd::MahalanobisScalar(P.data(), Mean, Inv, 5, Modal, B.data(), n);
            if (!Same(A.data(), B.data(), n, "mahalanobis")) Bad++;
        }
    }
    for (int n : {1, 7, 8, 9, 100, 256}) {
        std::vector<float> A(n), B(n), S(n);
        for (int i = 0; i < n; i++) { A[i] = B[i] = U(rng); S[i] = 10.f * U(rng); }
        float G = N(rng);
        bamos_simd::MulAddAvx(A.data(), G, S.data(), n);
        bamos_simd::MulAddScalar(B.data(), G, S.data(), n);
        if (!Same(A.data(), B.data(), n, "muladd")) Bad++;
    }
    // MRF row: several leaf counts, block lengths that are and are not multiples of 32, a stride larger than the block
    for (int Leaves : {1, 2, 7, 28}) {
        for (int n : {1, 31, 32, 33, 128}) {
            const size_t Stride = 1000;
            std::vector<float> S((size_t)Leaves * Stride), G(Leaves), A(n), B(n);
            for (float & v : S) v = 3.f * N(rng);
            for (float & v : G) v = N(rng);
            for (int i = 0; i < n; i++) A[i] = B[i] = 0.f;
            bamos_simd::MrfRowAvx(A.data(), G.data(), S.data(), Stride, Leaves, n);
            bamos_simd::MrfRowScalar(B.data(), G.data(), S.data(), Stride, Leaves, n);
            if (!Same(A.data(), B.data(), n, "mrfrow")) Bad++;
        }
    }
    // Sum of log densities: the values of a density, some below the floor, both ways of treating those
    if (Avx2) {
        std::vector<float> D(100003);
        for (float & v : D) v = 20.f * std::pow(U(rng), 12.f);
        for (bool CountFloored : {false, true}) {
            const double a = bamos_simd::SumLogDensityFused(D.data(), (int)D.size(), CountFloored);
            const double b = bamos_simd::SumLogDensitySplit(D.data(), (int)D.size(), CountFloored);
            double c = 0;  // the reference, one by one
            for (float v : D) { if (v >= 1E-6) c += (double)bamos_logf(v); else if (CountFloored) c += log(1E-6); }
            if (a != b || a != c) { printf("MISMATCH sum of logs: %a %a %a\n", a, b, c); Bad++; }
        }
    }
    printf("exp on this CPU:\n");
    TimeExp("fma()", bamos_simd::ExpScalar, 200);
    TimeExp("split", bamos_simd::ExpSplit, 5000);
    TimeExp("avx", bamos_simd::ExpAvx, 5000);
    if (Avx2) TimeExp("avx2+fma", bamos_simd::ExpAvx2, 5000);
    printf("%s\n", Bad == 0 ? "ALL IDENTICAL" : "DIFFERENCES FOUND");
    return Bad == 0 ? 0 : 1;
}
#else
int main() { printf("not x86-64: nothing to test\n"); return 0; }
#endif
