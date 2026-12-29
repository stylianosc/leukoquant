// [leukoquant] The voxel loops of one EM iteration on the CPU: MRF neighbour sums, normalisation of the responsibilities,
// weights of the nodes and moments of the Gaussian leaves. Each gives exactly the bits of the loop it replaces.
//
// Two ideas make that possible:
//   - loops whose voxels do not depend on each other do 8 voxels at a time (IEEE operations round the same in a lane);
//   - a sum over the voxels must keep its order, so it cannot be split; but the sums of DIFFERENT leaves are independent.
//     One lane per leaf adds 4 (double) or 8 (float) leaves at a time, each in its own voxel order.
// ...Scalar is the replaced code and the reference of test_bamos_em_loops. As in _bamos_simd.h the version is chosen at run
// time, and no function is compiled for FMA, so that the compiler cannot fuse a product and a sum.
#ifndef _BAMOS_EM_LOOPS_H
#define _BAMOS_EM_LOOPS_H

#include "_bamos_simd.h"

#include <cstddef>
#include <vector>

#ifdef BAMOS_SIMD_AVX2
#define BAMOS_AVX2_TARGET __attribute__((target("avx2")))
#endif

namespace bamos_em {

// ---- MRF: sum over the six neighbours of x / Div, x = the voxel's own value -------------------------------------------
// Code[j], bit k: neighbour k exists. Div[k] belongs to neighbour k; the terms are added in the order of k.
// The order is z-, y-, x-, x+, y+, z+, so Div[k] == Div[5-k] always (one voxel size per axis).
inline void NeighbourSumScalar(const float * X, const unsigned char * Code, const float Div[6], float * Out, int n) {
    for (int j = 0; j < n; j++) {
        const float x = X[j];
        const unsigned char C = Code[j];
        float Acc = 0;
        if (C & 1)  Acc += x / Div[0];
        if (C & 2)  Acc += x / Div[1];
        if (C & 4)  Acc += x / Div[2];
        if (C & 8)  Acc += x / Div[3];
        if (C & 16) Acc += x / Div[4];
        if (C & 32) Acc += x / Div[5];
        Out[j] = Acc;
    }
}

#ifdef BAMOS_SIMD_AVX2
// A missing neighbour adds +0 instead of nothing: the same value, since the sum starts at +0 and so is never -0.
BAMOS_AVX2_TARGET
inline void NeighbourSumAvx2(const float * X, const unsigned char * Code, const float Div[6], float * Out, int n) {
    const __m256 D0 = _mm256_set1_ps(Div[0]), D1 = _mm256_set1_ps(Div[1]), D2 = _mm256_set1_ps(Div[2]);
    const bool Same01 = Div[0] == Div[1], Same12 = Div[1] == Div[2];
    const long long Inside = 0x3F3F3F3F3F3F3F3FLL;  // all six neighbours exist, for 8 voxels
    int j = 0;
    for (; j + 8 <= n; j += 8) {
        const __m256 x = _mm256_loadu_ps(X + j);
        const __m256 q0 = _mm256_div_ps(x, D0);
        const __m256 q1 = Same01 ? q0 : _mm256_div_ps(x, D1);
        const __m256 q2 = Same12 ? q1 : _mm256_div_ps(x, D2);
        long long Codes;
        memcpy(&Codes, Code + j, 8);
        __m256 Acc = _mm256_setzero_ps();
        if (Codes == Inside) {
            Acc = _mm256_add_ps(Acc, q0); Acc = _mm256_add_ps(Acc, q1); Acc = _mm256_add_ps(Acc, q2);
            Acc = _mm256_add_ps(Acc, q2); Acc = _mm256_add_ps(Acc, q1); Acc = _mm256_add_ps(Acc, q0);
        }
        else if (Codes != 0) {
            const __m256i c = _mm256_cvtepu8_epi32(_mm_cvtsi64_si128(Codes));
            const __m256 q[6] = {q0, q1, q2, q2, q1, q0};
            for (int k = 0; k < 6; k++) {
                const __m256i Bit = _mm256_set1_epi32(1 << k);
                const __m256i Has = _mm256_cmpeq_epi32(_mm256_and_si256(c, Bit), Bit);
                Acc = _mm256_add_ps(Acc, _mm256_and_ps(q[k], _mm256_castsi256_ps(Has)));
            }
        }
        _mm256_storeu_ps(Out + j, Acc);
    }
    if (j < n) NeighbourSumScalar(X + j, Code + j, Div, Out + j, n - j);
}
#endif

inline void NeighbourSum(const float * X, const unsigned char * Code, const float Div[6], float * Out, int n) {
#ifdef BAMOS_SIMD_AVX2
    const bool Symmetric = Div[0] == Div[5] && Div[1] == Div[4] && Div[2] == Div[3];
    if (Symmetric && bamos_simd::CpuLevel() >= bamos_simd::kAvx2) { NeighbourSumAvx2(X, Code, Div, Out, n); return; }
#endif
    NeighbourSumScalar(X, Code, Div, Out, n);
}

// ---- the whole MRF update: Out[l][i] = expf(-sum over l2 of G[l][l2] * NeighbourSum(Resp[l2])[i]) -------------------------
// In blocks that stay in the first-level cache, so nothing of the size of the image is written besides the result.
// Out[l] must not overlap any Resp.
inline void MrfUpdate(const float * const * Resp, const unsigned char * Code, const float Div[6], const float * G,
                      int NumLeaves, float * const * Out, int n) {
    const int Block = 128;
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        std::vector<float> Sums((size_t)NumLeaves * Block);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i0 = 0; i0 < n; i0 += Block) {
            const int nb = (n - i0 < Block) ? (n - i0) : Block;
            for (int l = 0; l < NumLeaves; l++) NeighbourSum(Resp[l] + i0, Code + i0, Div, &Sums[(size_t)l * Block], nb);
            float Acc[Block];
            for (int l = 0; l < NumLeaves; l++) {
                for (int b = 0; b < nb; b++) Acc[b] = 0;
                bamos_simd::MrfRow(Acc, &G[l * NumLeaves], Sums.data(), Block, NumLeaves, nb);
                bamos_simd::ExpNeg(Acc, Out[l] + i0, nb);
            }
        }
    }
}

// ---- Resp[i] /= Root[i] with the special cases of TreeEM::UpdateNormResp -------------------------------------------------
struct NormCounts {
    int ZeroRoot, NegativeRoot, AboveOne;  // voxels with root 0; root below -1E-6; result above 1+1E-6
    float MaxAboveOne;                     // largest result - 1 of the last kind
    NormCounts() : ZeroRoot(0), NegativeRoot(0), AboveOne(0), MaxAboveOne(0) {}
};

inline void NormaliseScalar(const float * Root, float * Resp, int n, bool UseWeightIfZero, float WeightIfZero, NormCounts & C) {
    for (int i = 0; i < n; i++) {
        if (Root[i] > -1E-6) {
            if (Root[i] == 0) {
                C.ZeroRoot++;
                Resp[i] = 1E-6;
                if (UseWeightIfZero) Resp[i] = WeightIfZero;
            }
            else {
                Resp[i] = Resp[i] / Root[i];
            }
            if (Resp[i] > 1 + 1E-6) {
                C.AboveOne++;
                if (Resp[i] - 1 > C.MaxAboveOne) C.MaxAboveOne = Resp[i] - 1;
            }
        }
        else {
            C.NegativeRoot++;
            Resp[i] = 1.0;
        }
    }
}

#ifdef BAMOS_SIMD_AVX2
// Eight voxels at once when every root is above 0 and every result at most 1; any other eight take the scalar way.
BAMOS_AVX_TARGET
inline void NormaliseAvx(const float * Root, float * Resp, int n, bool UseWeightIfZero, float WeightIfZero, NormCounts & C) {
    const __m256 Zero = _mm256_setzero_ps(), One = _mm256_set1_ps(1.f);
    int i = 0;
    for (; i + 8 <= n; i += 8) {
        const __m256 r = _mm256_loadu_ps(Root + i);
        const __m256 q = _mm256_div_ps(_mm256_loadu_ps(Resp + i), r);
        const __m256 Usual = _mm256_and_ps(_mm256_cmp_ps(r, Zero, _CMP_GT_OQ), _mm256_cmp_ps(q, One, _CMP_LE_OQ));
        if (_mm256_movemask_ps(Usual) == 0xFF) _mm256_storeu_ps(Resp + i, q);
        else NormaliseScalar(Root + i, Resp + i, 8, UseWeightIfZero, WeightIfZero, C);
    }
    if (i < n) NormaliseScalar(Root + i, Resp + i, n - i, UseWeightIfZero, WeightIfZero, C);
}
#endif

inline void Normalise(const float * Root, float * Resp, int n, bool UseWeightIfZero, float WeightIfZero, NormCounts & C) {
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) { NormaliseAvx(Root, Resp, n, UseWeightIfZero, WeightIfZero, C); return; }
#endif
    NormaliseScalar(Root, Resp, n, UseWeightIfZero, WeightIfZero, C);
}

// ---- Sum[k] = X[k][0] + X[k][1] + ... in float, for any number of arrays ----------------------------------------------
inline float FloatSumScalar(const float * X, int n) {
    float Sum = 0;
    for (int i = 0; i < n; i++) Sum += X[i];
    return Sum;
}

#ifdef BAMOS_SIMD_AVX2
// Lane k of r[i] becomes X[k][i]
BAMOS_AVX_TARGET
inline void Transpose8(__m256 r[8]) {
    __m256 t[8], s[8];
    for (int k = 0; k < 4; k++) {
        t[2 * k] = _mm256_unpacklo_ps(r[2 * k], r[2 * k + 1]);
        t[2 * k + 1] = _mm256_unpackhi_ps(r[2 * k], r[2 * k + 1]);
    }
    for (int h = 0; h < 2; h++) {
        s[4 * h] = _mm256_shuffle_ps(t[4 * h], t[4 * h + 2], _MM_SHUFFLE(1, 0, 1, 0));
        s[4 * h + 1] = _mm256_shuffle_ps(t[4 * h], t[4 * h + 2], _MM_SHUFFLE(3, 2, 3, 2));
        s[4 * h + 2] = _mm256_shuffle_ps(t[4 * h + 1], t[4 * h + 3], _MM_SHUFFLE(1, 0, 1, 0));
        s[4 * h + 3] = _mm256_shuffle_ps(t[4 * h + 1], t[4 * h + 3], _MM_SHUFFLE(3, 2, 3, 2));
    }
    for (int k = 0; k < 4; k++) {
        r[k] = _mm256_permute2f128_ps(s[k], s[k + 4], 0x20);
        r[k + 4] = _mm256_permute2f128_ps(s[k], s[k + 4], 0x31);
    }
}

BAMOS_AVX_TARGET
inline void FloatSums8Avx(const float * const X[8], int n, float Sum[8]) {
    __m256 Acc = _mm256_setzero_ps();
    int i = 0;
    for (; i + 8 <= n; i += 8) {
        __m256 r[8];
        for (int k = 0; k < 8; k++) r[k] = _mm256_loadu_ps(X[k] + i);
        Transpose8(r);
        for (int k = 0; k < 8; k++) Acc = _mm256_add_ps(Acc, r[k]);
    }
    _mm256_storeu_ps(Sum, Acc);
    for (; i < n; i++) for (int k = 0; k < 8; k++) Sum[k] += X[k][i];
}
#endif

inline void FloatSums(const float * const * X, int NumArrays, int n, float * Sum) {
    int k = 0;
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) {
        for (; k + 1 < NumArrays; k += 8) {  // a last group of 2 to 8 is filled up with its first array
            const float * Group[8];
            float S[8];
            for (int g = 0; g < 8; g++) Group[g] = X[k + g < NumArrays ? k + g : k];
            FloatSums8Avx(Group, n, S);
            for (int g = 0; g < 8 && k + g < NumArrays; g++) Sum[k + g] = S[g];
        }
    }
#endif
    for (; k < NumArrays; k++) Sum[k] = FloatSumScalar(X[k], n);
}

// ---- moments of Gaussian leaves with two modalities ------------------------------------------------------------------
// First: sum of r, r*x0, r*x1. Second, given the means: sum of (r*d0)*d0, (r*d0)*d1, (r*d1)*d1 with d = x - mean in float
// and everything else in double, as in TreeEM::UpdateGaussianMean and VarianceSumsPass<2>.
struct First2 { double Resp, X0, X1; };
struct Second2 { double V00, V01, V11; };

inline First2 FirstMomentsScalar(const float * Resp, const float * X0, const float * X1, int n) {
    First2 S = {0, 0, 0};
    for (int i = 0; i < n; i++) {
        S.Resp += (double)Resp[i];
        S.X0 += (double)X0[i] * Resp[i];
        S.X1 += (double)X1[i] * Resp[i];
    }
    return S;
}

inline Second2 SecondMomentsScalar(const float * Resp, const float * X0, const float * X1, const float Mean[2], int n) {
    Second2 S = {0, 0, 0};
    for (int i = 0; i < n; i++) {
        const float d0 = X0[i] - Mean[0], d1 = X1[i] - Mean[1];
        const double r0 = (double)Resp[i] * d0, r1 = (double)Resp[i] * d1;
        S.V00 += r0 * d0;
        S.V01 += r0 * d1;
        S.V11 += r1 * d1;
    }
    return S;
}

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX_TARGET
inline void FirstMoments4Avx(const float * const Resp[4], const float * X0, const float * X1, int n, First2 Out[4]) {
    __m256d SR = _mm256_setzero_pd(), S0 = _mm256_setzero_pd(), S1 = _mm256_setzero_pd();
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m128 r[4] = {_mm_loadu_ps(Resp[0] + i), _mm_loadu_ps(Resp[1] + i), _mm_loadu_ps(Resp[2] + i), _mm_loadu_ps(Resp[3] + i)};
        _MM_TRANSPOSE4_PS(r[0], r[1], r[2], r[3]);  // r[k]: voxel i+k of the four leaves
        for (int k = 0; k < 4; k++) {
            const __m256d R = _mm256_cvtps_pd(r[k]);
            SR = _mm256_add_pd(SR, R);
            S0 = _mm256_add_pd(S0, _mm256_mul_pd(_mm256_set1_pd((double)X0[i + k]), R));
            S1 = _mm256_add_pd(S1, _mm256_mul_pd(_mm256_set1_pd((double)X1[i + k]), R));
        }
    }
    double R[4], A[4], B[4];
    _mm256_storeu_pd(R, SR); _mm256_storeu_pd(A, S0); _mm256_storeu_pd(B, S1);
    for (; i < n; i++) for (int l = 0; l < 4; l++) {
        R[l] += (double)Resp[l][i]; A[l] += (double)X0[i] * Resp[l][i]; B[l] += (double)X1[i] * Resp[l][i];
    }
    for (int l = 0; l < 4; l++) { Out[l].Resp = R[l]; Out[l].X0 = A[l]; Out[l].X1 = B[l]; }
}

BAMOS_AVX_TARGET
inline void SecondMoments4Avx(const float * const Resp[4], const float * X0, const float * X1, const float Mean[4][2], int n,
                              Second2 Out[4]) {
    const __m128 M0 = _mm_setr_ps(Mean[0][0], Mean[1][0], Mean[2][0], Mean[3][0]);
    const __m128 M1 = _mm_setr_ps(Mean[0][1], Mean[1][1], Mean[2][1], Mean[3][1]);
    __m256d S00 = _mm256_setzero_pd(), S01 = _mm256_setzero_pd(), S11 = _mm256_setzero_pd();
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m128 r[4] = {_mm_loadu_ps(Resp[0] + i), _mm_loadu_ps(Resp[1] + i), _mm_loadu_ps(Resp[2] + i), _mm_loadu_ps(Resp[3] + i)};
        _MM_TRANSPOSE4_PS(r[0], r[1], r[2], r[3]);
        for (int k = 0; k < 4; k++) {
            const __m256d R = _mm256_cvtps_pd(r[k]);
            const __m256d d0 = _mm256_cvtps_pd(_mm_sub_ps(_mm_set1_ps(X0[i + k]), M0));
            const __m256d d1 = _mm256_cvtps_pd(_mm_sub_ps(_mm_set1_ps(X1[i + k]), M1));
            const __m256d r0 = _mm256_mul_pd(R, d0), r1 = _mm256_mul_pd(R, d1);
            S00 = _mm256_add_pd(S00, _mm256_mul_pd(r0, d0));
            S01 = _mm256_add_pd(S01, _mm256_mul_pd(r0, d1));
            S11 = _mm256_add_pd(S11, _mm256_mul_pd(r1, d1));
        }
    }
    double A[4], B[4], C[4];
    _mm256_storeu_pd(A, S00); _mm256_storeu_pd(B, S01); _mm256_storeu_pd(C, S11);
    for (; i < n; i++) for (int l = 0; l < 4; l++) {
        const float d0 = X0[i] - Mean[l][0], d1 = X1[i] - Mean[l][1];
        const double r0 = (double)Resp[l][i] * d0, r1 = (double)Resp[l][i] * d1;
        A[l] += r0 * d0; B[l] += r0 * d1; C[l] += r1 * d1;
    }
    for (int l = 0; l < 4; l++) { Out[l].V00 = A[l]; Out[l].V01 = B[l]; Out[l].V11 = C[l]; }
}
#endif

// The same for any number of leaves. A last group of fewer than four is filled up with its first leaf.
inline void FirstMoments(const float * const * Resp, int NumLeaves, const float * X0, const float * X1, int n, First2 * Out) {
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) {
        for (int l = 0; l < NumLeaves; l += 4) {
            const float * R[4]; First2 S[4];
            for (int g = 0; g < 4; g++) R[g] = Resp[l + g < NumLeaves ? l + g : l];
            FirstMoments4Avx(R, X0, X1, n, S);
            for (int g = 0; g < 4 && l + g < NumLeaves; g++) Out[l + g] = S[g];
        }
        return;
    }
#endif
    for (int l = 0; l < NumLeaves; l++) Out[l] = FirstMomentsScalar(Resp[l], X0, X1, n);
}

inline void SecondMoments(const float * const * Resp, int NumLeaves, const float * X0, const float * X1, const float (*Mean)[2],
                          int n, Second2 * Out) {
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) {
        for (int l = 0; l < NumLeaves; l += 4) {
            const float * R[4]; float M[4][2]; Second2 S[4];
            for (int g = 0; g < 4; g++) {
                const int from = l + g < NumLeaves ? l + g : l;
                R[g] = Resp[from]; M[g][0] = Mean[from][0]; M[g][1] = Mean[from][1];
            }
            SecondMoments4Avx(R, X0, X1, M, n, S);
            for (int g = 0; g < 4 && l + g < NumLeaves; g++) Out[l + g] = S[g];
        }
        return;
    }
#endif
    for (int l = 0; l < NumLeaves; l++) Out[l] = SecondMomentsScalar(Resp[l], X0, X1, Mean[l], n);
}

// ---- the E-step: responsibilities of every node -------------------------------------------------------------------------
// The original goes over the whole image once per leaf and factor, once per node to add up its children, and once per node
// to divide by the root. Here a block of voxels goes through all of it before the next block. For each voxel the operations
// and their order are the same:
//   leaf   density [x weight] [x prior] [x MRF]            (each product rounded to float)
//   inner  0 + child 0 + child 1 + ...
//   then every node but the root is divided by the root (Normalise), and the root by itself.
// Nodes[0] is the root and children come after their parent.
struct EStepNode {
    std::vector<int> Children;   // in the order of the tree; empty for a leaf
    const float * Density;       // leaf: NULL means 1 everywhere (uniform class)
    bool UseWeight;
    float Weight;
    const float * Prior;         // leaf: NULL if there is none
    const float * Mrf;           // leaf: NULL if there is none
    float * Resp;                // result
    NormCounts Counts;           // result: special cases met by the normalisation
    EStepNode() : Density(NULL), UseWeight(false), Weight(1), Prior(NULL), Mrf(NULL), Resp(NULL) {}
};

inline void MultiplyScalar(float * X, const float * Y, int n) { for (int i = 0; i < n; i++) X[i] = X[i] * Y[i]; }
inline void AddScalar(float * X, const float * Y, int n) { for (int i = 0; i < n; i++) X[i] = X[i] + Y[i]; }

#ifdef BAMOS_SIMD_AVX2
BAMOS_AVX_TARGET
inline void MultiplyAvx(float * X, const float * Y, int n) {
    int i = 0;
    for (; i + 8 <= n; i += 8) _mm256_storeu_ps(X + i, _mm256_mul_ps(_mm256_loadu_ps(X + i), _mm256_loadu_ps(Y + i)));
    if (i < n) MultiplyScalar(X + i, Y + i, n - i);
}
BAMOS_AVX_TARGET
inline void AddAvx(float * X, const float * Y, int n) {
    int i = 0;
    for (; i + 8 <= n; i += 8) _mm256_storeu_ps(X + i, _mm256_add_ps(_mm256_loadu_ps(X + i), _mm256_loadu_ps(Y + i)));
    if (i < n) AddScalar(X + i, Y + i, n - i);
}
#endif

inline void Multiply(float * X, const float * Y, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) { MultiplyAvx(X, Y, n); return; }
#endif
    MultiplyScalar(X, Y, n);
}
inline void Add(float * X, const float * Y, int n) {
#ifdef BAMOS_SIMD_AVX2
    if (bamos_simd::CpuLevel() >= bamos_simd::kAvx) { AddAvx(X, Y, n); return; }
#endif
    AddScalar(X, Y, n);
}

const int kEStepBlock = 1024;

inline void EStep(std::vector<EStepNode> & Nodes, int n) {
    const int NumNodes = (int)Nodes.size();
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        std::vector<NormCounts> Counts(NumNodes);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i0 = 0; i0 < n; i0 += kEStepBlock) {
            const int nb = (n - i0 < kEStepBlock) ? (n - i0) : kEStepBlock;
            for (int k = NumNodes - 1; k >= 0; k--) {  // children before their parent
                const EStepNode & N = Nodes[k];
                float * R = N.Resp + i0;
                if (N.Children.empty()) {
                    if (N.Density != NULL) memcpy(R, N.Density + i0, sizeof(float) * nb);
                    else for (int b = 0; b < nb; b++) R[b] = 1;
                    if (N.UseWeight) { const float w = N.Weight; for (int b = 0; b < nb; b++) R[b] *= w; }
                    if (N.Prior != NULL) Multiply(R, N.Prior + i0, nb);
                    if (N.Mrf != NULL) Multiply(R, N.Mrf + i0, nb);
                }
                else {
                    for (int b = 0; b < nb; b++) R[b] = 0;
                    for (size_t c = 0; c < N.Children.size(); c++) Add(R, Nodes[N.Children[c]].Resp + i0, nb);
                }
            }
            float * Root = Nodes[0].Resp + i0;
            for (int k = 1; k < NumNodes; k++) Normalise(Root, Nodes[k].Resp + i0, nb, false, 0, Counts[k]);
            for (int b = 0; b < nb; b++) Root[b] = Root[b] > 0 ? Root[b] / Root[b] : 1;
        }
#ifdef _OPENMP
#pragma omp critical(bamos_estep_counts)
#endif
        for (int k = 0; k < NumNodes; k++) {
            NormCounts & C = Nodes[k].Counts;
            C.ZeroRoot += Counts[k].ZeroRoot; C.NegativeRoot += Counts[k].NegativeRoot; C.AboveOne += Counts[k].AboveOne;
            if (Counts[k].MaxAboveOne > C.MaxAboveOne) C.MaxAboveOne = Counts[k].MaxAboveOne;
        }
    }
}

// ---- the density of the whole mixture, for the log-likelihood --------------------------------------------------------------
// leaf: its density; inner node: 0 + weight 0 * child 0 + weight 1 * child 1 + ...; children come after their parent.
struct MixtureNode {
    std::vector<int> Children;    // only those whose weight counts
    std::vector<float> Weights;
    bool Leaf;
    const float * Density;        // leaf: NULL means 1 everywhere
    MixtureNode() : Leaf(false), Density(NULL) {}
};

// Returns false, with Out unusable, if a density is above 1E32: the original prints a line for every such voxel.
inline bool Mixture(const std::vector<MixtureNode> & Nodes, float * Out, int n) {
    const int NumNodes = (int)Nodes.size();
    int NumLarge = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(+:NumLarge)
#endif
    {
        std::vector<float> Inner((size_t)NumNodes * kEStepBlock);   // values of the inner nodes for one block
        const std::vector<float> Ones(kEStepBlock, 1.f);
        std::vector<const float *> Value(NumNodes);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i0 = 0; i0 < n; i0 += kEStepBlock) {
            const int nb = (n - i0 < kEStepBlock) ? (n - i0) : kEStepBlock;
            for (int k = NumNodes - 1; k >= 0; k--) {
                const MixtureNode & N = Nodes[k];
                if (N.Leaf) {
                    Value[k] = N.Density != NULL ? N.Density + i0 : Ones.data();
                    int Large = 0;
                    for (int b = 0; b < nb; b++) Large += Value[k][b] > 1E32f;
                    NumLarge += Large;
                    continue;
                }
                float * V = &Inner[(size_t)k * kEStepBlock];
                for (int b = 0; b < nb; b++) V[b] = 0;
                for (size_t c = 0; c < N.Children.size(); c++) bamos_simd::MulAdd(V, N.Weights[c], Value[N.Children[c]], nb);
                Value[k] = V;
            }
            memcpy(Out + i0, Value[0], sizeof(float) * nb);
        }
    }
    return NumLarge == 0;
}

}  // namespace bamos_em

#endif  // _BAMOS_EM_LOOPS_H
