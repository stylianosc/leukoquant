// [leukoquant] Building blocks of the prior adaptation (TreeEM::AdaptPriors, NormalisePriorsAdapted,
// ArePriorsAdaptedNormalised, IsPriorsAdaptedProbabilityType). Header-only, plain C++.
//
// Every function here does, element by element, the same float/double operations in the same order as the loop of
// _TreeEM_new.cpp it replaces (each one has that loop as its reference in test_bamos_priors.cpp, compared bit for
// bit). What changes is only how the memory is visited:
//   - the loops of the adaptation that each streamed over a whole volume are fused (fewer passes over the volumes,
//     which are far bigger than the caches), and the temporary volumes are reused between calls instead of being
//     allocated and page-faulted anew;
//   - the maxima that are only printed, and the minimum/maximum of a volume, are accumulated in several independent
//     lanes instead of one dependent chain. A maximum or minimum does not depend on the order in which the elements
//     are visited (the only exception is which zero, +0 or -0, is returned when both are present, which none of
//     the uses here can see); NaN elements are skipped exactly as by the scalar test `if (max<x) max=x`.
//   - the sums over the classes of a voxel are done for a block of voxels one class at a time (see NormaliseClasses).
// No fused multiply-add is involved anywhere: products and sums are separate statements, and the program is built
// without FMA contraction (x86-64 baseline).
#ifndef BAMOS_PRIORS_H
#define BAMOS_PRIORS_H

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>

namespace bamos_priors {

// BAMOS_PRIORS_CHECK=1 or BAMOS_SELF_CHECK=1 (any non-empty value; off by default): every place of the prior adaptation that takes a faster path
// than the original code (in-place result, fused loops, blocked checks, part priors handed down the tree) also runs
// the original computation and compares the two bit for bit. A difference prints a line starting with
// "MISMATCH priors-check" and the ORIGINAL result is used, so a run with the switch on always gives the original
// output; the line count is the empirical confirmation. It costs about one extra copy of the original work.
inline bool CheckEnabled() {
    static const bool On = [] {
        const char * V = getenv("BAMOS_PRIORS_CHECK");
        const char * K = getenv("BAMOS_SELF_CHECK");  // turns all self-checks on
        return (V != NULL && V[0] != '\0') || (K != NULL && K[0] != '\0');
    }();
    return On;
}
inline void ReportMismatch(const char * What) { printf("MISMATCH priors-check: %s\n", What); fflush(stdout); }

// Independent accumulators of a running maximum / minimum.
enum { Lanes = 8 };

// Voxels per block of the class-at-a-time loops: PrecisionTYPE (double) sums of one block, 8 KiB, stay in L1 while
// every class streams through them.
enum { Block = 1024 };

// A volume-sized float buffer that is kept between calls (grow only), so that the big temporary volumes of the
// adaptation are not allocated, page-faulted and freed again at each of its calls. Contents are NOT initialised: the
// user writes every element it reads. Not copyable. Use one `static thread_local` instance per use.
class ScratchFloats {
public:
    ScratchFloats() : Data(NULL), Capacity(0) {}
    ~ScratchFloats() { delete [] Data; }
    float * Get(size_t n) {
        if (n > Capacity) {
            delete [] Data;
            Data = NULL;
            Capacity = 0;
            Data = new float[n];
            Capacity = n;
        }
        return Data;
    }
private:
    ScratchFloats(const ScratchFloats &);
    ScratchFloats & operator=(const ScratchFloats &);
    float * Data;
    size_t Capacity;
};

// Running maximum with the semantics of TreeEM::GetMaxArray<float>: starts at -FLT_MAX, an element replaces it when
// `max<x`, so NaN never does.
class LaneMax {
public:
    LaneMax() { for (int t = 0; t < Lanes; t++) V[t] = -FLT_MAX; }
    void Add(int lane, float x) { if (V[lane] < x) V[lane] = x; }
    float Result() const {
        float M = -FLT_MAX;
        for (int t = 0; t < Lanes; t++) if (M < V[t]) M = V[t];
        return M;
    }
    float V[Lanes];
};

// TreeEM::GetMaxArray<float>(A, n)
inline float MaxOf(const float * A, size_t n) {
    if (A == NULL) return -FLT_MAX;
    LaneMax M;
    size_t i = 0;
    for (; i + Lanes <= n; i += Lanes)
        for (int t = 0; t < Lanes; t++) M.Add(t, A[i + t]);
    for (; i < n; i++) M.Add(0, A[i]);
    return M.Result();
}

// Smallest and largest value of A[0..n) as the loop of TreeEM::IsPriorsAdaptedProbabilityType: the bounds start at
// +-1E32 and an element replaces one when it is strictly beyond it (NaN never does).
inline void MinMax(const float * A, size_t n, float & Min, float & Max) {
    float Lo[Lanes], Hi[Lanes];
    for (int t = 0; t < Lanes; t++) { Lo[t] = 1E32; Hi[t] = -1E32; }
    size_t i = 0;
    for (; i + Lanes <= n; i += Lanes) {
        for (int t = 0; t < Lanes; t++) {
            const float x = A[i + t];
            if (x > Hi[t]) Hi[t] = x;
            if (x < Lo[t]) Lo[t] = x;
        }
    }
    for (; i < n; i++) {
        const float x = A[i];
        if (x > Hi[0]) Hi[0] = x;
        if (x < Lo[0]) Lo[0] = x;
    }
    Min = 1E32;
    Max = -1E32;
    for (int t = 0; t < Lanes; t++) {
        if (Hi[t] > Max) Max = Hi[t];
        if (Lo[t] < Min) Min = Lo[t];
    }
}

// Responsibilities of the masked voxels spread over the whole volume (the "ap_scatter" loop of AdaptPriors):
// Out[i] is the next value of NormResp where L2S[i]>=0 and 0 elsewhere. Returns the maximum of Out (the value that
// the code printed with GetMaxArray).
inline float ScatterResp(const int * L2S, const float * NormResp, float * Out, size_t n) {
    LaneMax M;
    size_t i = 0;
    for (; i + Lanes <= n; i += Lanes) {
        for (int t = 0; t < Lanes; t++) {
            float v = 0;
            if (L2S[i + t] >= 0) {
                v = *NormResp;
                NormResp++;
            }
            Out[i + t] = v;
            M.Add(t, v);
        }
    }
    for (; i < n; i++) {
        float v = 0;
        if (L2S[i] >= 0) {
            v = *NormResp;
            NormResp++;
        }
        Out[i] = v;
        M.Add(0, v);
    }
    return M.Result();
}

// AtlasWeight>=1: Out[i] = InitScale*P[i], where InitScale = NormalisedWeight*Weight is computed once (the code
// evaluated `NormalisedWeight*Weight*P[i]`, left to right, which is `(NormalisedWeight*Weight)*P[i]`). MaxP and MaxOut
// are the maxima of P and of Out.
inline void InitScaled(const float * P, float * Out, size_t n, float InitScale, float & MaxP, float & MaxOut) {
    LaneMax MP, MO;
    size_t i = 0;
    for (; i + Lanes <= n; i += Lanes) {
        for (int t = 0; t < Lanes; t++) {
            const float p = P[i + t];
            const float s = InitScale * p;
            Out[i + t] = s;
            MP.Add(t, p);
            MO.Add(t, s);
        }
    }
    for (; i < n; i++) {
        const float p = P[i];
        const float s = InitScale * p;
        Out[i] = s;
        MP.Add(0, p);
        MO.Add(0, s);
    }
    MaxP = MP.Result();
    MaxOut = MO.Result();
}

// Last step of AdaptPriors with AtlasWeight<1. On entry InOut holds the blurred responsibilities T; on exit
//     InOut[i] = InitScale*P[i] + OneMinusWeight*T[i]                 (KeepInit false)
//     InOut[i] = max(P[i], InitScale*P[i] + OneMinusWeight*T[i])      (KeepInit true, std::max(a,b) = (a<b)?b:a)
// which is what the code did in three steps (S[i]=InitScale*P[i]; S[i]+=OneMinusWeight*T[i]; S[i]=max(Init[i],S[i]))
// with S in a second volume. The sum is S[i] + (OneMinusWeight*T[i]) with the same two operands, each rounded to float
// as before. MaxP, MaxInit, MaxT are the maxima of P, of InitScale*P and of T (only printed).
inline void CombineAdapted(const float * P, float * InOut, size_t n, float InitScale, float OneMinusWeight, bool KeepInit,
                           float & MaxP, float & MaxInit, float & MaxT) {
    LaneMax MP, MI, MT;
    size_t i = 0;
    for (; i + Lanes <= n; i += Lanes) {
        for (int t = 0; t < Lanes; t++) {
            const float p = P[i + t];
            const float tmp = InOut[i + t];
            const float init = InitScale * p;
            MP.Add(t, p);
            MI.Add(t, init);
            MT.Add(t, tmp);
            float s = init;
            s += OneMinusWeight * tmp;
            if (KeepInit) s = (p < s) ? s : p;
            InOut[i + t] = s;
        }
    }
    for (; i < n; i++) {
        const float p = P[i];
        const float tmp = InOut[i];
        const float init = InitScale * p;
        MP.Add(0, p);
        MI.Add(0, init);
        MT.Add(0, tmp);
        float s = init;
        s += OneMinusWeight * tmp;
        if (KeepInit) s = (p < s) ? s : p;
        InOut[i] = s;
    }
    MaxP = MP.Result();
    MaxInit = MI.Result();
    MaxT = MT.Result();
}

// ---- normalisation of the adapted priors over the classes ------------------------------------------------------

// True when no voxel has |sum over the C classes of P[c][i] - 1| > 1E-6, the test of
// TreeEM::ArePriorsAdaptedNormalised (the sum is a double, added in the order of the classes). Done for blocks of
// voxels one class at a time, and it stops at the first block that has a voxel that fails.
inline bool SumsAreOne(const float * const * P, int C, size_t n) {
    double Sum[Block];
    for (size_t i0 = 0; i0 < n; i0 += Block) {
        const int m = (n - i0 < (size_t)Block) ? (int)(n - i0) : (int)Block;
        for (int j = 0; j < m; j++) Sum[j] = 0;
        for (int c = 0; c < C; c++) {
            const float * Pc = P[c] + i0;
            for (int j = 0; j < m; j++) Sum[j] += (double)Pc[j];
        }
        for (int j = 0; j < m; j++) {
            if (fabs(Sum[j] - 1) > 1E-6) return false;
        }
    }
    return true;
}

// One class of a block, the arithmetic of the normalisation of TreeEM::NormalisePriorsAdapted: where the sum is > 0
// the value below 1E-6 is set to 0 and divided by the sum (a double division, rounded to float); where it is not,
// the value is 1/C (Fill).
inline void NormaliseSpanInPlace(float * P, const double * Sum, int m, float Fill) {
    for (int j = 0; j < m; j++) {
        if (Sum[j] > 0) {
            if (P[j] < 1E-6) {
                P[j] = 0;
            }
            P[j] /= Sum[j];
        }
        else { // taking care of the breaking case where the normalisation factor is 0
            P[j] = Fill;
        }
    }
}

// The same, reading In and writing Out (distinct arrays), for priors shared with another tree: the normalised copy
// is written straight into the node's new private array instead of first copying the shared one and then
// normalising the copy in place. Same values: a float that is set to 0 and then divided is 0/Sum, as below.
inline void NormaliseSpanCopy(const float * __restrict In, float * __restrict Out, const double * Sum, int m, float Fill) {
    for (int j = 0; j < m; j++) {
        if (Sum[j] > 0) {
            float p = In[j];
            if (p < 1E-6) {
                p = 0;
            }
            p /= Sum[j];
            Out[j] = p;
        }
        else {
            Out[j] = Fill;
        }
    }
}

// Normalisation of C priors volumes of n voxels: for each voxel the sum of the classes (double, in the order of the
// classes) is formed first, then every class is divided by it. In[c] is read, the result goes to Out[c]; Out[c] may
// be the same array as In[c] (in place) or a different one that does not overlap it.
// Same arithmetic per voxel as the voxel-by-voxel loop of the original code (see NormalisePriorsAdapted), done for
// blocks of Block voxels one class at a time so every pass streams through one array.
inline void NormaliseClasses(const float * const * In, float * const * Out, int C, size_t n) {
    const float Fill = (float)1.0 / C;
    double Sum[Block];
    for (size_t i0 = 0; i0 < n; i0 += Block) {
        const int m = (n - i0 < (size_t)Block) ? (int)(n - i0) : (int)Block;
        for (int j = 0; j < m; j++) Sum[j] = 0;
        for (int c = 0; c < C; c++) { // calculation of the normalising factor
            const float * P = In[c] + i0;
            for (int j = 0; j < m; j++) Sum[j] += (double)P[j];
        }
        for (int c = 0; c < C; c++) { // normalisation of the priors data
            if (Out[c] == In[c]) NormaliseSpanInPlace(Out[c] + i0, Sum, m, Fill);
            else NormaliseSpanCopy(In[c] + i0, Out[c] + i0, Sum, m, Fill);
        }
    }
}

}  // namespace bamos_priors

#endif
