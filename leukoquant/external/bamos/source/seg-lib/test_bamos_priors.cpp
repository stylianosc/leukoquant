// [leukoquant] The loops of the prior adaptation (_bamos_priors.h, bamos_blur::GaussianBlurRenormalisedInto) against the
// code they replace, bit for bit. The references below are the loops of _TreeEM_new.cpp as they were (AdaptPriors,
// NormalisePriorsAdapted, ArePriorsAdaptedNormalised, IsPriorsAdaptedProbabilityType), written out verbatim with the
// pointers made parameters. Built with the flags of the program (no -ffp-contract=off): a fused multiply-add in the new
// code would show here. Exit status 0 when everything matches.
#include "_bamos_priors.h"
#include "_bamos_blur.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
using namespace std;

#define PrecisionTYPE double  // as in _TreeEM_new.h

static int Failures = 0;
static void Check(bool Ok, const char * What) {
    if (!Ok) {
        printf("FAIL  %s\n", What);
        Failures++;
    }
}

static unsigned long long RngState = 88172645463325252ULL;
static unsigned Rng() {  // xorshift64
    RngState ^= RngState << 13;
    RngState ^= RngState >> 7;
    RngState ^= RngState << 17;
    return (unsigned)(RngState >> 11);
}
static float Uniform() { return (Rng() & 0xFFFFFF) / 16777216.0f; }

static bool SameBits(const float * A, const float * B, size_t n) { return memcmp(A, B, n * sizeof(float)) == 0; }
// The printed maxima: equal as values (they differ at most in the sign of a zero, which prints the same up to "-0")
static bool SameValue(float A, float B) { return A == B || (A != A && B != B); }

// Priors-like data: zeros, tiny values, values up to a little above 1, a few negatives and (optionally) NaN/inf.
static void FillPriors(vector<float> & V, bool Odd) {
    for (size_t i = 0; i < V.size(); i++) {
        const unsigned r = Rng() % 100;
        float x;
        if (r < 30) x = 0;
        else if (r < 40) x = Uniform() * 1E-6f;
        else if (r < 45) x = 1;
        else if (r < 50) x = 1 + Uniform() * 1E-3f;
        else x = Uniform();
        if (Odd) {
            const unsigned q = Rng() % 200;
            if (q == 0) x = -Uniform();
            else if (q == 1) x = numeric_limits<float>::quiet_NaN();
            else if (q == 2) x = numeric_limits<float>::infinity();
            else if (q == 3) x = -0.0f;
        }
        V[i] = x;
    }
}

// ---- references ------------------------------------------------------------------------------------------------

template <class T> static T RefMax(T * ArrayToMax, int numel) {  // TreeEM::GetMaxArray
    if (ArrayToMax == NULL) return -numeric_limits<T>::max();
    T MaxResult = -numeric_limits<T>::max();
    for (int i = 0; i < numel; i++) {
        if (MaxResult < ArrayToMax[i]) MaxResult = ArrayToMax[i];
    }
    return MaxResult;
}

static void RefMinMax(const float * Priors_PTR, int numel, float & minPriors, float & maxPriors) {
    maxPriors = -1E32;
    minPriors = 1E32;
    for (int i = 0; i < numel; i++, Priors_PTR++) {
        if ((*Priors_PTR) > maxPriors) maxPriors = (*Priors_PTR);
        if ((*Priors_PTR) < minPriors) minPriors = (*Priors_PTR);
    }
}

// ArePriorsAdaptedNormalised, voxel by voxel
static bool RefAreNormalised(vector<const float *> P, int numel) {
    int numbclasses = (int)P.size();
    PrecisionTYPE sumCheck = 0;
    for (int i = 0; i < numel; i++) {
        sumCheck = 0;
        for (int c = 0; c < numbclasses; c++) {
            sumCheck += (PrecisionTYPE)*P[c];
            P[c]++;
        }
        if (fabs(sumCheck - 1) > 1E-6) return 0;
    }
    return 1;
}

// NormalisePriorsAdapted, voxel by voxel (the loop that the blocked version replaced)
static void RefNormalise(vector<float *> PriorsData_PTR, int numel) {
    int numbchild = (int)PriorsData_PTR.size();
    PrecisionTYPE tmpSum = 0;
    for (int i = 0; i < numel; i++) {
        tmpSum = 0;
        for (int c = 0; c < numbchild; c++) tmpSum += (PrecisionTYPE)(*PriorsData_PTR[c]);
        for (int c = 0; c < numbchild; c++) {
            if (tmpSum > 0) {
                if ((*PriorsData_PTR[c]) < 1E-6) (*PriorsData_PTR[c]) = 0;
                (*PriorsData_PTR[c]) /= tmpSum;
            }
            else {
                (*PriorsData_PTR[c]) = (float)1.0 / numbchild;
            }
        }
        for (int c = 0; c < numbchild; c++) PriorsData_PTR[c]++;
    }
}

// AdaptPriors, as it was: three volumes, separate passes, printed maxima by GetMaxArray. Blurred is the blur result.
static void RefAdapt(const float * Priors, const int * L2S, const float * NormResp, const float * Blurred, int numel,
                     float NormalisedWeight, float Weight, bool flag_comp_init, float * SmoothedPriors,
                     float * Printed /* [Priors, SmoothedInit, ImageResp, Smoothed] */) {
    const float * Priors_PTR = Priors;
    float * InitPriors = new float[numel];
    Printed[0] = RefMax(const_cast<float *>(Priors_PTR), numel);
    for (int i = 0; i < numel; i++, Priors_PTR++) {
        SmoothedPriors[i] = NormalisedWeight * (Weight) * (*Priors_PTR);
        InitPriors[i] = (*Priors_PTR);
    }
    Printed[1] = RefMax(SmoothedPriors, numel);
    if (Weight >= 1) {
        delete [] InitPriors;
        return;
    }
    float * ImageResp = new float[numel];
    const float * NormResp_PTR = NormResp;
    const int * L2S_PTR = L2S;
    for (int i = 0; i < numel; i++, L2S_PTR++) {
        if (*L2S_PTR >= 0) {
            ImageResp[i] = *NormResp_PTR;
            NormResp_PTR++;
        }
        else {
            ImageResp[i] = 0;
        }
    }
    Printed[2] = RefMax(ImageResp, numel);
    Printed[3] = RefMax(const_cast<float *>(Blurred), numel);
    for (int i = 0; i < numel; i++) {
        SmoothedPriors[i] += (1 - Weight) * Blurred[i];
        if (flag_comp_init) {
            SmoothedPriors[i] = max(InitPriors[i], SmoothedPriors[i]);
        }
    }
    delete [] ImageResp;
    delete [] InitPriors;
}

// ---- tests -----------------------------------------------------------------------------------------------------

static void TestMaxMinMax() {
    const size_t Sizes[] = {0, 1, 7, 8, 9, 15, 16, 1000, 4097};
    for (size_t s = 0; s < sizeof(Sizes) / sizeof(Sizes[0]); s++) {
        for (int rep = 0; rep < 20; rep++) {
            vector<float> V(Sizes[s]);
            FillPriors(V, rep % 2 == 1);
            if (rep % 5 == 4) for (size_t i = 0; i < V.size(); i++) V[i] = -V[i];  // all below zero: the -1E32 / -FLT_MAX starts matter
            float Mn, Mx, RMn, RMx;
            bamos_priors::MinMax(V.data(), V.size(), Mn, Mx);
            RefMinMax(V.data(), (int)V.size(), RMn, RMx);
            Check(SameValue(Mn, RMn) && SameValue(Mx, RMx), "MinMax");
            Check(SameValue(bamos_priors::MaxOf(V.data(), V.size()), RefMax(V.data(), (int)V.size())), "MaxOf");
        }
    }
    Check(bamos_priors::MaxOf(NULL, 5) == -numeric_limits<float>::max(), "MaxOf NULL");
    // values beyond the +-1E32 start: the scalar loop never replaces its start by them
    float Big[3] = {2E32f, -3E32f, 1E31f};
    float Mn, Mx, RMn, RMx;
    bamos_priors::MinMax(Big, 3, Mn, Mx);
    RefMinMax(Big, 3, RMn, RMx);
    Check(SameValue(Mn, RMn) && SameValue(Mx, RMx), "MinMax beyond start");
}

static void TestAdapt() {
    const int Sizes[] = {1, 5, 8, 9, 100, 1000, 4099};
    for (size_t s = 0; s < sizeof(Sizes) / sizeof(Sizes[0]); s++) {
        const int numel = Sizes[s];
        for (int rep = 0; rep < 40; rep++) {
            vector<float> Priors(numel);
            FillPriors(Priors, false);
            vector<int> L2S(numel);
            int Masked = 0;
            for (int i = 0; i < numel; i++) {
                const bool In = (Rng() % 100) < 60;
                L2S[i] = In ? Masked++ : -1;
            }
            vector<float> NormResp(Masked + 1);
            for (size_t i = 0; i < NormResp.size(); i++) NormResp[i] = Uniform();
            // the blur: the new in-place version against the allocating one that was in use
            vector<float> Blurred(numel);
            const float NormalisedWeight = (rep % 3 == 0) ? 1.0f : 0.37f + Uniform();
            const float Weights[] = {0.0f, 0.25f, 0.5f, 0.8f, 1.0f, 0.1f};
            const float Weight = Weights[rep % 6];
            const bool Keep = (rep % 4) == 1;
            // blurred responsibilities of the first stage: any array will do for this test (the blur is tested apart)
            for (int i = 0; i < numel; i++) Blurred[i] = Uniform() * (rep % 7 == 0 ? 0.0f : 1.0f);

            vector<float> Ref(numel);
            float RefPrinted[4] = {0, 0, 0, 0};
            RefAdapt(Priors.data(), L2S.data(), NormResp.data(), Blurred.data(), numel, NormalisedWeight, Weight, Keep,
                     Ref.data(), RefPrinted);

            // new path, as AdaptPriors runs it
            const float InitScale = NormalisedWeight * Weight;
            vector<float> Out(numel, -1.0f);
            float Printed[4] = {0, 0, 0, 0};
            if (Weight >= 1) {
                bamos_priors::InitScaled(Priors.data(), Out.data(), numel, InitScale, Printed[0], Printed[1]);
                Check(SameBits(Out.data(), Ref.data(), numel), "InitScaled values");
                Check(SameValue(Printed[0], RefPrinted[0]) && SameValue(Printed[1], RefPrinted[1]), "InitScaled maxima");
            }
            else {
                vector<float> Image(numel);
                Printed[2] = bamos_priors::ScatterResp(L2S.data(), NormResp.data(), Image.data(), numel);
                Check(SameValue(Printed[2], RefPrinted[2]), "ScatterResp max");
                // ImageResp itself against the loop
                for (int i = 0, k = 0; i < numel; i++) {
                    const float Expect = L2S[i] >= 0 ? NormResp[k++] : 0.0f;
                    if (memcmp(&Expect, &Image[i], sizeof(float)) != 0) { Check(false, "ScatterResp values"); break; }
                }
                memcpy(Out.data(), Blurred.data(), numel * sizeof(float));
                bamos_priors::CombineAdapted(Priors.data(), Out.data(), numel, InitScale, 1 - Weight, Keep, Printed[0],
                                             Printed[1], Printed[3]);
                Check(SameBits(Out.data(), Ref.data(), numel), "CombineAdapted values");
                Check(SameValue(Printed[0], RefPrinted[0]) && SameValue(Printed[1], RefPrinted[1]) &&
                          SameValue(Printed[3], RefPrinted[3]),
                      "CombineAdapted maxima");
            }
        }
    }
}

static void TestBlur() {
    const int KernelFactors[] = {3, 5};
    const float Stds[] = {0.0f, -1.0f, 0.7f, 1.0f, 2.3f, 4.0f};
    for (int ndim = 1; ndim <= 3; ndim++) {
        for (int rep = 0; rep < 12; rep++) {
            vector<int> dim;
            size_t total = 1;
            for (int d = 0; d < ndim; d++) {
                const int n = 1 + (int)(Rng() % 19);
                dim.push_back(n);
                total *= n;
            }
            vector<float> In(total);
            FillPriors(In, false);
            const float Std = Stds[rep % 6];
            const int Factor = KernelFactors[rep % 2];
            float * Ref = bamos_blur::GaussianBlurRenormalised(In.data(), Std, dim, Factor);
            vector<float> Work(In), Result(total, -1.0f);
            bamos_blur::GaussianBlurRenormalisedInto(Work.data(), Result.data(), Std, dim, Factor);
            Check(SameBits(Ref, Result.data(), total), "GaussianBlurRenormalisedInto");
            delete [] Ref;
        }
    }
}

static void TestNormalise() {
    const int Sizes[] = {0, 1, 7, 1023, 1024, 1025, 2048, 5000};
    for (size_t s = 0; s < sizeof(Sizes) / sizeof(Sizes[0]); s++) {
        const int numel = Sizes[s];
        for (int C = 1; C <= 7; C++) {
            for (int mode = 0; mode < 4; mode++) {
                vector<vector<float> > A(C, vector<float>(numel));
                for (int c = 0; c < C; c++) FillPriors(A[c], false);
                if (mode == 1) {  // voxels whose classes are all 0 (sum 0: the 1/C case) and some that sum to exactly 1
                    for (int i = 0; i < numel; i += 3) for (int c = 0; c < C; c++) A[c][i] = 0;
                    for (int i = 1; i < numel; i += 5) { for (int c = 0; c < C; c++) A[c][i] = 0; A[0][i] = 1; }
                }
                if (mode == 2) {  // normalised input: every voxel sums to ~1
                    for (int i = 0; i < numel; i++) {
                        double sum = 0;
                        for (int c = 0; c < C; c++) { A[c][i] = Uniform() + 1E-3f; sum += A[c][i]; }
                        for (int c = 0; c < C; c++) A[c][i] = (float)(A[c][i] / sum);
                    }
                }
                // ---- the check
                vector<const float *> CP;
                for (int c = 0; c < C; c++) CP.push_back(A[c].data());
                const bool RefNorm = RefAreNormalised(CP, numel);
                Check(bamos_priors::SumsAreOne(CP.data(), C, numel) == RefNorm, "SumsAreOne");
                if (mode == 2 && numel > 0) {  // break one voxel late in the volume
                    A[C - 1][numel - 1] += 0.01f;
                    Check(bamos_priors::SumsAreOne(CP.data(), C, numel) == RefAreNormalised(CP, numel), "SumsAreOne late");
                    A[C - 1][numel - 1] -= 0.01f;
                }
                // ---- the normalisation: reference in place; new in place; new out of place (all classes, or alternate)
                vector<vector<float> > Ref(A), InPlace(A), Copy(A);
                vector<float *> RP;
                for (int c = 0; c < C; c++) RP.push_back(Ref[c].data());
                RefNormalise(RP, numel);

                vector<const float *> In1;
                vector<float *> Out1;
                for (int c = 0; c < C; c++) { In1.push_back(InPlace[c].data()); Out1.push_back(InPlace[c].data()); }
                bamos_priors::NormaliseClasses(In1.data(), Out1.data(), C, numel);

                vector<vector<float> > Dest(C, vector<float>(numel, -3.0f));
                vector<const float *> In2;
                vector<float *> Out2;
                for (int c = 0; c < C; c++) {
                    In2.push_back(Copy[c].data());
                    // alternate classes in place and out of place, as when only some of the arrays are shared
                    Out2.push_back(c % 2 == 0 ? Dest[c].data() : Copy[c].data());
                }
                bamos_priors::NormaliseClasses(In2.data(), Out2.data(), C, numel);
                for (int c = 0; c < C; c++) {
                    Check(SameBits(Ref[c].data(), InPlace[c].data(), numel), "NormaliseClasses in place");
                    const float * Got = (c % 2 == 0) ? Dest[c].data() : Copy[c].data();
                    Check(SameBits(Ref[c].data(), Got, numel), "NormaliseClasses out of place");
                    if (c % 2 == 0) Check(SameBits(A[c].data(), Copy[c].data(), numel), "shared source left unchanged");
                }
            }
        }
    }
}

int main() {
    TestMaxMinMax();
    TestAdapt();
    TestBlur();
    TestNormalise();
    if (Failures == 0) printf("test_bamos_priors: all match bit for bit\n");
    else printf("test_bamos_priors: %d FAILURES\n", Failures);
    return Failures == 0 ? 0 : 1;
}
