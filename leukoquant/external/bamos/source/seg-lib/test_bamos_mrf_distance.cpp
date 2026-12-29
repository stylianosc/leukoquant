// Host test: the MRF neighbour sums as TreeEM::SumNeighboursNormRespInto computes them (a gather in a fixed order with
// the divisors of _bamos_mrf_distance.h) against the original scatter loop, bit for bit, for cubic and non-cubic voxels.
#include "_bamos_mrf_distance.h"

#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

namespace {

// The loop of the original TreeEM::GetSumNeighboursNormResp_bis (commit 786cece). It must stay the original code, not a
// rewrite of it. The one thing that can be switched is the divisor: Original = as the original reads it (DistanceFactor
// indexed with the axis number), otherwise the corrected index (the neighbour number).
bool Original = false;
void cpu_sum_neighbours(const float* NormRespToUse, const int* L2S_PTR, const int* S2L_Base, const int Dim[3],
                        const float* PixDim, int numelmasked, float* SumNeighboursNormResp) {
    for (int i = 0; i < numelmasked; i++) {
        SumNeighboursNormResp[i] = 0;
    }
    int Shift[3];
    Shift[0] = 1;
    Shift[1] = Dim[0];
    Shift[2] = Shift[1] * Dim[1];
    const int NeighbourShift[6] = {-Shift[0], Shift[0], -Shift[1], Shift[1], -Shift[2], Shift[2]};
    const int NeighbourTrans[6] = {-1, 1, -1, 1, -1, 1};
    float DistanceFactor[6];
    for (int d = 0; d < 3; d++) {
        DistanceFactor[2 * d] = PixDim[d + 1];
        DistanceFactor[2 * d + 1] = PixDim[d + 1];
    }
    for (int i = 0; i < numelmasked; i++) {
        int IndexL = S2L_Base[i];
        int Coord[3];
        int tmp = IndexL;
        for (int d = 2; d >= 0; d--) {
            Coord[d] = tmp / Shift[d];
            tmp -= Coord[d] * Shift[d];
        }
        for (int n = 0; n < 6; n++) {
            int dimn = n / 2;
            int CoordTest = Coord[dimn] + NeighbourTrans[n];
            if (CoordTest > 0 && CoordTest <= Dim[dimn] - 1) {
                int IndexN = IndexL + NeighbourShift[n];
                int shortIndexN = L2S_PTR[IndexN];
                if (shortIndexN >= 0) {
                    SumNeighboursNormResp[shortIndexN] += NormRespToUse[shortIndexN] / DistanceFactor[Original ? dimn : n];
                }
            }
        }
    }
}

// The gather of TreeEM::SumNeighboursNormRespInto: below d=2,1,0, then above d=0,1,2.
void gather(const float* x, const int* L2S, const int* S2L, const int Dim[3], const float* pixdim, int n, float* out) {
    float Div[6];
    bamos::mrf_distance_divisors(pixdim, Div, Original);
    const int Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
    for (int j = 0; j < n; j++) {
        int Coord[3];
        int tmp = S2L[j];
        for (int d = 2; d >= 0; d--) {
            Coord[d] = tmp / Shift[d];
            tmp -= Coord[d] * Shift[d];
        }
        float Acc = 0;
        for (int d = 2; d >= 0; d--)
            if (Coord[d] > 0 && Coord[d] <= Dim[d] - 1 && L2S[S2L[j] - Shift[d]] >= 0) Acc += x[j] / Div[2 * d];
        for (int d = 0; d < 3; d++)
            if (Coord[d] > 0 && Coord[d] < Dim[d] - 1 && L2S[S2L[j] + Shift[d]] >= 0) Acc += x[j] / Div[2 * d + 1];
        out[j] = Acc;
    }
}

}  // namespace

int main() {
    // Voxel sizes found in the 150 validation subjects, plus one with three different sizes.
    const float Sizes[][3] = {{1.f, 1.f, 1.f},           {1.2f, 1.0546875f, 1.0546875f}, {1.2f, 1.0547f, 1.0547f},
                              {1.000002f, 1.f, 1.f},     {0.999998f, 1.f, 1.f},          {0.9f, 1.1f, 3.f}};
    const int Dim[3] = {61, 47, 39};
    const int numel = Dim[0] * Dim[1] * Dim[2];
    bool ok = true;
    // Without the switch the corrected sizes must be in use.
    ok = std::getenv("BAMOS_ORIGINAL_MRF_SPACING") != NULL || !bamos::original_mrf_spacing();
    for (bool o : {false, true})
    for (const auto& Size : Sizes) {
        Original = o;
        std::mt19937 rng(7);
        std::uniform_real_distribution<float> U(0.f, 1.f);
        std::vector<int> L2S(numel, -1), S2L;
        for (int i = 0; i < numel; i++) {
            if (U(rng) < 0.8f) {  // the mask touches every face of the volume
                L2S[i] = (int)S2L.size();
                S2L.push_back(i);
            }
        }
        const int n = (int)S2L.size();
        std::vector<float> x(n), a(n), b(n);
        for (float& v : x) v = U(rng);
        const float pixdim[8] = {1.f, Size[0], Size[1], Size[2], 1.f, 1.f, 1.f, 1.f};
        cpu_sum_neighbours(x.data(), L2S.data(), S2L.data(), Dim, pixdim, n, a.data());
        gather(x.data(), L2S.data(), S2L.data(), Dim, pixdim, n, b.data());
        int diff = 0;
        for (int j = 0; j < n; j++) diff += std::memcmp(&a[j], &b[j], sizeof(float)) != 0;
        std::printf("%s sizes, voxel %g x %g x %g: %d of %d sums differ\n", o ? "original" : "corrected", Size[0], Size[1], Size[2], diff, n);
        ok = ok && diff == 0;
        // The two choices must agree for cubic voxels and differ for others.
        std::vector<float> c(n);
        Original = !o;
        gather(x.data(), L2S.data(), S2L.data(), Dim, pixdim, n, c.data());
        const bool same = std::memcmp(b.data(), c.data(), n * sizeof(float)) == 0;
        const bool cubic = Size[0] == Size[1] && Size[1] == Size[2];
        if (same != cubic) std::printf("the switch has the wrong effect here\n");
        ok = ok && same == cubic;
    }
    std::printf("%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
