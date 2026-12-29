// [leukoquant] Test: _bamos_lesion_local.h, with the original statistics functions called on gathered arrays, gives
// exactly the bits of the original full-volume computation in GetVectorOutliers. The references are the original
// functions themselves (still in _Seg_Analysis). Random blobs of all sizes, some on the faces of the volume and some
// touching each other diagonally, odd dimensions, a brain mask that cuts lesions, and a very large lesion (float
// sums of coordinates beyond 2^24, where the summation order matters). Exit code 0 on pass.
#include "_Seg_Analysis.h"
#include "_bamos_label_index.h"
#include "_bamos_lesion_local.h"

#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
using namespace std;
using namespace bamos_lesion;

static int Checks = 0, Failures = 0;
static void Check(bool ok, const char * What, int Label) {
    Checks++;
    if (!ok) { Failures++; if (Failures < 30) printf("FAIL %s, label %d\n", What, Label); }
}
// Bitwise: also distinguishes signed zeros and accepts equal NaNs.
static bool Same(const float * a, const float * b, size_t n) { return memcmp(a, b, n * sizeof(float)) == 0; }
static bool Same(float a, float b) { return Same(&a, &b, 1); }

static void TestVolume(int nx, int ny, int nz, int numbBlobs, float MaxRadius, unsigned Seed) {
    int Dim[3] = {nx, ny, nz}, Shift[3] = {1, nx, nx * ny};
    float PixDim[3] = {1.f, 0.9375f, 1.2f};
    const int numel = nx * ny * nz, numbmodal = 2;
    vector<int> DimVec(Dim, Dim + 3);
    mt19937 Rng(Seed);
    uniform_real_distribution<float> U(0.f, 1.f);

    unique_ptr<bool[]> Seg(new bool[numel]()), Flags(new bool[numel]), Tissue(new bool[numel]);
    vector<float> Seeds(numel, 0.f), Maps((size_t)numel * (numbmodal + 1));
    for (int b = 0; b < numbBlobs; b++) {
        const int c[3] = {(int)(U(Rng) * nx), (int)(U(Rng) * ny), (int)(U(Rng) * nz)};
        const float R = U(Rng) * MaxRadius;
        for (int z = max(0, (int)(c[2] - R)); z <= min(nz - 1, (int)(c[2] + R)); z++)
            for (int y = max(0, (int)(c[1] - R)); y <= min(ny - 1, (int)(c[1] + R)); y++)
                for (int x = max(0, (int)(c[0] - R)); x <= min(nx - 1, (int)(c[0] + R)); x++)
                    if ((x-c[0])*(x-c[0]) + (y-c[1])*(y-c[1]) + (z-c[2])*(z-c[2]) <= R*R) Seeds[x + nx*(y + ny*z)] = 1;
    }
    for (int i = 0; i < numel; i++) { Seg[i] = Seeds[i] > 0; Flags[i] = U(Rng) < 0.3f; Tissue[i] = !Flags[i] && U(Rng) < 0.5f; }
    for (size_t i = 0; i < Maps.size(); i++) Maps[i] = U(Rng) * 1.2f - 0.1f;

    int * Labels = ComponentLabeling(&Seeds[0], 6, Dim, Shift);
    const bamos_labels::LabelVoxelIndex Index(Labels, numel);
    // A brain mask that excludes a slab, in the L2S / S2L convention of TreeEM.
    vector<int> L2S(numel, -1), S2L;
    for (int i = 0; i < numel; i++) if (i % nx > nx / 5) { L2S[i] = S2L.size(); S2L.push_back(i); }
    const int numelmasked = S2L.size();
    vector<float> Masked(numelmasked); vector<vector<float> > Shifted(6, vector<float>(numelmasked));
    vector<float *> ShiftedPtr;
    for (int j = 0; j < numelmasked; j++) Masked[j] = Maps[S2L[j]];
    for (int s = 0; s < 6; s++) { for (int j = 0; j < numelmasked; j++) Shifted[s][j] = U(Rng); ShiftedPtr.push_back(&Shifted[s][0]); }
    float PixDimShift[6] = {PixDim[0], PixDim[0], PixDim[1], PixDim[1], PixDim[2], PixDim[2]};

    unique_ptr<bool[]> Opposed(OpposeBoolArray(Seg.get(), numel));
    unique_ptr<bool[]> BorderInt(CreateBorderExtFromBool(Opposed.get(), Dim, Shift, NULL));
    vector<float> Quantiles; Quantiles.push_back(0.1); Quantiles.push_back(0.5); Quantiles.push_back(0.9);
    vector<bool *> Tissues; Tissues.push_back(Flags.get()); Tissues.push_back(Tissue.get());

    for (int l = 1; l <= Index.max_label(); l++) {
        const vector<int> Vox = Index.indices(l);
        if (Vox.empty()) continue;
        const int n = Vox.size();
        unique_ptr<bool[]> Lesion(CreateLesionBool(Labels, l, numel));
        const AllTrue Mask(n);

        Check(GetCenterGravity(Lesion.get(), Dim) == CenterGravity(Vox, Dim), "centre of gravity", l);
        unique_ptr<int[]> RefBox(FindBoundingBox(Lesion.get(), Dim, Shift)), Box(BoundingBox(Vox, Labels, l, Dim, Shift));
        Check(memcmp(RefBox.get(), Box.get(), 6 * sizeof(int)) == 0, "bounding box", l);
        unique_ptr<int[]> RefCoord(ListCoordinatesBoolSeg(Lesion.get(), Dim, Shift));
        Check(memcmp(RefCoord.get(), &Coordinates(Vox, Dim, Shift)[0], 3 * n * sizeof(int)) == 0, "coordinates", l);

        // Bounding box and its dilation, as sets of voxels.
        unique_ptr<bool[]> RefBB(CreateBoolBoundingBox(RefBox.get(), Dim));
        unique_ptr<bool[]> RefDil(ErosionTemplate(RefBB.get(), 3, DimVec, 0));
        for (int dil = 0; dil < 2; dil++) {
            const bool * Ref = dil ? RefDil.get() : RefBB.get();
            vector<int> RefVox; for (int i = 0; i < numel; i++) if (Ref[i]) RefVox.push_back(i);
            const vector<int> BoxVox = BoxVoxels(Box.get(), Dim, dil == 1);
            Check(RefVox == BoxVox, dil ? "dilated box" : "box", l);
            unique_ptr<float[]> RefProp(ProportionFromBoolVec(const_cast<bool *>(Ref), Tissues, numel));
            Gathered<bool> T0(Tissues[0], BoxVox), T1(Tissues[1], BoxVox);
            vector<bool *> Local; Local.push_back(T0.get()); Local.push_back(T1.get());
            unique_ptr<float[]> Prop(ProportionFromBoolVec(AllTrue(BoxVox.size()).get(), Local, BoxVox.size()));
            Check(BoxVox.empty() || Same(RefProp.get(), Prop.get(), 2), "tissue proportions", l);
        }

        // Edge statistics (the 9 values of GetStatisticData per map).
        const vector<int> Border = SelectVoxels(Vox, BorderInt.get());
        if (!Border.empty()) {
            unique_ptr<float[]> RefEdge(EdginessBorderLesion(Lesion.get(), &Maps[numel], Dim, Shift, PixDim, numel, numbmodal));
            unique_ptr<bool[]> BorderLes(MultiplyElementwiseChoose<bool, bool, bool>(Lesion.get(), BorderInt.get(), numel));
            vector<float> Edge = Edginess(Border, Labels, l, &Maps[numel], Dim, Shift, PixDim, numel, numbmodal);
            for (int m = 0; m < numbmodal + 1; m++) {
                unique_ptr<float[]> A(GetStatisticData(&RefEdge[(size_t)m * numel], BorderLes.get(), numel));
                unique_ptr<float[]> B(GetStatisticData(&Edge[m * Border.size()], Mask.get(), (int)Border.size()));
                Check(Same(A.get(), B.get(), 9), "edge statistics", l);
            }
        }

        // Statistics over the lesion.
        const Gathered<float> G(&Maps[0], Vox, numbmodal + 1, numel);
        const Gathered<bool> F(Flags.get(), Vox);
        Check(Same(GetProportionAbove<bool, bool>(Flags.get(), Lesion.get(), 0, numel), GetProportionAbove<bool, bool>(F.get(), Mask.get(), 0, n)), "proportion", l);
        Check(Same(GetProportionAbove<float, bool>(&Maps[0], Lesion.get(), 0.4, numel), GetProportionAbove<float, bool>(G.get(), Mask.get(), 0.4, n)), "proportion above", l);
        Check(Same(GetMeanData(&Maps[0], Lesion.get(), numel), GetMeanData(G.get(), Mask.get(), n)), "mean", l);
        Check(Same(GetMin(&Maps[0], Lesion.get(), numel), GetMin(G.get(), Mask.get(), n)), "min", l);
        Check(Same(GetMaxArrayMasked(&Maps[0], Lesion.get(), numel), GetMaxArrayMasked(G.get(), Mask.get(), n)), "max", l);
        {
            unique_ptr<float[]> A(GetMeanDataMulti(&Maps[0], Lesion.get(), numel, 3)), B(GetMeanDataMulti(G.get(), Mask.get(), n, 3));
            Check(Same(A.get(), B.get(), 3), "mean multi", l);
            A.reset(GetMinDataMulti(&Maps[0], Lesion.get(), numel, 3)); B.reset(GetMinDataMulti(G.get(), Mask.get(), n, 3));
            Check(Same(A.get(), B.get(), 3), "min multi", l);
            A.reset(GetMaxDataMulti(&Maps[0], Lesion.get(), numel, 3)); B.reset(GetMaxDataMulti(G.get(), Mask.get(), n, 3));
            Check(Same(A.get(), B.get(), 3), "max multi", l);
            A.reset(GetVarianceDataMulti(&Maps[0], Lesion.get(), numel, 3)); B.reset(GetVarianceDataMulti(G.get(), Mask.get(), n, 3));
            Check(Same(A.get(), B.get(), 3), "variance multi", l);
            vector<float *> QA = GetQuantilesMulti(&Maps[0], Lesion.get(), numel, 3, Quantiles), QB = GetQuantilesMulti(G.get(), Mask.get(), n, 3, Quantiles);
            for (int m = 0; m < 3; m++) { Check(Same(QA[m], QB[m], 3), "quantiles", l); delete [] QA[m]; delete [] QB[m]; }
        }

        // Texture, on the arrays restricted to the brain mask.
        unique_ptr<bool[]> Short(CreateShort(Lesion.get(), &S2L[0], numelmasked));
        const vector<int> Pos = MaskedPositions(Vox, &L2S[0]);
        const Gathered<float> D(&Masked[0], Pos);
        vector<Gathered<float> > S; vector<float *> SP;
        for (int s = 0; s < 6; s++) { S.push_back(Gathered<float>(ShiftedPtr[s], Pos)); SP.push_back(S.back().get()); }
        unique_ptr<TextureDescriptors> TA(CreateTextureDescriptors(Short.get(), &Masked[0], ShiftedPtr, PixDimShift, numelmasked));
        unique_ptr<TextureDescriptors> TB(CreateTextureDescriptors(Mask.get(), D.get(), SP, PixDimShift, (int)Pos.size()));
        Check(Same(TA->Contrast, TB->Contrast) && Same(TA->Energy, TB->Energy) && Same(TA->Entropy, TB->Entropy)
              && Same(TA->Homogeneity, TB->Homogeneity) && Same(TA->Correlation, TB->Correlation), "texture", l);
        unique_ptr<TextureDescriptors1> UA(CreateTextureDescriptors1(Short.get(), &Masked[0], numelmasked));
        unique_ptr<TextureDescriptors1> UB(CreateTextureDescriptors1(Mask.get(), D.get(), (int)Pos.size()));
        Check(Same(UA->Mean, UB->Mean) && Same(UA->Variance, UB->Variance) && Same(UA->Skewness, UB->Skewness)
              && Same(UA->Kurtosis, UB->Kurtosis), "texture 1", l);
    }
    printf("volume %dx%dx%d: %d lesions\n", nx, ny, nz, Index.max_label());
    delete [] Labels;
}

// GetParamFromHistogram returns the means then the variances of the two axes. It used to add the variances to
// uninitialised memory: check the values after filling the allocator's free lists with garbage of that size.
static void TestHistogramParameters() {
    vector<int> Dims(2, 64);
    vector<float> Histogram(64 * 64, 0.f);
    Histogram[3 + 64 * 10] = 0.5f; Histogram[7 + 64 * 20] = 0.5f;   // means 5 and 15, variances 4 and 25
    const float Expected[4] = {5.f, 15.f, 4.f, 25.f};
    for (int Repeat = 0; Repeat < 50; Repeat++) {
        vector<float *> Dirty;
        for (int k = 0; k < 40; k++) { Dirty.push_back(new float[4]); for (int j = 0; j < 4; j++) Dirty.back()[j] = 1e6f; }
        for (size_t k = 0; k < Dirty.size(); k++) delete [] Dirty[k];
        unique_ptr<float[]> P(GetParamFromHistogram(&Histogram[0], Dims));
        Check(Same(P.get(), Expected, 4), "histogram means and variances", 0);
    }
}

int main() {
    TestHistogramParameters();
    TestVolume(41, 37, 29, 60, 5, 1);
    TestVolume(32, 48, 20, 90, 3, 2);      // many small, some touching
    TestVolume(25, 25, 25, 12, 14, 3);     // large, on the faces
    TestVolume(40, 30, 1, 25, 4, 4);       // one voxel thick
    TestVolume(230, 220, 60, 3, 120, 5);   // > 2^24 sums of coordinates
    Gathered<float> Null((const float *)NULL, vector<int>(3, 0));
    Check(Null.get() == NULL, "missing map stays missing", 0);
    printf("%d checks, %d failures\n", Checks, Failures);
    return Failures == 0 ? 0 : 1;
}
