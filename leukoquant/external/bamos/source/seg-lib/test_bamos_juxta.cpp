// [leukoquant] Test: _bamos_juxta.h gives exactly the results of the functions it replaces in
// TreeEM::CorrectInitialEMResultForWrongWMHoles:
//   - TreeEM::ComponentLabeling(Image, 6, Dim, Shift, thresh) (with RecurseCompLabel, RepassComponentsLabel,
//     RelabelComponents, GetListNeighbours for 6 neighbours)      -> bamos_juxta::label_components_6
//   - TreeEM::OrderedVolumeLabel(Labels, 1, numel) (GetVolumeLabels, GetCorrespondanceOrderedVolume, a bubble
//     sort)                                                        -> bamos_juxta::order_labels_by_volume
//   - TreeEM::IsOutsideMask                                        -> bamos_juxta::any_outside_mask
//   - the ordered label image of the loop                           -> raw labels + VolumeOrder::Inverse (same border voxels)
// The "Ref" functions are line-by-line transcriptions of the originals (_TreeEM_new.cpp, "METHODS TO AVOID
// ISLANDS / HOLES in WM"); the only change is that the limit of 1000 sweeps of RecurseCompLabel is a parameter,
// so that the case in which the original gives up (the new function must then report it and not guess) is
// reached on small volumes, and that the "Have to go out" message sets a flag. Volumes: random binary and
// three-valued images (values equal to the threshold included) of several densities and shapes, flat and thin
// volumes, components touching the faces, single-voxel components (the label-0 seed quirk), snakes that need many
// sweeps. Build: g++ -O2 -std=c++14 -ffp-contract=off -I. test_bamos_juxta.cpp -o test_bamos_juxta  (exit 0 = pass)
#include "_bamos_juxta.h"
#include "_bamos_label_index.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

static bool GaveUp = false;   // RecurseCompLabel printed "Have to go out"

// --- GetListNeighbours, case 6 ---
static void RefNeighbours6(int * List, int CurrentIndex, const int * Dim, const int * Shift) {
    int c[3]; int tmp = CurrentIndex;
    for (int i = 2; i >= 0; i--) { c[i] = tmp / Shift[i]; tmp -= c[i] * Shift[i]; }
    for (int n = 0; n < 6; n++) List[n] = 0;
    for (int x = -1; x <= 1; x++) for (int y = -1; y <= 1; y++) for (int z = -1; z <= 1; z++) {
        if (abs(z) + abs(x) + abs(y) == 1) {
            int ni[3] = {c[0] + x, c[1] + y, c[2] + z};
            bool out = false;
            for (int d = 0; d < 3; d++) if (ni[d] < 0 || ni[d] > Dim[d] - 1) { out = true; break; }
            int neigh = abs(x) * 0 + abs(y) * 2 + abs(z) * 4;
            if (x + y + z > 0) neigh++;
            List[neigh] = out ? CurrentIndex : ni[0] * Shift[0] + ni[1] * Shift[1] + ni[2] * Shift[2];
        }
    }
}

static int RefMaxSweeps = 1000;

static void RefRecurse(const float * Data, int * PositionTmp, int Label, int * ComponentsLabel, int Neigh, const int * Dim, const int * Shift, float thresh, int & Times) {
    int numel = Dim[0] * Dim[1] * Dim[2];
    if (Times == RefMaxSweeps) { GaveUp = true; return; }
    else {
        for (int i = 0; i < numel; i++) {
            if (PositionTmp[i] == 1 && Times < RefMaxSweeps) {
                int N[6]; RefNeighbours6(N, i, Dim, Shift);
                for (int n = 0; n < Neigh; n++) {
                    if (Data[N[n]] >= thresh && ComponentsLabel[N[n]] == 0) {
                        PositionTmp[N[n]] = 1;
                        ComponentsLabel[N[n]] = Label;
                    }
                }
                PositionTmp[i] = 2;
            }
        }
        Times++;
    }
    bool flag_pos1 = 0;
    for (int i = 0; i < numel; i++) if (PositionTmp[i] == 1) { flag_pos1 = 1; break; }
    if (flag_pos1) RefRecurse(Data, PositionTmp, Label, ComponentsLabel, Neigh, Dim, Shift, thresh, Times);
}

static void RefRepass(int * ComponentsLabel, int Neigh, const int * Dim, const int * Shift) {
    int numel = Dim[0] * Dim[1] * Dim[2];
    int CountChange = 0;
    for (int i = 0; i < numel; i++) {
        if (ComponentsLabel[i] > 0) {
            int N[6]; RefNeighbours6(N, i, Dim, Shift);
            int LabelTmp = ComponentsLabel[i];
            for (int n = 0; n < Neigh; n++) {
                int LabelNeigh = ComponentsLabel[N[n]];
                if (LabelNeigh > 0 && LabelNeigh != LabelTmp) {
                    if (LabelTmp > LabelNeigh) ComponentsLabel[i] = LabelNeigh;
                    else ComponentsLabel[N[n]] = LabelTmp;
                    CountChange++;
                }
            }
        }
    }
    if (CountChange > 0) RefRepass(ComponentsLabel, Neigh, Dim, Shift);
}

static int RefGetMax(const int * A, int numel) {
    int m = -2147483647; for (int i = 0; i < numel; i++) if (m < A[i]) m = A[i]; return m;
}
static int RefLabelSize(int v, const int * A, int numel) { int c = 0; for (int i = 0; i < numel; i++) if (A[i] == v) c++; return c; }

static int RefAgain = 0;   // number of "Again change... " messages
static void RefRelabel(int * ComponentsLabel, const int * Dim) {
    int numel = Dim[0] * Dim[1] * Dim[2];
    int maxLabel = RefGetMax(ComponentsLabel, numel);
    bool flag_change = 0;
    for (int l = 0; l < maxLabel; l++) {
        int Size = RefLabelSize(l + 1, ComponentsLabel, numel);
        if (Size == 0) {
            flag_change = 1;
            for (int i = 0; i < numel; i++) if (ComponentsLabel[i] > l + 1) ComponentsLabel[i]--;
        }
    }
    if (flag_change) { RefAgain++; RefRelabel(ComponentsLabel, Dim); }
}

static vector<int> RefComponentLabeling(const float * Image, int Neigh, const int * Dim, const int * Shift, float thresh) {
    int numel = Dim[0] * Dim[1] * Dim[2];
    int Label = 0;
    vector<int> PositionTmp(numel, 0), ComponentsLabel(numel, 0);
    for (int x = 0; x < Dim[0]; x++) for (int y = 0; y < Dim[1]; y++) for (int z = 0; z < Dim[2]; z++) {
        int CurrentIndex = x * Shift[0] + y * Shift[1] + z * Shift[2];
        if (Image[CurrentIndex] > thresh && PositionTmp[CurrentIndex] == 0 && ComponentsLabel[CurrentIndex] == 0) {
            PositionTmp[CurrentIndex] = 1;
            ComponentsLabel[CurrentIndex] = Label++;
            int Times = 0;
            RefRecurse(Image, PositionTmp.data(), Label, ComponentsLabel.data(), Neigh, Dim, Shift, thresh, Times);
        }
    }
    RefRepass(ComponentsLabel.data(), Neigh, Dim, Shift);
    RefRelabel(ComponentsLabel.data(), Dim);
    return ComponentsLabel;
}

// --- OrderedVolumeLabel (MiniSize 1) ---
static vector<int> RefOrdered(const int * ComponentLabels, int numel) {
    int maxLabel = RefGetMax(ComponentLabels, numel);
    vector<int> VolumeLabels(max(maxLabel, 0), 0);
    for (int i = 0; i < numel; i++) if (ComponentLabels[i] >= 1) VolumeLabels[ComponentLabels[i] - 1]++;
    vector<int> OldVolumeLabels = VolumeLabels;
    // GetCorrespondanceOrderedVolume
    vector<int> Corresponding(max(maxLabel, 0)), Correspondance(max(maxLabel, 0));
    for (int l = 0; l < maxLabel; l++) { Corresponding[l] = l + 1; Correspondance[l] = l + 1; }
    bool flag_swap = 1;
    while (flag_swap) {
        flag_swap = 0;
        for (int l = 0; l < maxLabel - 1; l++) {
            if (VolumeLabels[l] < VolumeLabels[l + 1]) {
                swap(VolumeLabels[l], VolumeLabels[l + 1]);
                swap(Corresponding[l], Corresponding[l + 1]);
                flag_swap = 1;
            }
        }
    }
    for (int l1 = 0; l1 < maxLabel; l1++) for (int l2 = 1; l2 < maxLabel + 1; l2++) if (Corresponding[l1] == l2) Correspondance[l2 - 1] = l1 + 1;
    vector<int> New(numel);
    for (int i = 0; i < numel; i++) {
        New[i] = ComponentLabels[i];
        if (ComponentLabels[i] != 0) New[i] = Correspondance[ComponentLabels[i] - 1];
        if (ComponentLabels[i] > 0 && OldVolumeLabels[ComponentLabels[i] - 1] < 1) New[i] = 0;
    }
    return New;
}

static unsigned long long Rng = 88172645463325252ULL;
static unsigned Next() { Rng ^= Rng << 13; Rng ^= Rng >> 7; Rng ^= Rng << 17; return (unsigned)(Rng >> 11); }

int main() {
    int fails = 0, checks = 0, gaveUpCases = 0, okCases = 0, relabelRounds = 0;
    const int Dims[][3] = {{17, 13, 11}, {16, 12, 10}, {9, 1, 7}, {5, 5, 5}, {24, 20, 18}, {1, 1, 6}, {1, 9, 1}, {2, 2, 2}, {3, 4, 5}, {30, 6, 4}, {1, 1, 1}, {40, 30, 1}, {14, 14, 14}};
    const int Sweeps[] = {1000, 25, 4, 2, 60, 7, 1000};   // small limits make the original give up on a part of the volumes
    for (size_t t = 0; t < sizeof(Dims) / sizeof(Dims[0]); t++) {
        const int * Dim = Dims[t];
        const int numel = Dim[0] * Dim[1] * Dim[2];
        const int Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
        for (int rep = 0; rep < 160; rep++) {
            vector<float> Img(numel);
            const int mode = rep % 4;
            const unsigned density = 5 + Next() % 90;   // % of voxels set
            for (int i = 0; i < numel; i++) {
                unsigned r = Next() % 100;
                if (mode == 0) Img[i] = r < density ? 1.f : 0.f;
                else if (mode == 1) Img[i] = r < density ? 1.f : ((Next() % 4 == 0) ? 0.5f : 0.f);   // some voxels exactly at the threshold
                else if (mode == 2) Img[i] = r < density / 3 ? 1.f : 0.f;                              // sparse: many single voxels
                else Img[i] = r < 100 - density / 4 ? 1.f : 0.f;                                      // dense with holes: the "opposed parenchyma" shape
            }
            if (rep % 40 == 39) {   // a long snake that goes back and forth: needs many sweeps
                fill(Img.begin(), Img.end(), 0.f);
                int i = Next() % numel;
                for (int k = 0; k < numel; k++) {
                    Img[i] = 1.f;
                    int c[3] = {i % Dim[0], (i / Dim[0]) % Dim[1], i / (Dim[0] * Dim[1])};
                    int d = Next() % 3, sgn = (Next() & 1) ? 1 : -1;
                    c[d] = min(max(c[d] + sgn, 0), Dim[d] - 1);
                    i = c[0] + c[1] * Dim[0] + c[2] * Dim[0] * Dim[1];
                }
            }
            const float thresh = 0.5f;
            RefMaxSweeps = Sweeps[rep % 7];
            GaveUp = false; RefAgain = 0;
            vector<int> Ref = RefComponentLabeling(Img.data(), 6, Dim, Shift, thresh);
            relabelRounds += RefAgain;
            vector<int> Fast;
            bool ok = bamos_juxta::label_components_6(Img.data(), Dim, thresh, Fast, RefMaxSweeps);
            checks++;
            if (ok == GaveUp) { fails++; printf("FAIL cutoff detection dim %d %d %d rep %d: fast ok=%d, original gave up=%d\n", Dim[0], Dim[1], Dim[2], rep, (int)ok, (int)GaveUp); continue; }
            if (!ok) { gaveUpCases++; continue; }
            okCases++;
            checks++;
            if (Ref != Fast) { fails++; printf("FAIL labels dim %d %d %d rep %d\n", Dim[0], Dim[1], Dim[2], rep); continue; }
            if (RefAgain != 0) { fails++; printf("FAIL: the original relabelled (gaps) although the new function assumes none, dim %d %d %d rep %d\n", Dim[0], Dim[1], Dim[2], rep); }
            // ordering by volume
            vector<int> RefO = RefOrdered(Ref.data(), numel);
            bamos_juxta::VolumeOrder O = bamos_juxta::order_labels_by_volume(Ref.data(), numel);
            checks++;
            bool same = O.Contiguous;
            if (same) {
                for (int i = 0; i < numel; i++) {
                    int mapped = Ref[i] > 0 ? O.NewLabel[Ref[i]] : Ref[i];
                    if (mapped != RefO[i]) { same = false; break; }
                }
                for (int k = 1; k <= O.MaxLabel && same; k++) if (O.NewLabel[O.Inverse[k]] != k) same = false;
            }
            if (!same) { fails++; printf("FAIL ordering dim %d %d %d rep %d\n", Dim[0], Dim[1], Dim[2], rep); }
            // The loop of the correction never builds the ordered image: ordered component k is raw component
            // Inverse[k]. The border voxels the class proportions are computed from must be the same list (same
            // voxels in the same order) whether taken from the ordered image or from the raw one.
            if (same) {
                bamos_labels::LabelVoxelIndex IndexRaw(Ref.data(), numel), IndexOrd(RefO.data(), numel);
                vector<int> StampA(numel, 0), StampB(numel, 0);
                for (int k = 1; k <= O.MaxLabel; k++) {
                    vector<int> A = bamos_labels::border_voxels_outside(IndexOrd, RefO.data(), k, Dim, StampA);
                    vector<int> B = bamos_labels::border_voxels_outside(IndexRaw, Ref.data(), O.Inverse[k], Dim, StampB);
                    checks++;
                    if (A != B || IndexOrd.indices(k) != IndexRaw.indices(O.Inverse[k])) { fails++; printf("FAIL ordered vs raw component %d, dim %d %d %d rep %d\n", k, Dim[0], Dim[1], Dim[2], rep); }
                }
            }
            // ordering also for a labelling that does have gaps and ties (random labels): same function of the labels
            vector<int> Rand(numel);
            for (int i = 0; i < numel; i++) Rand[i] = (Next() % 3 == 0) ? 0 : 1 + Next() % 12;
            RefO = RefOrdered(Rand.data(), numel);
            O = bamos_juxta::order_labels_by_volume(Rand.data(), numel);
            // with gaps the original renumbers absent labels too; compare only where the shortcut is claimed valid
            if (O.Contiguous) {
                checks++;
                for (int i = 0; i < numel; i++) {
                    int mapped = Rand[i] > 0 ? O.NewLabel[Rand[i]] : Rand[i];
                    if (mapped != RefO[i]) { fails++; printf("FAIL ordering of random labels dim %d %d %d rep %d\n", Dim[0], Dim[1], Dim[2], rep); break; }
                }
            }
        }
    }
    // gaps: the ordering must report Contiguous == false
    {
        int L[6] = {1, 1, 3, 3, 3, 0};
        bamos_juxta::VolumeOrder O = bamos_juxta::order_labels_by_volume(L, 6);
        checks++; if (O.Contiguous) { fails++; printf("FAIL gap not detected\n"); }
    }
    // any_outside_mask
    {
        int L2S[8] = {0, 1, -1, 2, 3, -1, 4, 5};
        int A[3] = {0, 1, 3}, B[3] = {0, 2, 3};
        checks += 3;
        if (bamos_juxta::any_outside_mask(A, 3, L2S)) { fails++; printf("FAIL outside A\n"); }
        if (!bamos_juxta::any_outside_mask(B, 3, L2S)) { fails++; printf("FAIL outside B\n"); }
        if (bamos_juxta::any_outside_mask(A, 0, L2S)) { fails++; printf("FAIL outside empty\n"); }
    }
    printf("%d checks, %d failures (%d volumes labelled identically, %d where the original gives up and the new function says so)\n", checks, fails, okCases, gaveUpCases);
    printf(fails == 0 ? "ALL PASS\n" : "FAILED\n");
    return fails == 0 ? 0 : 1;
}
