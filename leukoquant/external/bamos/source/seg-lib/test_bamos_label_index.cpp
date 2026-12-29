// [leukoquant] Test: _bamos_label_index.h gives exactly the results of the functions it replaces in
// TreeEM::CorrectInitialEMResultForWrongWMHoles / CorrectWMOforCSFInclusion:
//   - GetIndicesValue(labels, l, numel)            -> LabelVoxelIndex::indices(l)
//   - GetVolumeLabels (one scan per label)         -> counts in one pass
//   - ProportionNeighboursLesion(labels, l, ...)   -> border_voxels_outside + the same class proportions
// The "reference" functions below are transcriptions of the originals (TreeEM::CreateLesionBool,
// OpposeBoolArray, TranscribeArray, GetIndicesBorderLesion, GetListNeighbours_bis for 6 neighbours, where a
// neighbour outside the volume is the voxel itself). Random label images with blobs of all sizes, touching and
// not touching the faces of the volume, odd and even dimensions, and a single-voxel-thick volume.
// Build: g++ -O2 -I. test_bamos_label_index.cpp -o test_bamos_label_index   (exit code 0 on pass)
#include "_bamos_label_index.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

// --- transcription of GetListNeighbours_bis, case 6 (_Seg_Analysis.cpp) ---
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

// --- ProportionNeighboursLesion of the original, border part (CreateLesionBool, OpposeBoolArray, TranscribeArray,
// GetIndicesBorderLesion); returns the border voxels, in the original order ---
static vector<int> RefBorder(const int * Labels, int Label, const int * Dim, int numel) {
    int Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
    int maxLabel = 0; for (int i = 0; i < numel; i++) maxLabel = max(maxLabel, Labels[i]);
    vector<int> Result;
    if (maxLabel < Label) return Result;
    vector<int> Opp(numel);
    for (int i = 0; i < numel; i++) Opp[i] = (Labels[i] == Label) ? 0 : 1;
    int maxOpp = -1; for (int i = 0; i < numel; i++) maxOpp = max(maxOpp, Opp[i]);
    if (1 < 1 || 1 > maxOpp) return Result;
    for (int i = 0; i < numel; i++) {
        if (Opp[i] == 1) {
            bool border = false; int L[6];
            RefNeighbours6(L, i, Dim, Shift);
            for (int n = 0; n < 6; n++) if (Opp[L[n]] != 1) border = true;
            if (border) Result.push_back(i);
        }
    }
    return Result;
}

static vector<int> RefIndices(const int * A, int v, int numel) {
    vector<int> r; for (int i = 0; i < numel; i++) if (A[i] == v) r.push_back(i); return r;
}

static vector<int> RefVolumes(const int * A, int numel) {
    int maxLabel = -1; for (int i = 0; i < numel; i++) if (A[i] > maxLabel) maxLabel = A[i];
    vector<int> V(max(maxLabel, 0), 0);
    for (int l = 1; l <= maxLabel; l++) { int t = 0; for (int i = 0; i < numel; i++) if (A[i] == l) t++; V[l - 1] = t; }
    return V;
}

static unsigned long long Rng = 88172645463325252ULL;
static unsigned Next() { Rng ^= Rng << 13; Rng ^= Rng >> 7; Rng ^= Rng << 17; return (unsigned)(Rng >> 11); }

int main() {
    int fails = 0, checks = 0;
    const int Dims[][3] = {{17, 13, 11}, {16, 12, 10}, {9, 1, 7}, {5, 5, 5}, {24, 20, 18}, {1, 1, 6}};
    for (size_t t = 0; t < sizeof(Dims) / sizeof(Dims[0]); t++) {
        const int * Dim = Dims[t];
        const int numel = Dim[0] * Dim[1] * Dim[2];
        for (int rep = 0; rep < 12; rep++) {
            // random blobs: seeds with random labels grown a few steps, labels not contiguous, some 0
            vector<int> Lab(numel, 0);
            const int seeds = 3 + Next() % 25;
            for (int s = 0; s < seeds; s++) {
                int l = 1 + Next() % 40, i = Next() % numel;
                const int steps = Next() % 60;
                for (int k = 0; k < steps; k++) {
                    Lab[i] = l;
                    int c[3] = {i % Dim[0], (i / Dim[0]) % Dim[1], i / (Dim[0] * Dim[1])};
                    int d = Next() % 3, sgn = (Next() & 1) ? 1 : -1;
                    c[d] = min(max(c[d] + sgn, 0), Dim[d] - 1);
                    i = c[0] + c[1] * Dim[0] + c[2] * Dim[0] * Dim[1];
                }
            }
            if (rep == 11) fill(Lab.begin(), Lab.end(), 1);   // a component filling the volume: no border
            bamos_labels::LabelVoxelIndex Index(Lab.data(), numel);
            vector<int> Stamp(numel, 0);
            // volumes
            vector<int> V = RefVolumes(Lab.data(), numel);
            for (int l = 1; l <= (int)V.size(); l++) {
                checks++; if (Index.count(l) != V[l - 1]) { fails++; printf("FAIL volume of label %d\n", l); }
            }
            for (int l = 1; l <= Index.max_label() + 1; l++) {
                // indices
                vector<int> a = RefIndices(Lab.data(), l, numel), b = Index.indices(l);
                checks++; if (a != b) { fails++; printf("FAIL indices dim %d %d %d label %d\n", Dim[0], Dim[1], Dim[2], l); }
                // border (set equality; the original order is not kept, nor needed)
                vector<int> ra = RefBorder(Lab.data(), l, Dim, numel);
                vector<int> rb = bamos_labels::border_voxels_outside(Index, Lab.data(), l, Dim, Stamp);
                sort(rb.begin(), rb.end());
                checks++; if (ra != rb) { fails++; printf("FAIL border dim %d %d %d label %d: %zu vs %zu voxels\n", Dim[0], Dim[1], Dim[2], l, ra.size(), rb.size()); }
                for (int i = 0; i < numel; i++) if (Stamp[i] != 0) { fails++; printf("FAIL scratch not reset\n"); break; }
            }
        }
    }
    printf("%d checks, %d failures\n", checks, fails);
    printf(fails == 0 ? "ALL PASS\n" : "FAILED\n");
    return fails == 0 ? 0 : 1;
}
