// [leukoquant] Exact, linear-time replacements for the connected-component steps of
// TreeEM::CorrectInitialEMResultForWrongWMHoles (the juxtacortical WM hole correction).
//
// What they replace (TreeEM::ComponentLabeling with Neigh=6, then TreeEM::OrderedVolumeLabel with MiniSize=1):
//
//  * RecurseCompLabel sweeps the WHOLE volume once per "wave" of a component (up to 1000 waves per component)
//    and allocates a neighbour list for every voxel it visits; RelabelComponents counts the voxels of each
//    label with a full-volume pass per label; RepassComponentsLabel and the ordering do more full passes.
//    With hundreds of components of a 10^7-voxel volume this is most of the ~12 s the correction took.
//
//  * The labels the original produces are not "1..K in discovery order" but a quirk that has to be kept
//    bit for bit (the owner requires identical output). Reading ComponentLabeling:
//      - the seeds are visited with x as the slowest and z as the fastest index (not in memory order), so
//        component number j (0-based) is the j-th component met in that order (key = x*Dim1*Dim2+y*Dim2+z);
//      - a seed gets the label j BEFORE the label counter is incremented, and the voxels reached from it get
//        j+1; for j >= 1 the seed (label j != 0) is never relabelled, and RepassComponentsLabel then lowers
//        the whole component to the smallest label it contains, j. So component j >= 1 ends with label j;
//      - component 0 has seed label 0, which means "unlabelled": the first neighbour that is processed relabels
//        the seed to 1. The component therefore ends with label 1 - the SAME label as component 1 - unless it is
//        a single voxel that is not on a face of the volume (nothing relabels the seed: label 0). A seed on a
//        face counts as its own neighbour in GetListNeighbours (the "outside" neighbour is the voxel itself), so
//        it is relabelled 1 even when alone;
//      - the labels used are then 1..K-1, with no gap, so RelabelComponents changes nothing.
//    The test (test_bamos_juxta.cpp) transcribes the original functions and compares on random volumes.
//
//  * The only way the original differs from "label each 6-connected component" is the limit of 1000 waves: when a
//    component needs more, RecurseCompLabel stops with voxels still pending and the next component starts with
//    those pending voxels in its first wave (the labelling then depends on the exact sweep order). That case is
//    detected here, exactly, and reported to the caller (return value false), which then runs the original code.
//    How: a wave is one sweep in increasing voxel index; a voxel found by a voxel of smaller index is handled
//    in the same wave, one found by a voxel of larger index in the next. So the wave in which a voxel is handled
//    is 1 + the least number of steps to a lower index on a path from the seed, which a level-by-level 0-1
//    breadth-first search computes exactly. The original stops short if some voxel is found in wave
//    MaxSweeps (pending after the last allowed sweep), i.e. if a voxel is handled in wave MaxSweeps+1.
#ifndef BAMOS_JUXTA_H
#define BAMOS_JUXTA_H

#include <algorithm>
#include <cstdint>
#include <vector>

namespace bamos_juxta {

// The limit of RecurseCompLabel (Times==1000).
const int kMaxSweeps = 1000;

// Labels of the voxels of Image that are > Thresh (seeds) or >= Thresh and 6-connected to a seed, as
// TreeEM::ComponentLabeling(Image, 6, Dim, Shift, Thresh) gives them for Shift = {1, Dim0, Dim0*Dim1}. Returns false (Labels unspecified)
// when the original would have hit its limit of MaxSweeps sweeps for some component.
//
// Two steps per region. (1) A plain breadth-first flood fill finds the voxels of the region and, among those
// > Thresh, the seed of the original (smallest key). (2) Only if the region could need MaxSweeps sweeps or more
// (a sweep handles at least one voxel, and the label-0 seed of component 0 is handled twice, so a region of
// fewer than MaxSweeps voxels needs at most MaxSweeps sweeps; neither can one whose voxels are few steps apart) the exact number of sweeps from that seed is
// computed with the level-by-level 0-1 search described in the header. The search must start at the seed of the
// original: the number of sweeps depends on where the region is entered.
inline bool label_components_6(const float * Image, const int * Dim, float Thresh, std::vector<int> & Labels,
                               int MaxSweeps = kMaxSweeps) {
    const int D0 = Dim[0], D1 = Dim[1], D2 = Dim[2];
    const int numel = D0 * D1 * D2;
    const int Plane = D0 * D1;
    const uint16_t Unseen = 0xFFFF;
    if (MaxSweeps < 1 || MaxSweeps > 60000) return false;
    Labels.assign((size_t)numel, 0);                 // region number (1-based) while labelling
    std::vector<uint16_t> Wave;                      // wave in which a voxel is handled; allocated when a big region needs it

    std::vector<size_t> LevelEnd;                    // LevelEnd[k]: end in Members of the voxels k steps away from the first
    struct Region { long long Key; int Seed; int Size; };
    std::vector<Region> Regions;
    std::vector<int> Members, Cur, Next;

    // The flood fill works on one byte per voxel with an empty layer around the volume: the neighbours are at fixed
    // offsets, without a test for the edges, and what it reads at random is small. Bit 1: >= Thresh and not yet in a
    // region; bit 2: > Thresh.
    const int Row = D0 + 2, NumbRows = (D1 + 2) * (D2 + 2);
    const int Offsets[6] = {-1, 1, -Row, Row, -Row * (D1 + 2), Row * (D1 + 2)};
    std::vector<unsigned char> State((size_t)Row * NumbRows, 0);
    for (int z = 0, i = 0; z < D2; z++) for (int y = 0; y < D1; y++) {
        unsigned char * S = &State[(size_t)Row * (y + 1 + (size_t)(D1 + 2) * (z + 1)) + 1];
        for (int x = 0; x < D0; x++, i++) S[x] = (Image[i] >= Thresh ? 1 : 0) | (Image[i] > Thresh ? 2 : 0);
    }

    // the (up to 6) face neighbours of voxel u inside the volume; faces of the volume have no neighbour (the
    // original substitutes u itself, which can never be a new member)
    auto neighbours = [&](int u, int * nb) {
        const int z = u / Plane, r = u - z * Plane, y = r / D0, x = r - y * D0;
        int nn = 0;
        if (x > 0) nb[nn++] = u - 1;
        if (x < D0 - 1) nb[nn++] = u + 1;
        if (y > 0) nb[nn++] = u - D0;
        if (y < D1 - 1) nb[nn++] = u + D0;
        if (z > 0) nb[nn++] = u - Plane;
        if (z < D2 - 1) nb[nn++] = u + Plane;
        return nn;
    };

    for (int i = 0; i < numel; i++) {
        // a voxel > Thresh that is not yet in a region starts a new region (found in memory order here, the
        // original's seed is determined below)
        if (!(Image[i] > Thresh) || Labels[i] != 0) continue;
        const int Id = (int)Regions.size() + 1;
        // Breadth first: Members is also the queue. LevelEnd[k] is the end in Members of the voxels k steps away from i.
        Members.clear(); LevelEnd.clear();
        const int zi = i / Plane, yi = (i - zi * Plane) / D0, xi = i - zi * Plane - yi * D0;
        const int Start = Row * (yi + 1 + (D1 + 2) * (zi + 1)) + xi + 1;
        State[(size_t)Start] &= ~1; Members.push_back(Start); LevelEnd.push_back(1);
        for (size_t Head = 0; Head < Members.size(); Head++) {
            if (Head == LevelEnd.back()) LevelEnd.push_back(Members.size());
            const int u = Members[Head];
            for (int k = 0; k < 6; k++) {
                const int v = u + Offsets[k];
                if (State[(size_t)v] & 1) { State[(size_t)v] &= ~1; Members.push_back(v); }
            }
        }
        // Members become voxels of the image. The seed of the original: the member > Thresh with the smallest
        // (x, y, z) key, x slowest
        Region R; R.Key = -1; R.Seed = -1; R.Size = (int)Members.size();
        size_t SeedPosition = 0;
        for (size_t k = 0; k < Members.size(); k++) {
            const int u = Members[k], RowOfU = u / Row, x = u - RowOfU * Row - 1;
            const int z = RowOfU / (D1 + 2) - 1, y = RowOfU - (z + 1) * (D1 + 2) - 1;
            const int v = x + y * D0 + z * Plane;
            Members[k] = v;
            Labels[(size_t)v] = Id;
            if (!(State[(size_t)u] & 2)) continue;
            const long long Key = ((long long)x * D1 + y) * D2 + z;
            if (R.Seed < 0 || Key < R.Key) { R.Key = Key; R.Seed = v; SeedPosition = k; }
        }
        Regions.push_back(R);

        if (R.Size < MaxSweeps) continue;   // cannot need more than MaxSweeps sweeps
        // Nor if every voxel is close: from the seed to i and on to a voxel there is a path of at most SeedDepth + Depth
        // steps, and the wave of a voxel is at most 1 + the number of steps of a path to it.
        const size_t Depth = LevelEnd.size() - 1;
        const size_t SeedDepth = std::upper_bound(LevelEnd.begin(), LevelEnd.end(), SeedPosition) - LevelEnd.begin();
        if (1 + SeedDepth + Depth <= (size_t)MaxSweeps) continue;
        // exact number of sweeps from the seed (0-1 breadth-first search, level = sweep)
        if (Wave.empty()) Wave.assign((size_t)numel, Unseen);
        Cur.clear(); Next.clear();
        Wave[(size_t)R.Seed] = 1; Cur.push_back(R.Seed);
        int Level = 1;
        bool TooLong = false;
        for (;;) {
            while (!Cur.empty()) {
                const int u = Cur.back(); Cur.pop_back();
                int nb[6]; const int nn = neighbours(u, nb);
                for (int k = 0; k < nn; k++) {
                    const int v = nb[k];
                    if (!(Image[v] >= Thresh)) continue;
                    const int Step = (v < u) ? 1 : 0;        // found by a larger index: handled in the next sweep
                    const int NewLevel = Level + Step;
                    if ((int)Wave[(size_t)v] > NewLevel) {
                        Wave[(size_t)v] = (uint16_t)NewLevel;
                        (Step ? Next : Cur).push_back(v);
                    }
                }
            }
            // next sweep: the voxels whose final wave is Level+1 (a voxel queued for it may have been
            // improved to Level in the meantime: its wave then differs and it is skipped)
            Level++;
            for (size_t k = 0; k < Next.size(); k++) if (Wave[(size_t)Next[k]] == Level) Cur.push_back(Next[k]);
            Next.clear();
            if (Cur.empty()) break;
            if (Level > MaxSweeps) { TooLong = true; break; }   // the original stops here with voxels pending
        }
        for (size_t k = 0; k < Members.size(); k++) Wave[(size_t)Members[k]] = Unseen;   // clean for the next big region
        if (TooLong) return false;
    }

    // final label of region number Id: by the rank of its key
    const int K = (int)Regions.size();
    std::vector<int> Order((size_t)K);
    for (int k = 0; k < K; k++) Order[(size_t)k] = k;
    std::sort(Order.begin(), Order.end(), [&](int a, int b) { return Regions[(size_t)a].Key < Regions[(size_t)b].Key; });
    std::vector<int> FinalLabel((size_t)K + 1, 0);
    for (int rank = 0; rank < K; rank++) {
        const Region & R = Regions[(size_t)Order[(size_t)rank]];
        if (rank > 0) { FinalLabel[(size_t)Order[(size_t)rank] + 1] = rank; continue; }
        // component 0: label 1 if some neighbour relabels the seed (>= 2 voxels, or a seed on a face)
        const int z = R.Seed / Plane, r = R.Seed - z * Plane, y = r / D0, x = r - y * D0;
        const bool OnFace = (x == 0 || x == D0 - 1 || y == 0 || y == D1 - 1 || z == 0 || z == D2 - 1);
        FinalLabel[(size_t)Order[0] + 1] = (R.Size >= 2 || OnFace) ? 1 : 0;
    }
    for (int i = 0; i < numel; i++) if (Labels[(size_t)i] > 0) Labels[(size_t)i] = FinalLabel[(size_t)Labels[(size_t)i]];
    return true;
}

// The order of TreeEM::OrderedVolumeLabel(Labels, MiniSize=1, numel): the labels 1..MaxLabel renumbered by
// decreasing number of voxels, ties keeping the original order (the original is a bubble sort with a strict
// "<" swap, i.e. a stable sort). With MiniSize=1 no label that occurs is discarded.
//   NewLabel[l]  : new number of label l (1-based position in that order)
//   Inverse[k]   : the label l with NewLabel[l]==k
//   Volume[l]    : number of voxels of label l
// Contiguous is false when a label in 1..MaxLabel does not occur (the original then renumbers the absent
// labels too, so the caller must not use this shortcut); it is true for what RelabelComponents leaves.
struct VolumeOrder {
    int MaxLabel;
    bool Contiguous;
    std::vector<int> Volume, NewLabel, Inverse;
};

inline VolumeOrder order_labels_by_volume(const int * Labels, int numel) {
    VolumeOrder O;
    O.MaxLabel = 0;
    for (int i = 0; i < numel; i++) if (Labels[i] > O.MaxLabel) O.MaxLabel = Labels[i];
    const int M = O.MaxLabel;
    O.Volume.assign((size_t)M + 1, 0);
    for (int i = 0; i < numel; i++) if (Labels[i] >= 1) O.Volume[(size_t)Labels[i]]++;
    O.Contiguous = true;
    for (int l = 1; l <= M; l++) if (O.Volume[(size_t)l] == 0) { O.Contiguous = false; break; }
    std::vector<int> Idx((size_t)M);
    for (int l = 0; l < M; l++) Idx[(size_t)l] = l + 1;
    std::stable_sort(Idx.begin(), Idx.end(), [&](int a, int b) { return O.Volume[(size_t)a] > O.Volume[(size_t)b]; });
    O.NewLabel.assign((size_t)M + 1, 0);
    O.Inverse.assign((size_t)M + 1, 0);
    for (int pos = 0; pos < M; pos++) { O.NewLabel[(size_t)Idx[(size_t)pos]] = pos + 1; O.Inverse[(size_t)pos + 1] = Idx[(size_t)pos]; }
    return O;
}

// True if one of the voxels (indices into the full volume) is outside the mask (L2S < 0). Same result as
// TreeEM::IsOutsideMask, without copying the list.
inline bool any_outside_mask(const int * Voxels, int n, const int * L2S) {
    for (int i = 0; i < n; i++) if (L2S[Voxels[i]] < 0) return true;
    return false;
}

}  // namespace bamos_juxta

#endif
