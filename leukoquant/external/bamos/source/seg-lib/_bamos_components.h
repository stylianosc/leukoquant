// [leukoquant] Connected-component steps of Seg_Analysis without a full-volume scan per component.
//
// ComponentLabeling, RefineNeighbourhood, RelabelComponents and GetVolumeLabels each scanned the whole volume at
// least once per component (RecurseCompLabel once per sweep of each component). The functions below visit only the
// voxels concerned, or make one pass for all the components, and leave exactly the same labels.
// test_bamos_components.cpp compares them with verbatim copies of the original functions.
#ifndef BAMOS_COMPONENTS_H
#define BAMOS_COMPONENTS_H

#include "_Seg_Analysis.h"
#include "_bamos_label_index.h"

#include <functional>
#include <queue>
#include <vector>

namespace bamos_components {

// RecurseCompLabel: grows component Label from the pending voxels (PositionTmp == 1).
//
// The original repeats sweeps over the volume in increasing voxel order. A sweep handles every pending voxel it
// meets; a neighbour that becomes pending is therefore handled in the same sweep if its index is larger than the
// current one and in the next sweep otherwise. The order matters: after MaxSweeps sweeps the original gives up and
// leaves the remaining voxels pending, to be picked up while the NEXT component is grown. A priority queue of voxel
// indices reproduces the order of a sweep without the scan.
//
// Pending: on entry all voxels with PositionTmp == 1 (the new seed and what the previous component left behind); on
// exit those still pending.
inline void GrowComponent(const float * Data, int * PositionTmp, int Label, int * ComponentsLabel, int Neigh, int * Dim,
                          int * Shift, float thresh, std::vector<int> & Pending, int MaxSweeps = 1000) {
    for (int Sweep = 0; !Pending.empty(); Sweep++) {
        if (Sweep == MaxSweeps) {
            cout << "Have to go out" << endl;
            return;
        }
        std::priority_queue<int, std::vector<int>, std::greater<int> > ThisSweep(std::greater<int>(), Pending);
        std::vector<int> Later;
        while (!ThisSweep.empty()) {
            const int i = ThisSweep.top();
            ThisSweep.pop();
            if (PositionTmp[i] != 1) continue;   // queued twice and already handled
            int * Neighbours = GetListNeighbours(i, Dim, Shift, Neigh);
            for (int n = 0; n < Neigh; n++) {
                const int j = Neighbours[n];
                if (Data[j] >= thresh && ComponentsLabel[j] == 0) {
                    PositionTmp[j] = 1;
                    ComponentsLabel[j] = Label;
                    if (j > i) ThisSweep.push(j); else Later.push_back(j);
                }
            }
            delete [] Neighbours;
            PositionTmp[i] = 2;
        }
        // On a face of the volume a voxel is its own neighbour, so i itself can be in Later although it is handled.
        Pending.clear();
        for (size_t k = 0; k < Later.size(); k++) if (PositionTmp[Later[k]] == 1) Pending.push_back(Later[k]);
    }
}

// The voxels above thresh in the order in which ComponentLabeling looks for seeds: x slowest, z fastest. That scan jumps
// a slice at every step; here the volume is read in memory order and the voxels found are sorted by y, then by x (both
// sorts keep the order of equal elements, so z increases within a line).
inline std::vector<int> SeedCandidates(const float * Data, const int * Dim, float thresh) {
    std::vector<int> Found;
    const int numel = Dim[0] * Dim[1] * Dim[2];
    for (int i = 0; i < numel; i++) if (Data[i] > thresh) Found.push_back(i);
    std::vector<int> Sorted(Found.size());
    for (int Axis = 1; Axis >= 0; Axis--) {
        auto Coordinate = [&](int i) { return Axis == 1 ? i / Dim[0] % Dim[1] : i % Dim[0]; };
        std::vector<size_t> Next((size_t)Dim[Axis] + 1, 0);   // where the next voxel of this coordinate goes
        for (size_t k = 0; k < Found.size(); k++) Next[Coordinate(Found[k]) + 1]++;
        for (int c = 0; c < Dim[Axis]; c++) Next[c + 1] += Next[c];
        for (size_t k = 0; k < Found.size(); k++) Sorted[Next[Coordinate(Found[k])]++] = Found[k];
        Found.swap(Sorted);
    }
    return Found;
}

// GetVolumeLabels: number of voxels of each label 1..maxLabel (NULL without any label). new[], as the original.
inline int * VolumeLabels(const int * Labels, int numel) {
    int maxLabel = 0;
    for (int i = 0; i < numel; i++) if (Labels[i] > maxLabel) maxLabel = Labels[i];
    if (maxLabel == 0) return NULL;
    int * Volumes = new int[maxLabel];
    std::fill(Volumes, Volumes + maxLabel, 0);
    for (int i = 0; i < numel; i++) if (Labels[i] > 0) Volumes[Labels[i] - 1]++;
    return Volumes;
}

// RelabelComponents: removes the gaps in the labels. The original decrements all the labels above a missing one and
// starts again until none is missing; the labels that occur keep their order, so they end up as 1..K in that order.
inline void CloseLabelGaps(int * Labels, int numel) {
    int maxLabel = 0;
    for (int i = 0; i < numel; i++) if (Labels[i] > maxLabel) maxLabel = Labels[i];
    std::vector<int> NewLabel((size_t)maxLabel + 1, 0);
    for (int i = 0; i < numel; i++) if (Labels[i] > 0) NewLabel[Labels[i]] = 1;
    int Next = 0;
    for (int l = 1; l <= maxLabel; l++) if (NewLabel[l]) NewLabel[l] = ++Next;
    if (Next == maxLabel) return;   // no gap
    for (int i = 0; i < numel; i++) if (Labels[i] > 0) Labels[i] = NewLabel[Labels[i]];
}

// RefineNeighbourhood with IsCoherentEnough: a component is kept only if two of its voxels share a face.
inline void RemoveIncoherent(int * Labels, int * Dim, int * Shift) {
    const bamos_labels::LabelVoxelIndex Index(Labels, Dim[0] * Dim[1] * Dim[2]);
    int Neighbours[6];
    for (int l = 1; l <= Index.max_label(); l++) {
        const std::vector<int> Voxels = Index.indices(l);
        bool Coherent = false;
        for (size_t j = 0; j < Voxels.size() && !Coherent; j++) {
            GetListNeighbours_bis(Neighbours, Voxels[j], Dim, Shift, 6);
            // a neighbour outside the volume is given as the voxel itself, which does not count
            for (int n = 0; n < 6; n++) if (Neighbours[n] != Voxels[j] && Labels[Neighbours[n]] == l) Coherent = true;
        }
        if (!Coherent) for (size_t j = 0; j < Voxels.size(); j++) Labels[Voxels[j]] = 0;
    }
}

}  // namespace bamos_components

#endif
