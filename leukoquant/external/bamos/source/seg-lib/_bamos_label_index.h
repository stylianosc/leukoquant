// [leukoquant] Per-component voxel lists for the connected-component corrections of TreeEM
// (CorrectInitialEMResultForWrongWMHoles, CorrectWMOforCSFInclusion).
//
// Those corrections visit every component of a label image in turn. The original code finds the voxels of
// component l with a scan of the whole volume (GetIndicesValue) and its neighbours with five more full-volume
// passes plus three full-volume allocations (ProportionNeighboursLesion): hundreds of components x tens of
// millions of voxels, about 400 s of a Seg_BiASM run. Here the voxels of every component are listed once in a
// single pass (a counting sort), and the work for component l is proportional to its own size.
//
// The results are exactly those of the original functions; test_bamos_label_index.cpp checks it on random
// label images, including components touching the borders of the volume.
#ifndef BAMOS_LABEL_INDEX_H
#define BAMOS_LABEL_INDEX_H

#include <vector>

namespace bamos_labels {

// The voxels of each label 1..MaxLabel of an integer label image, in increasing voxel order (the order in
// which GetIndicesValue returns them). Negative labels and label 0 are not indexed.
class LabelVoxelIndex {
public:
    LabelVoxelIndex(const int * Labels, int numel) : MaxLabel_(0) {
        for (int i = 0; i < numel; i++) if (Labels[i] > MaxLabel_) MaxLabel_ = Labels[i];
        Start_.assign((size_t)MaxLabel_ + 2, 0);
        for (int i = 0; i < numel; i++) if (Labels[i] > 0) Start_[(size_t)Labels[i] + 1]++;
        for (int l = 1; l <= MaxLabel_ + 1; l++) Start_[(size_t)l] += Start_[(size_t)l - 1];
        Voxels_.resize((size_t)Start_[(size_t)MaxLabel_ + 1]);
        std::vector<int> Next(Start_.begin(), Start_.end() - 1);
        for (int i = 0; i < numel; i++) if (Labels[i] > 0) Voxels_[(size_t)Next[(size_t)Labels[i]]++] = i;
    }
    int max_label() const { return MaxLabel_; }
    // Number of voxels of the label (0 if the label does not occur).
    int count(int Label) const { return (Label < 1 || Label > MaxLabel_) ? 0 : Start_[(size_t)Label + 1] - Start_[(size_t)Label]; }
    const int * begin(int Label) const { return count(Label) == 0 ? NULL : &Voxels_[(size_t)Start_[(size_t)Label]]; }
    // Same content as TreeEM::GetIndicesValue(Labels, Label, numel).
    std::vector<int> indices(int Label) const {
        const int n = count(Label);
        return n == 0 ? std::vector<int>() : std::vector<int>(begin(Label), begin(Label) + n);
    }
private:
    int MaxLabel_;
    std::vector<int> Start_;   // Start_[l]..Start_[l+1]: the slice of Voxels_ of label l
    std::vector<int> Voxels_;
};

// Voxels outside component Label that touch it by a face (6-neighbourhood) - what GetIndicesBorderLesion
// returns for the complement of the component, in the same convention: a neighbour that would be outside the
// volume is the voxel itself (GetListNeighbours_bis), so the volume faces never create a border. Order is not
// that of the original (it is not needed: the callers only count classes), each voxel is listed once.
// Works from the voxels of the component, so its cost does not depend on the volume size except for the
// scratch array Stamp (numel ints, zero on entry, reset on exit), which the caller keeps between calls.
inline std::vector<int> border_voxels_outside(const LabelVoxelIndex & Index, const int * Labels, int Label,
                                              const int * Dim, std::vector<int> & Stamp) {
    std::vector<int> Border;
    const int n = Index.count(Label);
    if (n == 0) return Border;
    const int * Voxels = Index.begin(Label);
    const int Shift[3] = {1, Dim[0], Dim[0] * Dim[1]};
    for (int v = 0; v < n; v++) {
        const int i = Voxels[v];
        const int c[3] = {i % Dim[0], (i / Dim[0]) % Dim[1], i / (Dim[0] * Dim[1])};
        for (int d = 0; d < 3; d++) {
            for (int s = -1; s <= 1; s += 2) {
                const int cc = c[d] + s;
                if (cc < 0 || cc > Dim[d] - 1) continue;      // outside the volume: the voxel itself, in the lesion
                const int j = i + s * Shift[d];
                if (Labels[j] != Label && Stamp[(size_t)j] == 0) {
                    Stamp[(size_t)j] = 1;
                    Border.push_back(j);
                }
            }
        }
    }
    for (size_t b = 0; b < Border.size(); b++) Stamp[(size_t)Border[b]] = 0;
    return Border;
}

}  // namespace bamos_labels

#endif
