// [leukoquant] Lesion-local inputs for GetVectorOutliers (Seg_Analysis).
//
// GetVectorOutliers describes every lesion component (often ~1000 of them, most a few voxels large) by about
// sixty statistics. The original code computes each one with a scan of the whole volume (~10^7 voxels) under a
// boolean mask of the component, so a component of 5 voxels costs as much as one of 50 000: over a second each.
//
// Here the voxels of the component are listed once and the maps are gathered at those voxels into short arrays.
// The statistics are still computed by the original template functions (GetMeanData, GetQuantilesMulti, ...),
// called on the short arrays with a mask that is true everywhere. Those functions only ever act on voxels inside
// the mask, in increasing voxel order, and the gathered arrays keep that order; so they perform the same
// floating-point operations in the same order and return the same bits. Only the geometry (centre of gravity,
// edges, bounding box and its dilation) is computed by new code, below.
// test_bamos_lesion_local.cpp compares everything with the original full-volume functions, bit for bit.
#ifndef BAMOS_LESION_LOCAL_H
#define BAMOS_LESION_LOCAL_H

#include "_Seg_Analysis.h"

#include <algorithm>
#include <memory>
#include <vector>

namespace bamos_lesion {

// Values of one map (or of several stacked maps) at a list of voxels. get() is NULL when the map is NULL: the
// statistics functions have a defined answer for a missing map, and it must stay reachable.
template <typename T> class Gathered {
public:
    // Component m of the result is at get()[m*Voxels.size() + j], as map m of the input is at Map[m*numel + i].
    Gathered(const T * Map, const std::vector<int> & Voxels, int numbmaps = 1, int numel = 0) {
        if (Map == NULL) return;
        const size_t n = Voxels.size();
        Data_.reset(new T[n * (size_t)numbmaps + 1]);   // + 1: never a zero-length array
        for (int m = 0; m < numbmaps; m++) {
            const T * Source = Map + (size_t)m * (size_t)numel;
            for (size_t j = 0; j < n; j++) Data_[(size_t)m * n + j] = Source[Voxels[j]];
        }
    }
    T * get() const { return Data_.get(); }
private:
    std::unique_ptr<T[]> Data_;   // not std::vector: vector<bool> has no bool * view
};

// The mask of a gathered array: every element belongs to the lesion.
class AllTrue {
public:
    explicit AllTrue(size_t n) : Data_(new bool[n + 1]) { std::fill(Data_.get(), Data_.get() + n + 1, true); }
    bool * get() const { return Data_.get(); }
private:
    std::unique_ptr<bool[]> Data_;
};

// Voxels (of Voxels) where Flag is set, order kept.
inline std::vector<int> SelectVoxels(const std::vector<int> & Voxels, const bool * Flag) {
    std::vector<int> Selected;
    for (size_t j = 0; j < Voxels.size(); j++) if (Flag[Voxels[j]]) Selected.push_back(Voxels[j]);
    return Selected;
}

// The same voxels as positions in the masked arrays (L2S is -1 outside the brain mask and increasing inside it, so
// the order is that of a scan of the masked array).
inline std::vector<int> MaskedPositions(const std::vector<int> & Voxels, const int * L2S) {
    std::vector<int> Positions;
    for (size_t j = 0; j < Voxels.size(); j++) if (L2S[Voxels[j]] >= 0) Positions.push_back(L2S[Voxels[j]]);
    return Positions;
}

// GetCenterGravity of the component. The original sums the coordinates in float with x as the outermost loop.
// Beyond 2^24 float sums of integers round, so the summation order matters for very large lesions: use the same.
inline int CenterGravity(std::vector<int> Voxels, const int * Dim) {
    const int Shift1 = Dim[0], Shift2 = Dim[0] * Dim[1];
    std::sort(Voxels.begin(), Voxels.end(), [&](int a, int b) {
        const int xa = a % Shift1, xb = b % Shift1;
        if (xa != xb) return xa < xb;
        // For equal x, increasing (y, z) with y first.
        const int ya = (a / Shift1) % Dim[1], yb = (b / Shift1) % Dim[1];
        return ya != yb ? ya < yb : a < b;
    });
    float Xind = 0, Yind = 0, Zind = 0;
    const int NZCount = (int)Voxels.size();
    for (int j = 0; j < NZCount; j++) {
        Xind += Voxels[j] % Shift1;
        Yind += (Voxels[j] / Shift1) % Dim[1];
        Zind += Voxels[j] / Shift2;
    }
    if (NZCount != 0) { Xind /= NZCount; Yind /= NZCount; Zind /= NZCount; }
    return (int)(round(Xind) + round(Yind) * Shift1 + round(Zind) * Shift2);
}

// EdginessBorderLesion at the given voxels of lesion Label: result[m*Voxels.size() + j] is what the original
// stores at [m*numel + Voxels[j]] (m = 0: sum over the modalities, m > 0: modality m-1). Each voxel must touch the
// outside of the lesion by a face, which is where the original defines all the values. The update sequence,
// including the repeated division by Numb, is that of the original.
inline std::vector<float> Edginess(const std::vector<int> & Voxels, const int * Labels, int Label, const float * Data,
                                   int * Dim, int * Shift, float * PixDim, int numel, int numbmodal) {
    const size_t n = Voxels.size();
    std::vector<float> Result(n * (size_t)(numbmodal + 1) + 1, 0.f);
    std::vector<float> Modal((size_t)numbmodal);
    int ListNeighbour[6];
    for (size_t j = 0; j < n; j++) {
        const int i = Voxels[j];
        float Total = 0, Value = 0;
        int Numb = 0;
        std::fill(Modal.begin(), Modal.end(), 0.f);
        GetListNeighbours_bis(ListNeighbour, i, Dim, Shift, 6);
        for (int k = 0; k < 6; k++) {
            if (Labels[ListNeighbour[k]] != Label) {
                Numb++;
                float Dist = GetDistanceBetweenPoints(i, ListNeighbour[k], Dim, PixDim);
                for (int m = 0; m < numbmodal; m++) {
                    Modal[m] = fabs(Data[(size_t)m * numel + i] - Data[(size_t)m * numel + ListNeighbour[k]]) / Dist;
                    Value += Modal[m];
                }
            }
            Total = Value / Numb;
            for (int m = 0; m < numbmodal; m++) Modal[m] /= Numb;
        }
        Result[j] = Total;
        for (int m = 0; m < numbmodal; m++) Result[(size_t)(m + 1) * n + j] = Modal[m];
    }
    return Result;
}

// FindBoundingBox: extent of the voxels that touch the outside of the lesion by a face, {xmin,xmax,ymin,...}. A
// neighbour outside the volume counts as inside the lesion, so the faces of the volume make no border; without any
// border voxel the box is the empty {Dim,0,...}. new[]: the result is owned by the Outlier, as in the original.
inline int * BoundingBox(const std::vector<int> & Voxels, const int * Labels, int Label, int * Dim, int * Shift) {
    int * Box = new int[6];
    for (int d = 0; d < 3; d++) { Box[2 * d] = Dim[d]; Box[2 * d + 1] = 0; }
    int ListNeighbour[6], Coord[3];
    for (size_t j = 0; j < Voxels.size(); j++) {
        GetListNeighbours_bis(ListNeighbour, Voxels[j], Dim, Shift, 6);
        bool border = false;
        for (int k = 0; k < 6; k++) if (Labels[ListNeighbour[k]] != Label) border = true;
        if (!border) continue;
        CorrespondingCoordinates_bis(Coord, Voxels[j], Dim, Shift);
        for (int d = 0; d < 3; d++) {
            Box[2 * d] = std::min(Box[2 * d], Coord[d]);
            Box[2 * d + 1] = std::max(Box[2 * d + 1], Coord[d]);
        }
    }
    return Box;
}

// Voxels of the box (CreateBoolBoundingBox), or of the box dilated by one voxel, in increasing order. The dilation
// is that of ErosionTemplate(box, 3, dim, 0): each axis is dilated from the original box, so the box grows by its
// six faces but not by its edges and corners.
inline std::vector<int> BoxVoxels(const int * Box, const int * Dim, bool Dilated) {
    std::vector<int> Voxels;
    for (int d = 0; d < 3; d++) if (Box[2 * d] > Box[2 * d + 1]) return Voxels;   // empty box
    const int Margin = Dilated ? 1 : 0;
    int Low[3], High[3];
    for (int d = 0; d < 3; d++) {
        Low[d] = std::max(0, Box[2 * d] - Margin);
        High[d] = std::min(Dim[d] - 1, Box[2 * d + 1] + Margin);
    }
    for (int z = Low[2]; z <= High[2]; z++) {
        const int OutZ = z < Box[4] || z > Box[5];
        for (int y = Low[1]; y <= High[1]; y++) {
            const int OutYZ = OutZ + (y < Box[2] || y > Box[3]);
            if (OutYZ > 1) continue;
            for (int x = Low[0]; x <= High[0]; x++) {
                if (OutYZ + (x < Box[0] || x > Box[1]) > 1) continue;
                Voxels.push_back(x + Dim[0] * (y + Dim[1] * z));
            }
        }
    }
    return Voxels;
}

// ListCoordinatesBoolSeg: x, y, z of each voxel.
inline std::vector<int> Coordinates(const std::vector<int> & Voxels, int * Dim, int * Shift) {
    std::vector<int> Result(3 * Voxels.size() + 1);
    for (size_t j = 0; j < Voxels.size(); j++) CorrespondingCoordinates_bis(&Result[3 * j], Voxels[j], Dim, Shift);
    return Result;
}

}  // namespace bamos_lesion

#endif
