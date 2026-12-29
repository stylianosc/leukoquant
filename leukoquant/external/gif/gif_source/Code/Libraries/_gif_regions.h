// [leukoquant] Which voxels the label propagation on the CPU has to compute, which tissues the segmentation covers, and which
// labels the TIV and Brain masks hold.
//
// An atlas gives a label only to the voxels of the target mask, so its deformation, similarity and labels are only needed there
// (and, for the deformation, at the neighbours that the spline interpolation of the deformation reads). Masks follow
// NiftyReg: 0 for a voxel to compute, -1 for one to leave out.
#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace gif_fusion {

// Takes the voxels of the scan without a value (NaN, or infinite) out of the target mask, like the voxels where a warped atlas has
// none. `images`: a voxel needs a value in all of them. Infinite values become NaN, which NiftyReg leaves out of its sums.
// Returns how many voxels have no value.
inline size_t LeaveOutMissing(float *scan, size_t voxels, size_t images, int *mask) {
    size_t missing = 0;
    for (size_t i = 0; i < voxels; ++i) {
        bool valid = true;
        for (size_t image = 0; image < images; ++image) {
            float& value = scan[i + image * voxels];
            if (std::isfinite(value)) continue;
            value = std::numeric_limits<float>::quiet_NaN();
            valid = false;
        }
        if (valid) continue;
        mask[i] = 0;
        ++missing;
    }
    return missing;
}

// The voxels with a value other than 0
inline std::vector<int> VoxelsInside(const int *target, size_t voxels) {
    std::vector<int> region(voxels);
    for (size_t i = 0; i < voxels; ++i) region[i] = target[i] ? 0 : -1;
    return region;
}

// Adds every voxel at most `radius` voxels away along each of the three axes (a box)
inline std::vector<int> Grow(const std::vector<int>& region, int nx, int ny, int nz, int radius) {
    std::vector<int> grown(region), from;
    const int size[3] = { nx, ny, nz };
    const size_t stride[3] = { 1, size_t(nx), size_t(nx) * ny };
    for (int axis = 0; axis < 3; ++axis) {
        from = grown;
        const size_t others[2] = { stride[(axis + 1) % 3], stride[(axis + 2) % 3] };
        for (int b = 0; b < size[(axis + 2) % 3]; ++b)
            for (int a = 0; a < size[(axis + 1) % 3]; ++a) {
                const size_t line = a * others[0] + b * others[1];
                int last = -radius - 1;             // the last voxel of the region seen on this line, in either direction
                for (int i = 0; i < size[axis]; ++i) {
                    if (from[line + i * stride[axis]] > -1) last = i;
                    if (i - last <= radius) grown[line + i * stride[axis]] = 0;
                }
                last = size[axis] + radius;
                for (int i = size[axis] - 1; i >= 0; --i) {
                    if (from[line + i * stride[axis]] > -1) last = i;
                    if (last - i <= radius) grown[line + i * stride[axis]] = 0;
                }
            }
    }
    return grown;
}

// Does a tissue class of the atlas (number in labels.xml) belong to the mask of the tissue segmentation?
//
// The segmentation fits one intensity distribution to every class, and the label of a voxel is chosen among those of its
// segmented tissue. So the mask has to hold every class except 0, the background. Outside the mask the segmentation is empty
// and the label comes from the vote of the atlases alone, whatever the intensity of the voxel.
//
// allTissues = false: the rule of the original source, classes above 4, which belongs to an atlas whose classes are numbered in
// another way. Only to reproduce earlier results.
inline bool InSegmentationMask(int tissue, bool allTissues) {
    return tissue > (allTissues ? 0 : 4);
}

// The masks that a label of the atlas belongs to
struct LabelMasks {
    bool tiv = false;       // inside the skull: brain and cerebrospinal fluid
    bool brain = false;     // the same without the fluid around the brain
};

inline bool StartsWithAnyCase(const std::string& text, const std::string& start) {
    return text.size() >= start.size() && std::equal(start.begin(), start.end(), text.begin(), [](unsigned char a, unsigned char b) {
        return std::tolower(a) == std::tolower(b);
    });
}

// Which labels the images _TIV and _Brain hold, from the names in the labels.xml of the atlas; one entry for each of 256 labels.
//
// The names decide, not fixed label numbers, because an atlas may have labels for the tissue outside the skull. Ours has three, 1 to
// 3, "NonBrain Low, Mid, High", of the tissues 6 to 8, "Non-brain low, med, hight".
//  - TIV: every label with a tissue other than the background (0) and those named "Non-brain...".
//  - Brain: the same without the label "Non-ventricular CSF", the fluid around the brain. The ventricles belong to it.
// For our atlas: TIV from label 4 and Brain from label 5.
//
// tissuesOfLabel[label]: the tissue classes of a label, empty for a label that the atlas does not have.
// Throws std::runtime_error when the names do not settle the masks, so that no wrong mask is written.
inline std::vector<LabelMasks> MasksOfLabels(const std::vector<std::vector<int>>& tissuesOfLabel,
                                             const std::map<int, std::string>& tissueNames,
                                             const std::map<int, std::string>& labelNames) {
    std::vector<LabelMasks> masks(256);
    bool fluidFound = false, brainFound = false;
    for (size_t label = 1; label < std::min(masks.size(), tissuesOfLabel.size()); ++label) {    // 0 is the background
        for (int tissue : tissuesOfLabel[label]) {
            if (tissue == 0) continue;
            const auto name = tissueNames.find(tissue);
            if (name == tissueNames.end() || name->second.empty())
                throw std::runtime_error("tissue " + std::to_string(tissue) + " of label " + std::to_string(label) + " has no name");
            if (!StartsWithAnyCase(name->second, "Non-brain")) masks[label].tiv = true;
        }
        const auto name = labelNames.find(int(label));
        const bool fluid = masks[label].tiv && name != labelNames.end() && StartsWithAnyCase(name->second, "Non-ventricular CSF");
        masks[label].brain = masks[label].tiv && !fluid;
        fluidFound |= fluid;
        brainFound |= masks[label].brain;
    }
    if (!fluidFound) throw std::runtime_error("no label is named \"Non-ventricular CSF\"");
    if (!brainFound) throw std::runtime_error("no label belongs to the brain");
    return masks;
}

// The rule of upstream: TIV from label 1, Brain from label 2, whatever they are. With our atlas both masks then hold tissue from
// outside the skull. Only to reproduce earlier results.
inline std::vector<LabelMasks> MasksOfLabelsUpstream() {
    std::vector<LabelMasks> masks(256);
    for (size_t label = 1; label < masks.size(); ++label) {
        masks[label].tiv = true;
        masks[label].brain = label >= 2;
    }
    return masks;
}

}  // namespace gif_fusion
