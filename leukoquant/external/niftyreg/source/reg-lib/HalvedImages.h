/**
 * @file HalvedImages.h
 * [leukoquant] Smoothed and halved copies of one image, shared between registrations.
 *
 * reg_aladin and reg_f3d both start by halving their images a few times. A program that registers many images to the same
 * reference, first with one and then with the other (GIF), repeats that for the same images: it is most of the CPU time.
 * Such a program can make the copies once and hand them to every registration (SetReferenceHalved() and the like).
 *
 * A registration gets exactly the values that reg_createImagePyramid() and reg_createMaskPyramid() would have given it. The
 * original image is not kept: levels at full resolution cannot be served.
 */
#pragma once

#include "_reg_tools.h"
#include <algorithm>
#include <memory>
#include <vector>

class HalvedImages {
    std::vector<NiftiImage> images;     // images[n - 1]: halved n times
    std::vector<std::unique_ptr<int[]>> masks;
    std::vector<size_t> maskSizes;

    // How often level `level` of a registration is halved, checked against what is available.
    static size_t Halvings(unsigned level, unsigned levelNumber, size_t available) {
        const size_t halvings = levelNumber - 1 - level;
        if (halvings < 1 || halvings > available)
            NR_FATAL_ERROR("The registration needs an image halved " + std::to_string(halvings) + " times, which is not available");
        return halvings;
    }

public:
    /// Copies of an image in single precision, halved 1 to `count` times.
    static std::shared_ptr<const HalvedImages> OfImage(const NiftiImage& image, unsigned count) {
        if (image->datatype != NIFTI_TYPE_FLOAT32 || image->scl_slope != 1 || image->scl_inter != 0)
            NR_FATAL_ERROR("Only for images in single precision without scaling");
        auto result = std::make_shared<HalvedImages>();
        for (unsigned n = 0; n < count; ++n) {
            const NiftiImage& previous = n ? result->images.back() : image;
            // The rule of reg_createImagePyramid(): an axis is halved unless fewer than 32 voxels would remain.
            const bool axes[8] = { false, previous->nx / 2 >= 32, previous->ny / 2 >= 32, previous->nz / 2 >= 32 };
            NiftiImage next = reg_halvedImage(previous, axes);
            result->images.push_back(std::move(next));
        }
        return result;
    }

    /// The same for a mask, as the int arrays the registrations use (-1: outside).
    template<class T>
    static std::shared_ptr<const HalvedImages> OfMask(const NiftiImage& mask, unsigned count) {
        auto result = std::make_shared<HalvedImages>();
        std::vector<std::unique_ptr<int[]>> pyramid(count);
        reg_createMaskPyramid<T>(mask, pyramid, count + 1, count);
        size_t dims[3] = { static_cast<size_t>(mask->nx), static_cast<size_t>(mask->ny), static_cast<size_t>(mask->nz) };
        for (unsigned n = 1; n <= count; ++n) {
            // The rule of reg_createMaskPyramid(): an axis is halved, rounding up, unless fewer than 32 voxels would remain.
            for (size_t& d : dims) if (d / 2 >= 32) d = (d + 1) / 2;
            result->maskSizes.push_back(dims[0] * dims[1] * dims[2]);
            result->masks.push_back(std::move(pyramid[count - n]));
        }
        return result;
    }

    /// What reg_createImagePyramid(image, pyramid, levelNumber, levelToPerform) gives.
    void CopyImages(std::vector<NiftiImage>& pyramid, unsigned levelNumber, unsigned levelToPerform) const {
        for (unsigned l = 0; l < levelToPerform; ++l)
            pyramid[l] = images[Halvings(l, levelNumber, images.size()) - 1];
    }

    /// What reg_createMaskPyramid(mask, pyramid, levelNumber, levelToPerform) gives.
    void CopyMasks(std::vector<std::unique_ptr<int[]>>& pyramid, unsigned levelNumber, unsigned levelToPerform) const {
        for (unsigned l = 0; l < levelToPerform; ++l) {
            const size_t n = Halvings(l, levelNumber, masks.size()) - 1;
            pyramid[l].reset(new int[maskSizes[n]]);
            std::copy(masks[n].get(), masks[n].get() + maskSizes[n], pyramid[l].get());
        }
    }
};
