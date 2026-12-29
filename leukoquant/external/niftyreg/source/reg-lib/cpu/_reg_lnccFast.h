/** @file _reg_lnccFast.h
 * [leukoquant] The local correlation (LNCC) and its gradient, optimised for the CPU: for one single precision volume. Every voxel gets
 * the arithmetic of _reg_lncc.cpp, operation by operation, so the results are the same bit for bit. What is left out:
 *   - the smoothed mask ("density"), which that code computes anew for each of the images that it smooths;
 *   - the density and the mean and standard deviation of the reference where the mask stays the same. The mask changes when a voxel of
 *     the reference moves out of the floating image or to a voxel without a value. With atlases that lack the face this happens in
 *     nearly every step of a registration, but to few voxels: only what lies within a kernel of them is calculated again;
 *   - everything that no voxel of the mask needs (MaskedSmoother).
 * Three images are smoothed at a time, and each row of results is used while it is still in the first cache.
 */
#pragma once

#include "_reg_convolutionFast.h"
#include "LqProfile.h"

#include <limits>

namespace NiftyReg::Cpu {

#if USE_SSE && defined(__SSE3__) && defined(__GNUC__)

/// mean and standard deviation from the smoothed values and the smoothed squares
NR_CPU_CLONES static void LnccStatisticsRow(const float *density, const int length, float *mean, float *sdev) {
    for (int x = 0; x < length; ++x) {
        mean[x] = mean[x] / density[x];
        sdev[x] = sdev[x] / density[x] - mean[x] * mean[x];
    }
    // Not std::sqrt: the compiler does not do several at a time, because of the error code that it has to set for negative values
    int x = 0;
    for (; x + 4 <= length; x += 4) _mm_storeu_ps(sdev + x, _mm_sqrt_ps(_mm_loadu_ps(sdev + x)));
    for (; x < length; ++x) sdev[x] = _mm_cvtss_f32(_mm_sqrt_ss(_mm_set_ss(sdev[x])));
    // Small values count as 0. 1e-6f is the largest single precision number below the limit of 1e-6 of the original code.
    for (x = 0; x < length; ++x) sdev[x] = sdev[x] <= 1e-6f ? 0 : sdev[x];
}
/// The values to smooth, 0 outside the mask: 1, the reference and its square
NR_CPU_CLONES static void LnccReferenceLines(const int *mask, const float *reference, const int length, float *one, float *value, float *square) {
    for (int x = 0; x < length; ++x) {
        const bool use = mask[x] > -1;
        one[x] = use ? 1.f : 0.f;
        value[x] = use ? reference[x] : 0;
        square[x] = use ? reference[x] * reference[x] : 0;
    }
}
/// The warped image, its square and its product with the reference
NR_CPU_CLONES static void LnccWarpedLines(const int *mask, const float *reference, const float *warped, const int length, float *value, float *square, float *product) {
    for (int x = 0; x < length; ++x) {
        const bool use = mask[x] > -1;
        value[x] = use ? warped[x] : 0;
        square[x] = use ? warped[x] * warped[x] : 0;
        product[x] = use ? reference[x] * warped[x] : 0;
    }
}
NR_CPU_CLONES static void LnccFactorLines(const int *mask, const float *const (&factors)[3], const int length, float *const (&lines)[3]) {
    for (int i = 0; i < 3; ++i) {
        const float *const from = factors[i];
        float *const to = lines[i];
        for (int x = 0; x < length; ++x) to[x] = mask[x] > -1 ? from[x] : 0;
    }
}
/// The correlation of every voxel; not a number, or infinite, where an image is constant
NR_CPU_CLONES static void LnccCorrelationRow(const float *product, const float *density, const float *mean, const float *sdev,
                                             const float *warpedMean, const float *warpedSdev, const int length, float *lncc) {
    for (int x = 0; x < length; ++x)
        lncc[x] = (product[x] / density[x] - mean[x] * warpedMean[x]) / (sdev[x] * warpedSdev[x]);
}
/// Adds the absolute correlations of a row to `sum`, voxel by voxel in their order. Returns the number of voxels that count.
NR_CPU_CLONES static int AddCorrelations(const int *mask, const float *lncc, const int length, double& sum) {
    double total = sum;
    int active = 0;
    for (int first = 0; first < length; first += 16) {
        const int count = std::min(16, length - first);
        double values[16];
        for (int x = 0; x < count; ++x) {
            const float value = std::fabs(lncc[first + x]);
            const bool use = (mask[first + x] > -1) & (value <= std::numeric_limits<float>::max());
            values[x] = use ? value : 0.f;                              // adding 0 changes nothing
            active += use;
        }
        for (int x = 0; x < count; ++x) total += values[x];
    }
    sum = total;
    return active;
}
/// The three factors of the gradient that are smoothed next. Returns the number of voxels that count.
NR_CPU_CLONES static int LnccFactorsRow(const int *mask, const float *density, const float *mean, const float *sdev, const float *warpedMean,
                                        const float *warpedSdev, const float *product, const int length, float *const (&factors)[3]) {
    constexpr double largest = std::numeric_limits<double>::max();
    int active = 0;
    for (int x = 0; x < length; ++x) {
        const float normalised = product[x] / density[x];
        const double refMean = mean[x], warMean = warpedMean[x], refSdev = sdev[x], warSdev = warpedSdev[x];
        const double correlation = normalised - (refMean * warMean);
        const double both = refSdev * warSdev, cubed = refSdev * warSdev * warSdev * warSdev;
        const double factor1 = 1.0 / both;
        const double factor2 = correlation / cubed;
        const double factor3 = (correlation * warMean) / cubed - refMean / both;
        const bool use = (mask[x] > -1) & (std::fabs(factor1) <= largest) & (std::fabs(factor2) <= largest) & (std::fabs(factor3) <= largest);
        const double sign = correlation < 0 ? -1 : 1;                   // derivative of the absolute value
        factors[0][x] = use ? static_cast<float>(factor1 * sign) : 0;
        factors[1][x] = use ? static_cast<float>(factor2 * sign) : 0;
        factors[2][x] = use ? static_cast<float>(factor3 * sign) : 0;
        active += use;
    }
    return active;
}
/// Adds the gradient of a row to the result
NR_CPU_CLONES static void LnccGradientRow(const int *mask, const float *density, const float *reference, const float *warped, const float *factor1,
                                          const float *factor2, const float *factor3, const double weight, const int length,
                                          const float *imageGradient, float *result) {
    for (int x = 0; x < length; ++x) {
        const double common = (factor1[x] / density[x] * reference[x] - factor2[x] / density[x] * warped[x] + factor3[x] / density[x]) * weight;
        const float changed = result[x] - static_cast<float>(imageGradient[x] * common);
        result[x] = mask[x] > -1 ? changed : result[x];
    }
}
NR_CPU_CLONES static void ZeroIfNotFinite(float *values, const size_t count) {
    for (size_t i = 0; i < count; ++i) values[i] = std::fabs(values[i]) <= std::numeric_limits<float>::max() ? values[i] : 0;
}
/// The voxels of the reference that can be used: in its mask, and with a value. Returns whether all their values are finite.
NR_CPU_CLONES static bool UsableVoxels(const int *referenceMask, const float *reference, const size_t count, int *usable) {
    int infinite = 0;
    for (size_t i = 0; i < count; ++i) {
        usable[i] = reference[i] != reference[i] ? -1 : referenceMask[i];
        infinite |= (usable[i] > -1) & (std::fabs(reference[i]) > std::numeric_limits<float>::max());
    }
    return !infinite;
}
/// Those of a row that the warped image has a value for, too. different: is this another mask than before?
/// Returns whether all their values are finite.
NR_CPU_CLONES static bool CombineMasks(const int *usable, const float *warped, const int count, int *combined, bool& different) {
    int changes = 0, infinite = 0;
    for (int i = 0; i < count; ++i) {
        const int value = warped[i] != warped[i] ? -1 : usable[i];
        changes |= value ^ combined[i];
        infinite |= (value > -1) & (std::fabs(warped[i]) > std::numeric_limits<float>::max());
        combined[i] = value;
    }
    different = changes;
    return !infinite;
}
/// The images of reg_lncc that belong to one direction. The reference is the image that does not move. The code here keeps the statistics
/// of the reference in `mean` and `sdev`; the other three are working space.
struct LnccImages {
    const nifti_image *reference, *warped;
    nifti_image *mean, *sdev, *warpedMean, *warpedSdev, *product;
    const int *referenceMask;
    int *combinedMask;
};

class LnccFast {
public:
    /// Other images, or another kernel
    void Reset() { kernelKnown = referenceKnown = false; }

    /// The correlation, as reg_getLnccValue(). false: a case for the original code, no result
    bool Value(const LnccImages& images, const float sigma, const ConvKernelType kernelType, double& result) {
        if (!Prepare(images, sigma, kernelType)) return false;
        const float *const mean = Data(images.mean), *const sdev = Data(images.sdev);
        float *const lncc = Data(images.product);
        SmoothWarped(images, [&](const size_t i, const int count, float *const (&line)[3]) {
            LnccCorrelationRow(line[2], &density[i], mean + i, sdev + i, line[0], line[1], count, lncc + i);
            return 0;
        });
        double sum = 0;
        size_t active = 0;
        smoother.ForEachRow([&](const size_t i, const int count) { active += AddCorrelations(images.combinedMask + i, lncc + i, count, sum); });
        result = sum / active;
        return true;
    }
    /// Adds the gradient, as reg_getVoxelBasedLnccGradient()
    bool Gradient(const LnccImages& images, const float sigma, const ConvKernelType kernelType, const double timePointWeight,
                  const nifti_image *warpedGradient, nifti_image *gradient) {
        if (warpedGradient->datatype != NIFTI_TYPE_FLOAT32 || gradient->datatype != NIFTI_TYPE_FLOAT32 || !Prepare(images, sigma, kernelType)) return false;
        const int *const mask = images.combinedMask;
        const float *const mean = Data(images.mean), *const sdev = Data(images.sdev);
        float *const factors[3] = { Data(images.warpedMean), Data(images.warpedSdev), Data(images.product) };
        const size_t active = SmoothWarped(images, [&](const size_t i, const int count, float *const (&line)[3]) {
            float *const to[3] = { factors[0] + i, factors[1] + i, factors[2] + i };
            return LnccFactorsRow(mask + i, &density[i], mean + i, sdev + i, line[0], line[1], line[2], count, to);
        });
        const double weight = timePointWeight / active;
        const float *const reference = Data(images.reference), *const warped = Data(images.warped);
        const size_t voxelNumber = density.size();
        smoother.Smooth(ofWarped, [&](const size_t i, const int count, float *const (&line)[3]) {
            const float *const from[3] = { factors[0] + i, factors[1] + i, factors[2] + i };
            LnccFactorLines(mask + i, from, count, line);
        }, [&](const size_t i, const int count, float *const (&line)[3]) {
            for (size_t to = i; to < 3 * voxelNumber; to += voxelNumber)
                LnccGradientRow(mask + i, &density[i], reference + i, warped + i, line[0], line[1], line[2], weight, count,
                                Data(warpedGradient) + to, Data(gradient) + to);
            return 0;
        });
        ZeroIfNotFinite(Data(gradient), gradient->nvox);
        return true;
    }

private:
    MaskedSmoother smoother;            // for the voxels of the reference that can be used
    std::vector<int> usable;            // those voxels, > -1
    std::vector<int> formerMask;        // a row of the mask of the last call
    std::vector<Range> changed;         // the voxels of every row from the first to the last one that differs from it
    std::vector<float> density;         // the smoothed mask, for the voxels of the mask
    std::vector<float> ofReference, ofWarped;   // working space of the smoother; the first is kept for the next change of the mask
    bool kernelKnown = false, referenceKnown = false;

    static float* Data(const nifti_image *image) { return static_cast<float*>(image->data); }
    /// The mask, and what depends on it and on the reference: the density, the mean and the standard deviation
    bool Prepare(const LnccImages& images, const float sigma, const ConvKernelType kernelType) {
        const nifti_image *reference = images.reference;
        if (!IsOptimised() || reference->datatype != NIFTI_TYPE_FLOAT32 || images.warped->datatype != NIFTI_TYPE_FLOAT32 || reference->nt > 1) return false;
        const float *const ref = Data(reference), *const warped = Data(images.warped);
        int *const mask = images.combinedMask;
        const size_t voxelNumber = reference->nvox;
        if (!kernelKnown) {
            referenceKnown = false;
            usable.resize(voxelNumber);
            if (!UsableVoxels(images.referenceMask, ref, voxelNumber, usable.data()) || !smoother.SetKernel(reference, sigma, kernelType) ||
                !smoother.SetMask(usable.data())) return false;
            kernelKnown = true;
        }
        // The original code leaves its own mask there. No voxel outside the rows below can be used.
        if (!referenceKnown) std::fill_n(mask, voxelNumber, -1);
        changed.assign(smoother.Rows(), {});
        bool finite = true, anyChange = false;
        for (size_t row = 0; row < smoother.Rows(); ++row) {
            const Range& voxels = smoother.VoxelsOfRow(row);
            if (voxels.Empty()) continue;
            const size_t first = row * smoother.dim[0] + voxels.first;
            const int count = voxels.end - voxels.first;
            formerMask.assign(mask + first, mask + first + count);
            bool different;
            finite &= CombineMasks(&usable[first], warped + first, count, mask + first, different);
            if (!different) continue;
            int a = 0, b = count - 1;
            while (mask[first + a] == formerMask[a]) ++a;
            while (mask[first + b] == formerMask[b]) --b;
            changed[row].Add(voxels.first + a, voxels.first + b + 1);
            anyChange = true;
        }
        if (!finite) { referenceKnown = false; return false; }
        if (referenceKnown && !anyChange) return true;

        LQ_PROFILE("reference");
        density.resize(voxelNumber);
        float *const mean = Data(images.mean), *const sdev = Data(images.sdev);
        const auto fill = [&](const size_t i, const int count, float *const (&line)[3]) {
            LnccReferenceLines(mask + i, ref + i, count, line[0], line[1], line[2]);
        };
        const auto keep = [&](const size_t i, const int count, float *const (&line)[3]) {
            LnccStatisticsRow(line[0], count, line[1], line[2]);
            std::copy_n(line[0], count, &density[i]);
            std::copy_n(line[1], count, mean + i);
            std::copy_n(line[2], count, sdev + i);
            return 0;
        };
        if (referenceKnown) smoother.SmoothAround(ofReference, changed, fill, keep);
        else smoother.Smooth(ofReference, fill, keep);
        referenceKnown = true;
        return true;
    }
    /// Gives use(first voxel, voxels, lines) the mean and the standard deviation of the warped image around every voxel of a row and its
    /// smoothed product with the reference, which is not yet divided by the density
    template<class Use>
    size_t SmoothWarped(const LnccImages& images, const Use& use) {
        const int *const mask = images.combinedMask;
        const float *const reference = Data(images.reference), *const warped = Data(images.warped);
        return smoother.Smooth(ofWarped, [&](const size_t i, const int count, float *const (&line)[3]) {
            LnccWarpedLines(mask + i, reference + i, warped + i, count, line[0], line[1], line[2]);
        }, [&](const size_t i, const int count, float *const (&line)[3]) {
            LnccStatisticsRow(&density[i], count, line[0], line[1]);
            return use(i, count, line);
        });
    }
};

#else

struct LnccImages {
    const nifti_image *reference, *warped;
    nifti_image *mean, *sdev, *warpedMean, *warpedSdev, *product;
    const int *referenceMask;
    int *combinedMask;
};
/// The sums of the code without SSE have another order: nothing here for it
class LnccFast {
public:
    void Reset() {}
    bool Value(const LnccImages&, float, ConvKernelType, double&) { return false; }
    bool Gradient(const LnccImages&, float, ConvKernelType, double, const nifti_image*, nifti_image*) { return false; }
};

#endif

}   // namespace NiftyReg::Cpu
