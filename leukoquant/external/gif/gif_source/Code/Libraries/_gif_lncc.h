// [leukoquant] Local correlation (LNCC) distance between the target and a warped atlas, optimised for the CPU.
//
// The original (GIF::createDistanceLNCC with GaussianSmoothing5D_nifti of NiftySeg) smooths five images, each with its own
// "density" (the smoothed mask that corrects for voxels outside the region of interest). Here the arithmetic of every voxel is
// the same, operation by operation, but
//   - eight neighbouring voxels are summed side by side (SIMD), and rows are read in the order of the memory;
//   - the density, equal for the five images, is computed once;
//   - the two images that depend on the target only are kept for the next atlas, if its region of interest is the same;
//   - rows without any voxel of the region of interest are left out: they stay 0 before the smoothing of the next axis, and
//     are not used after the last.
#pragma once

#include "CpuOptimised.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace gif_fusion {

// Normalised Gaussian kernel of GaussianSmoothing5D_nifti for one axis; std in voxels if positive, in mm if negative.
// Returns the half width; the kernel has 2*half+1 weights.
constexpr int kMaxKernel = 400;
inline int GaussianKernel(float std_in, float spacing, float (&kernel)[kMaxKernel]) {
    const float gauss_std = std_in > 0 ? std_in : fabs(std_in / spacing);
    const int size = (int)(gauss_std * 6.0f) % 2 != 0 ? (int)(gauss_std * 6.0f) : (int)(gauss_std * 6.0f) + 1;
    const int half = (int)(size / 2.0f);
    if (size > kMaxKernel) return -1;
    float sum = 0;
    for (int i = 0; i < size; ++i) {
        kernel[i] = expf((float)(-0.5f * powf((float)((float)i - (float)half) / gauss_std, 2.0f))) / (sqrtf(2.0f * 3.14159265 * powf(gauss_std, 2)));
        sum += kernel[i];
    }
    for (int i = 0; i < size; ++i) kernel[i] /= sum;
    return half;
}

// Weighted sums of eight lines side by side: out[x] = sum of kernel[s] * from[x + s * stride] for s = 0 .. count - 1, divided
// by the sum of the weights. Any length.
NR_CPU_CLONES static void SmoothAcross(const float *kernel, int count, const float *from, size_t stride, int length, float *out) {
    float weights = 0;
    for (int s = 0; s < count; ++s) weights += kernel[s];
    using NiftyReg::Cpu::Lanes;
    using NiftyReg::Cpu::Store;
    constexpr int kLanes = 8;
    const auto load = [&](int s, int x) __attribute__((always_inline)) {
        return NiftyReg::Cpu::Load(from + s * stride + x);
    };
    int x = 0;
    // An addition has to wait for the previous one of the same voxel, so four groups of voxels take little longer than one
    for (; x + 4 * kLanes <= length; x += 4 * kLanes) {
        Lanes sum0 = {}, sum1 = {}, sum2 = {}, sum3 = {};
        for (int s = 0; s < count; ++s) {
            const float weight = kernel[s];
            sum0 += weight * load(s, x);
            sum1 += weight * load(s, x + kLanes);
            sum2 += weight * load(s, x + 2 * kLanes);
            sum3 += weight * load(s, x + 3 * kLanes);
        }
        Store(out + x, sum0 / weights);
        Store(out + x + kLanes, sum1 / weights);
        Store(out + x + 2 * kLanes, sum2 / weights);
        Store(out + x + 3 * kLanes, sum3 / weights);
    }
    for (; x + kLanes <= length; x += kLanes) {
        Lanes sum = {};
        for (int s = 0; s < count; ++s) sum += kernel[s] * load(s, x);
        Store(out + x, sum / weights);
    }
    for (; x < length; ++x) {
        float sum = 0;
        for (int s = 0; s < count; ++s) sum += kernel[s] * from[s * stride + x];
        out[x] = sum / weights;
    }
}

// The last step: value = smoothed / density, then 1 - correlation.
NR_CPU_CLONES static void LnccRow(const float *covariance, const float *refMean, const float *refSquare, const float *inMean, const float *inSquare,
                                  const float *density, const int *roi, int length, float *result) {
    for (int x = 0; x < length; ++x) {
        const float cov = covariance[x] / density[x], rm = refMean[x] / density[x], rs = refSquare[x] / density[x];
        const float im = inMean[x] / density[x], is = inSquare[x] / density[x];
        const float refStd = rs - rm * rm, inStd = is - im * im;
        const float correlation = (cov - im * rm) / std::sqrt(refStd * inStd);
        result[x] = roi[x] > 0 ? 0.f + (1.0f - correlation) : std::numeric_limits<float>::quiet_NaN();
    }
}

class CpuLncc {
public:
    // The distance for one volume; roi: 1 for the voxels to use, 0 for the others. Returns false, without a result, if a voxel
    // of the region of interest is not a number or the kernel is too large: the original handles these.
    bool Compute(const float *reference, const float *input, const int *roi, int nx, int ny, int nz, const float *spacing, float std, float *result) {
        size[0] = nx; size[1] = ny; size[2] = nz; slice = size_t(nx) * ny;
        const size_t voxels = slice * nz;
        for (int axis = 0; axis < 3; ++axis) {
            half[axis] = GaussianKernel(std, spacing[axis], kernel[axis]);
            if (half[axis] < 0) return false;
        }
        bool valid = true;
        for (size_t i = 0; i < voxels; ++i) {
            const float r = reference[i], v = input[i];
            // The products can be NaN only if one of the values is, or for 0 * infinity
            valid &= roi[i] <= 0 || (std::fabs(r) <= std::numeric_limits<float>::max() && std::fabs(v) <= std::numeric_limits<float>::max());
        }
        if (!valid) return false;

        const bool known = keptRoi.size() == voxels && !memcmp(keptRoi.data(), roi, voxels * sizeof(int)) &&
            !memcmp(keptReference.data(), reference, voxels * sizeof(float)) && !memcmp(keptKernel, kernel, sizeof(kernel));
        if (!known) {
            keptRoi.assign(roi, roi + voxels);
            keptReference.assign(reference, reference + voxels);
            memcpy(keptKernel, kernel, sizeof(kernel));
            FindRows();
            Smooth([](size_t) { return 1.f; }, density);
            Smooth([=](size_t i) { return reference[i]; }, refMean);
            Smooth([=](size_t i) { return reference[i] * reference[i]; }, refSquare);
        }
        Smooth([=](size_t i) { return input[i]; }, inMean);
        Smooth([=](size_t i) { return input[i] * input[i]; }, inSquare);
        Smooth([=](size_t i) { return reference[i] * input[i]; }, covariance);
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int z = 0; z < nz; ++z)
            for (int y = 0; y < ny; ++y) {
                const size_t row = z * slice + size_t(y) * nx;
                if (rowUsed[size_t(z) * ny + y])
                    LnccRow(&covariance[row], &refMean[row], &refSquare[row], &inMean[row], &inSquare[row], &density[row], roi + row, nx, result + row);
                else std::fill(result + row, result + row + nx, std::numeric_limits<float>::quiet_NaN());
            }
        return true;
    }

private:
    // Which rows, slices and y positions hold a voxel of the region of interest
    void FindRows() {
        rowUsed.assign(size_t(size[1]) * size[2], 0); sliceUsed.assign(size[2], 0); columnUsed.assign(size[1], 0);
        for (int z = 0; z < size[2]; ++z)
            for (int y = 0; y < size[1]; ++y) {
                const int *row = &keptRoi[z * slice + size_t(y) * size[0]];
                if (std::any_of(row, row + size[0], [](int v) { return v > 0; }))
                    rowUsed[size_t(z) * size[1] + y] = sliceUsed[z] = columnUsed[y] = 1;
            }
    }
    // Weights that stay inside the image for the voxel at `position`, and the first voxel they apply to
    struct Taps { const float *kernel; int first, count; };
    Taps TapsAt(int axis, int position) const {
        const int first = std::max(position - half[axis], 0), last = std::min(position + half[axis], size[axis] - 1);
        return { kernel[axis] + (first - (position - half[axis])), first, last - first + 1 };
    }
    // Smooths value(voxel), 0 outside the region of interest, along x, y and z
    template<class Value>
    void Smooth(const Value& value, std::vector<float>& out) {
        const int nx = size[0], ny = size[1], nz = size[2];
        if (alongY.size() != slice * nz) alongY.assign(slice * nz, 0);
        if (out.size() != slice * nz) out.resize(slice * nz);
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int z = 0; z < nz; ++z) {
            float *plane = &alongY[z * slice];
            if (!sliceUsed[z]) { std::fill(plane, plane + slice, 0.f); continue; }
            std::vector<float> line(nx), alongX(slice, 0.f);
            for (int y = 0; y < ny; ++y) {
                if (!rowUsed[size_t(z) * ny + y]) continue;
                const size_t row = z * slice + size_t(y) * nx;
                for (int x = 0; x < nx; ++x) line[x] = keptRoi[row + x] > 0 ? value(row + x) : 0;
                float *to = &alongX[size_t(y) * nx];
                // Voxels whose kernel is cut off by the border one by one, the others together
                const int inner = std::min(half[0], nx), end = std::max(nx - half[0], inner);
                const auto one = [&](int x) {
                    const Taps taps = TapsAt(0, x);
                    SmoothAcross(taps.kernel, taps.count, &line[taps.first], 1, 1, to + x);
                };
                for (int x = 0; x < inner; ++x) one(x);
                if (end > inner) SmoothAcross(kernel[0], 2 * half[0] + 1, line.data(), 1, end - inner, to + inner);
                for (int x = end; x < nx; ++x) one(x);
            }
            for (int y = 0; y < ny; ++y) {
                if (!columnUsed[y]) { std::fill(plane + size_t(y) * nx, plane + size_t(y + 1) * nx, 0.f); continue; }
                const Taps taps = TapsAt(1, y);
                SmoothAcross(taps.kernel, taps.count, &alongX[size_t(taps.first) * nx], nx, nx, plane + size_t(y) * nx);
            }
        }
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int z = 0; z < nz; ++z) {
            const Taps taps = TapsAt(2, z);
            for (int y = 0; y < ny; ++y)
                if (rowUsed[size_t(z) * ny + y])
                    SmoothAcross(taps.kernel, taps.count, &alongY[taps.first * slice + size_t(y) * nx], slice, nx, &out[z * slice + size_t(y) * nx]);
        }
    }

    int size[3] = {}, half[3] = {};
    size_t slice = 0;
    float kernel[3][kMaxKernel] = {}, keptKernel[3][kMaxKernel] = {};
    std::vector<int> keptRoi;
    std::vector<float> keptReference;
    std::vector<char> rowUsed, sliceUsed, columnUsed;
    std::vector<float> alongY, density, refMean, refSquare, inMean, inSquare, covariance;
};

}  // namespace gif_fusion
