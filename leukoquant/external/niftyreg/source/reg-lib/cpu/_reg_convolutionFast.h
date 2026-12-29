/** @file _reg_convolutionFast.h
 * [leukoquant] Smoothing with a kernel along x, y and z for eight lines side by side: the same sums as the SSE code of
 * reg_tools_kernelConvolution(), in the same order, so the result is the same bit for bit.
 *
 * That code goes along one line at a time, with four partial sums: every fourth voxel goes into the same one. They are added up in
 * pairs, then the last one to three voxels of the kernel one by one. Here every partial sum is a register with the values of eight
 * neighbouring lines.
 */
#pragma once

#include "_reg_tools.h"
#include "CpuOptimised.h"

/// The weights of a kernel along one axis and their sum (_reg_tools.cpp)
double reg_tools_fillConvolutionKernel(float *kernel, int radius, double temp, ConvKernelType kernelType, bool is2d);

#if USE_SSE && defined(__SSE3__) && defined(__GNUC__)
#include <pmmintrin.h>
#include <algorithm>
#include <limits>
#include <vector>

namespace NiftyReg::Cpu {

/// The weights that reach one position along a line, and the first voxel they apply to
struct ConvolutionTaps {
    const float *kernel;
    int first, count;
    float density;                      // sum of the weights, added up like the voxels

    ConvolutionTaps(const float *weights, const int radius, const int position, const int length) {
        first = std::max(position - radius, 0);
        count = std::min(position + radius + 1, length) - first;
        kernel = weights + (first - (position - radius));
        const std::vector<float> ones(count, 1.f);
        density = Along(ones.data());
    }
    /// The sum along one line. voxels: from `first` on
    float Along(const float *voxels) const {
        __m128 sum = _mm_setzero_ps();
        int k = 0;
        for (; k + 4 <= count; k += 4) sum = _mm_add_ps(_mm_mul_ps(_mm_loadu_ps(kernel + k), _mm_loadu_ps(voxels + k)), sum);
        sum = _mm_hadd_ps(sum, sum);
        float total = _mm_cvtss_f32(_mm_hadd_ps(sum, sum));
        for (; k < count; ++k) total += kernel[k] * voxels[k];
        return total;
    }
};

/// The sums of neighbouring lines. rows: the lines side by side, from voxel 0 on, `stride` between the voxels of a line. `length` is
/// rounded up to a multiple of eight, so `rows` and `out` need room for that.
/// Divided by the density: for images in which every voxel counts.
static inline __attribute__((always_inline)) void ConvolveLanes(const ConvolutionTaps& taps, const float *rows, const size_t stride, const int length, float *out) {
    rows += taps.first * stride;
    for (int x = 0; x < length; x += 8) {
        const auto load = [&](const int k) __attribute__((always_inline)) { return Load(rows + k * stride + x); };
        Lanes sum0{}, sum1{}, sum2{}, sum3{};
        int k = 0;
        for (; k + 4 <= taps.count; k += 4) {
            sum0 += taps.kernel[k] * load(k);
            sum1 += taps.kernel[k + 1] * load(k + 1);
            sum2 += taps.kernel[k + 2] * load(k + 2);
            sum3 += taps.kernel[k + 3] * load(k + 3);
        }
        Lanes total = (sum0 + sum1) + (sum2 + sum3);
        for (; k < taps.count; ++k) total += taps.kernel[k] * load(k);
        total /= taps.density;
        Store(out + x, total);
    }
}
NR_CPU_CLONES static void ConvolveAcross(const ConvolutionTaps& taps, const float *rows, const size_t stride, const int length, float *out) {
    ConvolveLanes(taps, rows, stride, length, out);
}

/// first .. end - 1; empty at the start
struct Range {
    int first = std::numeric_limits<int>::max(), end = 0;
    void Add(const int from, const int to) { first = std::min(first, from); end = std::max(end, to); }
    bool Has(const int i) const { return i >= first && i < end; }
    bool Empty() const { return first >= end; }
    Range Wider(const int by) const { return Empty() ? *this : Range{ first - by, end + by }; }
};

/// Three images are smoothed together. Their values lie in groups: eight neighbours along x of the first image, the same eight of
/// the second and of the third.
constexpr int groupSize = 24;

/// The sum over a kernel for one group. Outside `known` all values are 0, so these additions are left out; which partial sum a voxel
/// goes into does not change. at(k): the values that belong to the k-th weight.
template<class At>
static inline __attribute__((always_inline)) void SumGroup(const ConvolutionTaps& taps, const Range& known, const At& at, float *const (&out)[3]) {
    Lanes a0{}, a1{}, a2{}, a3{}, b0{}, b1{}, b2{}, b3{}, c0{}, c1{}, c2{}, c3{};
    const int whole = taps.count & ~3, end = std::min(taps.count, known.end);
    int k = std::max(known.first, 0) & ~3;
    for (; k < std::min(whole, end); k += 4) {
        const float *const weight = taps.kernel + k;
        a0 += weight[0] * Load(at(k, 0)); b0 += weight[0] * Load(at(k, 1)); c0 += weight[0] * Load(at(k, 2));
        a1 += weight[1] * Load(at(k + 1, 0)); b1 += weight[1] * Load(at(k + 1, 1)); c1 += weight[1] * Load(at(k + 1, 2));
        a2 += weight[2] * Load(at(k + 2, 0)); b2 += weight[2] * Load(at(k + 2, 1)); c2 += weight[2] * Load(at(k + 2, 2));
        a3 += weight[3] * Load(at(k + 3, 0)); b3 += weight[3] * Load(at(k + 3, 1)); c3 += weight[3] * Load(at(k + 3, 2));
    }
    Lanes a = (a0 + a1) + (a2 + a3), b = (b0 + b1) + (b2 + b3), c = (c0 + c1) + (c2 + c3);
    for (k = whole; k < end; ++k) {
        const float weight = taps.kernel[k];
        a += weight * Load(at(k, 0)); b += weight * Load(at(k, 1)); c += weight * Load(at(k, 2));
    }
    Store(out[0], a); Store(out[1], b); Store(out[2], c);
}
/// The groups [from, to) of one row, from `stride` floats apart rows of groups. rows: the row of position 0.
/// known: for every group, the rows with values other than 0. wanted: for every group, the positions to calculate. The three results
/// go to out[0..2] + 8 * group, or into groups again if `grouped`.
template<bool grouped>
static inline __attribute__((always_inline)) void SumRow(const ConvolutionTaps& taps, const int position, const float *rows, const size_t stride,
                                                         const Range *known, const Range *wanted, const int groups, float *const (&out)[3]) {
    for (int g = 0; g < groups; ++g) {
        if (!wanted[g].Has(position)) continue;
        const float *const from = rows + taps.first * stride + g * groupSize;
        float *const to[3] = { out[0] + g * (grouped ? groupSize : 8), out[1] + g * (grouped ? groupSize : 8), out[2] + g * (grouped ? groupSize : 8) };
        SumGroup(taps, { known[g].first - taps.first, known[g].end - taps.first },
                 [=](const int k, const int image) __attribute__((always_inline)) { return from + k * stride + 8 * image; }, to);
    }
}
NR_CPU_CLONES static void SumRowGrouped(const ConvolutionTaps& taps, const int position, const float *rows, const size_t stride,
                                        const Range *known, const Range *wanted, const int groups, float *out) {
    float *const to[3] = { out, out + 8, out + 16 };
    SumRow<true>(taps, position, rows, stride, known, wanted, groups, to);
}
NR_CPU_CLONES static void SumRowSeparate(const ConvolutionTaps& taps, const int position, const float *rows, const size_t stride,
                                         const Range *known, const Range *wanted, const int groups, float *const (&out)[3]) {
    SumRow<false>(taps, position, rows, stride, known, wanted, groups, out);
}
/// Eight positions along the lines, all with the same weights. first: the voxel of the first weight for the first position
NR_CPU_CLONES static void SumAlong(const ConvolutionTaps& taps, float *const (&lines)[3], const int first, const Range& known, float *out) {
    float *const to[3] = { out, out + 8, out + 16 };
    SumGroup(taps, { known.first - first - 7, known.end - first },
             [&](const int k, const int image) __attribute__((always_inline)) { return lines[image] + first + k; }, to);
}

/// Smooths three images at once, with one mask and one kernel: what reg_tools_kernelConvolution() gives for the voxels of the mask,
/// without the division by the smoothed mask, which is left to the caller. It works on groups of eight voxels along x and leaves out
///   - groups that no voxel of the mask needs, on the way along x, y and z;
///   - additions of 0: a kernel is cut off where only voxels outside the mask follow.
/// Every pass goes through memory in an order in which its input stays in the first two caches.
/// The mask given to SetMask() may hold more voxels than are used: fill() writes 0 for the others.
class MaskedSmoother {
public:
    int dim[3] = {};

    /// The kernel, for images of the size of `image`. false: a case that is left to the original code
    bool SetKernel(const nifti_image *image, const float sigma, const ConvKernelType kernelType) {
        dim[0] = image->nx; dim[1] = image->ny; dim[2] = image->nz;
        for (int axis = 0; axis < 3; ++axis) {
            taps[axis].clear();
            const double size = sigma > 0 ? sigma / image->pixdim[axis + 1] : std::fabs(sigma);      // mm to voxel, or voxels if negative
            radius[axis] = static_cast<int>(size * 3.0f);
            if (dim[axis] < 2 || kernelType != ConvKernelType::Gaussian || radius[axis] < 1 || radius[axis] > 1024) return false;
            kernel[axis].resize(2 * radius[axis] + 1);
            if (!(reg_tools_fillConvolutionKernel(kernel[axis].data(), radius[axis], size, kernelType, false) > 0)) return false;
            for (int i = 0; i < dim[axis]; ++i) taps[axis].emplace_back(kernel[axis].data(), radius[axis], i, dim[axis]);
        }
        return true;
    }
    /// The mask, > -1 for the voxels to use. false: it holds no voxel
    bool SetMask(const int *mask) {
        const int nx = dim[0], ny = dim[1], nz = dim[2];
        // The voxels of the mask in every row
        rowVoxels.assign(size_t(ny) * nz, {});
        Range all;
        for (size_t row = 0; row < rowVoxels.size(); ++row) {
            const int *voxel = mask + row * nx;
            int a = 0, b = nx - 1;
            while (a < nx && voxel[a] < 0) ++a;
            if (a == nx) continue;
            while (voxel[b] < 0) --b;
            rowVoxels[row].Add(a, b + 1);
            all.Add(a, b + 1);
        }
        if (all.Empty()) return false;
        from = all.first;
        groups = (all.end - all.first + 7) / 8;

        // For the groups of slice z: the rows with voxels of the mask, and those with values after the pass along x
        std::vector<Range> maskRows(size_t(nz) * groups);
        rowsKnown.assign(maskRows.size(), {});
        rowsWanted.assign(maskRows.size(), {});
        slicesKnown.assign(size_t(ny) * groups, {});
        slicesWanted.assign(slicesKnown.size(), {});
        for (int z = 0; z < nz; ++z)
            for (int y = 0; y < ny; ++y) {
                const Range& voxels = rowVoxels[size_t(z) * ny + y];
                if (voxels.Empty()) continue;
                for (int g = GroupOf(voxels.first); g <= GroupOf(voxels.end - 1); ++g) {
                    maskRows[size_t(z) * groups + g].Add(y, y + 1);
                    slicesWanted[size_t(y) * groups + g].Add(z, z + 1);
                }
                const Range reached = GroupsReached(voxels);
                for (int g = reached.first; g < reached.end; ++g) rowsKnown[size_t(z) * groups + g].Add(y, y + 1);
            }
        // The pass along z needs the rows of the mask from the slices around
        for (int z = 0; z < nz; ++z)
            for (int near = std::max(z - radius[2], 0); near <= std::min(z + radius[2], nz - 1); ++near)
                for (int g = 0; g < groups; ++g) {
                    const Range& rows = maskRows[size_t(near) * groups + g];
                    if (!rows.Empty()) rowsWanted[size_t(z) * groups + g].Add(rows.first, rows.end);
                }
        for (int z = 0; z < nz; ++z)
            for (int g = 0; g < groups; ++g) {
                const Range rows = Common(rowsWanted[size_t(z) * groups + g], rowsKnown[size_t(z) * groups + g].Wider(radius[1]));
                for (int y = rows.first; y < rows.end; ++y) slicesKnown[size_t(y) * groups + g].Add(z, z + 1);
            }
        return true;
    }
    /// fill(first voxel, voxels, lines): puts the values of a row into the three lines, 0 for voxels that are not used.
    /// use(first voxel, voxels, lines): gets the smoothed values of every row that holds voxels of the mask; they are valid for those
    /// voxels only. It may change the lines, and write into images that fill() reads. The rows come in any order. It returns a number;
    /// Smooth() returns their sum.
    /// alongY: working space; SmoothAround() needs it as the last call left it.
    template<class Fill, class Use>
    size_t Smooth(std::vector<float>& alongY, const Fill& fill, const Use& use) const {
        alongY.resize(size_t(groups) * groupSize * dim[1] * dim[2]);
        return Run(alongY, rowsWanted, slicesWanted, fill, use);
    }
    /// The same after the values of some voxels have changed, for the voxels that this has an effect on. use() can get parts of rows.
    /// changed: the voxels from the first to the last changed one of every row, [z][y]
    template<class Fill, class Use>
    size_t SmoothAround(std::vector<float>& alongY, const std::vector<Range>& changed, const Fill& fill, const Use& use) const {
        const int ny = dim[1], nz = dim[2];
        std::vector<Range> rows(rowsWanted.size()), slices(slicesWanted.size());
        for (int z = 0; z < nz; ++z) {
            Range *const ofSlice = &rows[size_t(z) * groups];
            for (int y = 0; y < ny; ++y) {
                const Range& voxels = changed[size_t(z) * ny + y];
                if (voxels.Empty()) continue;
                const Range reached = GroupsReached(voxels);
                for (int g = reached.first; g < reached.end; ++g) ofSlice[g].Add(y - radius[1], y + radius[1] + 1);
            }
            for (int g = 0; g < groups; ++g) {
                ofSlice[g] = Common(ofSlice[g], rowsWanted[size_t(z) * groups + g]);
                for (int y = ofSlice[g].first; y < ofSlice[g].end; ++y) slices[size_t(y) * groups + g].Add(z - radius[2], z + radius[2] + 1);
            }
        }
        for (size_t i = 0; i < slices.size(); ++i) slices[i] = Common(slices[i], slicesWanted[i]);
        return Run(alongY, rows, slices, fill, use);
    }
    /// each(first voxel, voxels) for every row that holds voxels of the mask, in the order of the image
    template<class Each>
    void ForEachRow(const Each& each) const {
        for (size_t row = 0; row < rowVoxels.size(); ++row)
            if (!rowVoxels[row].Empty()) each(row * dim[0] + rowVoxels[row].first, rowVoxels[row].end - rowVoxels[row].first);
    }
    size_t Rows() const { return rowVoxels.size(); }
    /// The voxels from the first to the last one of the mask in a row, z * dim[1] + y
    const Range& VoxelsOfRow(const size_t row) const { return rowVoxels[row]; }

private:
    int from = 0, groups = 0;                       // the groups along x: `groups` times eight voxels from `from` on
    int radius[3] = {};
    std::vector<float> kernel[3];
    std::vector<ConvolutionTaps> taps[3];
    std::vector<Range> rowVoxels;                   // [z][y]: the voxels from the first to the last one of the mask
    std::vector<Range> rowsKnown, rowsWanted;       // [z][group]: the rows with values before, and the rows to calculate in, the pass along y
    std::vector<Range> slicesKnown, slicesWanted;   // [y][group]: the same for the slices and the pass along z

    int GroupOf(const int x) const { return (x - from) / 8; }
    /// The groups with values after the pass along x
    Range GroupsReached(const Range& voxels) const {
        return { GroupOf(std::max(voxels.first - radius[0], from)), GroupOf(std::min(voxels.end - 1 + radius[0], from + 8 * groups - 1)) + 1 };
    }
    static Range Common(const Range& a, const Range& b) {
        const Range both{ std::max(a.first, b.first), std::min(a.end, b.end) };
        return both.Empty() ? Range{} : both;
    }
    /// The group that starts at voxel x
    void AlongX(float *const (&lines)[3], const Range& voxels, const int x, float *out) const {
        // The positions whose kernel lies inside the image have the same weights
        if (x >= radius[0] && x + 8 <= dim[0] - radius[0]) return SumAlong(taps[0][x], lines, x - radius[0], voxels, out);
        for (int i = 0; i < 8; ++i)
            for (int image = 0; image < 3; ++image)
                out[8 * image + i] = x + i < dim[0] ? taps[0][x + i].Along(lines[image] + taps[0][x + i].first) : 0;
    }
    /// rows [z][group] and slices [y][group]: what to calculate in the passes along y and z
    template<class Fill, class Use>
    size_t Run(std::vector<float>& alongY, const std::vector<Range>& rows, const std::vector<Range>& slices, const Fill& fill, const Use& use) const {
        const int nx = dim[0], ny = dim[1], nz = dim[2];
        const size_t row = size_t(groups) * groupSize;      // alongY: [y][z][group]
        const auto unionOf = [this](const Range *ranges) {
            Range all;
            for (int g = 0; g < groups; ++g) if (!ranges[g].Empty()) all.Add(ranges[g].first, ranges[g].end);
            return all;
        };
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int z = 0; z < nz; ++z) {
            const Range *const known = &rowsKnown[size_t(z) * groups], *const wanted = &rows[size_t(z) * groups];
            const Range out = unionOf(wanted), in = out.Wider(radius[1]);
            if (out.Empty()) continue;
            std::vector<float> alongX(row * ny, 0.f), values(3 * size_t(nx + 8), 0.f);
            float *const lines[3] = { &values[0], &values[nx + 8], &values[2 * size_t(nx + 8)] };
            for (int y = std::max(in.first, 0); y < std::min(in.end, ny); ++y) {
                const Range& voxels = rowVoxels[size_t(z) * ny + y];
                if (voxels.Empty()) continue;
                float *const at[3] = { lines[0] + voxels.first, lines[1] + voxels.first, lines[2] + voxels.first };
                fill((size_t(z) * ny + y) * nx + voxels.first, voxels.end - voxels.first, at);
                const Range reached = GroupsReached(voxels);
                for (int g = reached.first; g < reached.end; ++g)
                    if (wanted[g].Wider(radius[1]).Has(y)) AlongX(lines, voxels, from + 8 * g, &alongX[y * row + g * groupSize]);
                for (float *line : at) std::fill_n(line, voxels.end - voxels.first, 0.f);
            }
            for (int y = out.first; y < out.end; ++y) SumRowGrouped(taps[1][y], y, alongX.data(), row, known, wanted, groups, &alongY[(size_t(y) * nz + z) * row]);
        }
        size_t total = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:total)
#endif
        for (int y = 0; y < ny; ++y) {
            const Range *const known = &slicesKnown[size_t(y) * groups], *const wanted = &slices[size_t(y) * groups];
            const Range out = unionOf(wanted);
            if (out.Empty()) continue;
            std::vector<float> values(3 * size_t(groups) * 8);
            float *const lines[3] = { &values[0], &values[size_t(groups) * 8], &values[2 * size_t(groups) * 8] };
            for (int z = out.first; z < out.end; ++z) {
                const Range& voxels = rowVoxels[size_t(z) * ny + y];
                if (voxels.Empty()) continue;
                SumRowSeparate(taps[2][z], z, &alongY[size_t(y) * nz * row], row, known, wanted, groups, lines);
                // Neighbouring groups together
                for (int g = GroupOf(voxels.first); g <= GroupOf(voxels.end - 1); ++g) {
                    if (!wanted[g].Has(z)) continue;
                    int last = g;
                    while (last < GroupOf(voxels.end - 1) && wanted[last + 1].Has(z)) ++last;
                    const int first = std::max(voxels.first, from + 8 * g), end = std::min(voxels.end, from + 8 * (last + 1));
                    float *const at[3] = { lines[0] + first - from, lines[1] + first - from, lines[2] + first - from };
                    total += use((size_t(z) * ny + y) * nx + first, end - first, at);
                    g = last;
                }
            }
        }
        return total;
    }
};

}   // namespace NiftyReg::Cpu
#endif
