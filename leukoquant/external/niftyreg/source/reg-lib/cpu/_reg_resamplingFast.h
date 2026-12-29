/** @file _reg_resamplingFast.h
 * [leukoquant] Trilinear warping of an image and of its spatial gradient, sixteen voxels at a time.
 *
 * The arithmetic is that of ResampleImage3D (linear interpolation) and TrilinearImageGradient, operation by operation; the
 * steps are only split into short loops over sixteen voxels that the compiler turns into SIMD code. Additions of a sum to its
 * initial 0 are left out inside a voxel and done once at the end, which changes no value and keeps -0 from being written.
 *
 * ResampleImage3D() leaves out voxels outside the image whose weight is 0, so that padding with NaN does not reach a position
 * exactly on the last voxel. Here they are read as 0, which adds nothing. TrilinearImageGradient() has no such rule.
 *
 * WarpRow() and WarpGradientRow() choose the code: with AVX, written out for its registers because gcc converts the positions to
 * double precision one by one and keeps them in memory, or else the short loops. Both give the same values.
 */
#pragma once

#include "CpuOptimised.h"
#include "Maths.hpp"
#include <cstdint>
#include <limits>
#if USE_SSE && defined(__SSE3__)
#include <pmmintrin.h>
#endif
#if defined(__x86_64__)
#include <immintrin.h>
#define NR_FAST_WARP
#endif

namespace NiftyReg::Cpu {
/* *************************************************************** */
constexpr int warpBatch = 16;

struct WarpSource {
    const float *image;                 // floating image, one volume
    int dim[3];
    double toVoxel[3][4];               // millimetres to voxels of the floating image
    float padding;                      // value outside the floating image

    WarpSource(const nifti_image *floating, const float *volume, const float paddingValue): image(volume), dim{ floating->nx, floating->ny, floating->nz }, padding(paddingValue) {
        const mat44& matrix = floating->sform_code > 0 ? floating->sto_ijk : floating->qto_ijk;
        for (int r = 0; r < 3; r++) for (int c = 0; c < 4; c++) toVoxel[r][c] = matrix.m[r][c];
    }
};
/// The eight voxels around sixteen positions, corner[x + 2 y + 4 z], and the weights of the upper ones.
struct Corners {
    float corner[8][warpBatch];
    float weight[3][warpBatch];
    uint8_t outside[warpBatch];         // bit k: corner k is outside the image; only set if `border`
    bool border;                        // some corner is outside the image
};
inline __attribute__((always_inline)) void FetchCorners(const WarpSource& source, const float *const (&position)[3], Corners& corners) {
    int previous[3][warpBatch];
    for (int axis = 0; axis < 3; axis++) {
        const double a = source.toVoxel[axis][0], b = source.toVoxel[axis][1], c = source.toVoxel[axis][2], d = source.toVoxel[axis][3];
        const float *x = position[0], *y = position[1], *z = position[2];
        float voxel[warpBatch];
        for (int v = 0; v < warpBatch; v++)
            voxel[v] = static_cast<float>(a * static_cast<double>(x[v]) + b * static_cast<double>(y[v]) + c * static_cast<double>(z[v]) + d);
        for (int v = 0; v < warpBatch; v++) {
            const int truncated = static_cast<int>(voxel[v]);
            previous[axis][v] = truncated - (voxel[v] < static_cast<float>(truncated));
        }
        for (int v = 0; v < warpBatch; v++) corners.weight[axis][v] = voxel[v] - static_cast<float>(previous[axis][v]);
    }
    const int64_t nx = source.dim[0], ny = source.dim[1], nz = source.dim[2], slice = nx * ny;
    corners.border = false;
#if USE_SSE && defined(__SSE3__)
    // Usually all corners are inside the image: read the two along x together, for four positions at a time
    unsigned outside = 0;               // the highest bit is set by a negative number; unsigned, as positions can be anything
    for (int axis = 0; axis < 3; axis++) {
        const unsigned last = source.dim[axis] - 2;
        for (int v = 0; v < warpBatch; v++) {
            const unsigned from = previous[axis][v];
            outside |= from | (last - from);
        }
    }
    if (!(outside >> 31)) {
        for (int v = 0; v < warpBatch; v += 4) {
            const float *from[4];
            for (int i = 0; i < 4; i++) from[i] = source.image + previous[2][v + i] * slice + previous[1][v + i] * nx + previous[0][v + i];
            const int64_t offset[4] = { 0, nx, slice, slice + nx };
            for (int k = 0; k < 4; k++) {
                const auto pair = [&](const int i) __attribute__((always_inline)) {
                    const __m128 low = _mm_loadl_pi(_mm_setzero_ps(), reinterpret_cast<const __m64*>(from[i] + offset[k]));
                    return _mm_loadh_pi(low, reinterpret_cast<const __m64*>(from[i + 1] + offset[k]));
                };
                const __m128 first = pair(0), second = pair(2);
                _mm_storeu_ps(corners.corner[2 * k] + v, _mm_shuffle_ps(first, second, _MM_SHUFFLE(2, 0, 2, 0)));
                _mm_storeu_ps(corners.corner[2 * k + 1] + v, _mm_shuffle_ps(first, second, _MM_SHUFFLE(3, 1, 3, 1)));
            }
        }
        return;
    }
#endif
    for (int v = 0; v < warpBatch; v++) {
        const int64_t x = previous[0][v], y = previous[1][v], z = previous[2][v];
        corners.outside[v] = 0;
        if (x >= 0 && x < nx - 1 && y >= 0 && y < ny - 1 && z >= 0 && z < nz - 1) {
            const float *from = source.image + z * slice + y * nx + x;
            corners.corner[0][v] = from[0];
            corners.corner[1][v] = from[1];
            corners.corner[2][v] = from[nx];
            corners.corner[3][v] = from[nx + 1];
            from += slice;
            corners.corner[4][v] = from[0];
            corners.corner[5][v] = from[1];
            corners.corner[6][v] = from[nx];
            corners.corner[7][v] = from[nx + 1];
        } else {
            for (int k = 0; k < 8; k++) {
                const int64_t cx = x + (k & 1), cy = y + (k >> 1 & 1), cz = z + (k >> 2);
                const bool inside = cx >= 0 && cx < nx && cy >= 0 && cy < ny && cz >= 0 && cz < nz;
                corners.corner[k][v] = inside ? source.image[cz * slice + cy * nx + cx] : source.padding;
                corners.outside[v] |= uint8_t(!inside) << k;
            }
            corners.border |= corners.outside[v] != 0;
        }
    }
}
/* *************************************************************** */
/// Calls batch(first voxel, position[3], voxels) for the voxels [begin, end); the last, incomplete batch repeats its last voxel.
template<class Batch>
inline __attribute__((always_inline)) void ForEachBatch(const float *const (&field)[3], const int *mask, const size_t begin, const size_t end, const Batch& batch) {
    for (size_t i = begin; i < end; i += warpBatch) {
        const int count = end - i < size_t(warpBatch) ? int(end - i) : warpBatch;
        bool active = false;
        for (int v = 0; v < count; v++) active |= mask[i + v] > -1;
        float padded[3][warpBatch];
        const float *position[3] = { field[0] + i, field[1] + i, field[2] + i };
        if (active && count < warpBatch)
            for (int axis = 0; axis < 3; axis++) {
                for (int v = 0; v < warpBatch; v++) padded[axis][v] = position[axis][v < count ? v : count - 1];
                position[axis] = padded[axis];
            }
        batch(i, position, count, active);
    }
}
/* *************************************************************** */
/// ResampleImage3D with linear or nearest neighbour interpolation for the voxels [begin, end). Voxels outside the mask are left as
/// they are. Nearest neighbour is the same sum of eight voxels, with weights of 0 and 1.
NR_CPU_CLONES static void WarpVoxels(const bool nearest, const WarpSource& source, const float *const (&field)[3], const int *mask, float *warped, const size_t begin, const size_t end) {
    ForEachBatch(field, mask, begin, end, [&](const size_t first, const float *const (&position)[3], const int count, const bool active) __attribute__((always_inline)) {
        if (!active) return;
        Corners k;
        FetchCorners(source, position, k);
        float result[warpBatch], upperWeight[3][warpBatch];
        for (int v = 0; v < warpBatch; v++) {
            float x1 = k.weight[0][v], y1 = k.weight[1][v], z1 = k.weight[2][v];
            x1 = x1 < 0 ? 0 : x1; y1 = y1 < 0 ? 0 : y1; z1 = z1 < 0 ? 0 : z1;   // rounding error
            x1 = !nearest ? x1 : x1 >= .5f ? 1.f : 0.f;
            y1 = !nearest ? y1 : y1 >= .5f ? 1.f : 0.f;
            z1 = !nearest ? z1 : z1 >= .5f ? 1.f : 0.f;
            upperWeight[0][v] = x1; upperWeight[1][v] = y1; upperWeight[2][v] = z1;
        }
        if (k.border)
            for (int v = 0; v < warpBatch; v++)
                for (int c = 0; c < 8; c++) {
                    if (!(k.outside[v] >> c & 1)) continue;
                    const float x1 = upperWeight[0][v], y1 = upperWeight[1][v], z1 = upperWeight[2][v];
                    // The product, not the single weights: that is what the original tests, also if it underflows
                    const float weight = (c & 1 ? x1 : 1.f - x1) * (c & 2 ? y1 : 1.f - y1) * (c & 4 ? z1 : 1.f - z1);
                    if (weight == 0) k.corner[c][v] = 0;
                }
        for (int v = 0; v < warpBatch; v++) {
            const float x1 = upperWeight[0][v], y1 = upperWeight[1][v], z1 = upperWeight[2][v];
            const float x0 = 1.f - x1, y0 = 1.f - y1, z0 = 1.f - z1;
            const float lower = (k.corner[0][v] * x0 + k.corner[1][v] * x1) * y0 + (k.corner[2][v] * x0 + k.corner[3][v] * x1) * y1;
            const float upper = (k.corner[4][v] * x0 + k.corner[5][v] * x1) * y0 + (k.corner[6][v] * x0 + k.corner[7][v] * x1) * y1;
            result[v] = lower * z0 + upper * z1 + 0.f;
        }
        for (int v = 0; v < count; v++) if (mask[first + v] > -1) warped[first + v] = result[v];
    });
}
/* *************************************************************** */
/// TrilinearImageGradient for the voxels [begin, end): derivatives along the voxel axes, 0 outside the mask and instead of NaN.
NR_CPU_CLONES static void WarpGradientVoxels(const WarpSource& source, const float *const (&field)[3], const int *mask, float *const (&gradient)[3], const size_t begin, const size_t end) {
    ForEachBatch(field, mask, begin, end, [&](const size_t first, const float *const (&position)[3], const int count, const bool active) __attribute__((always_inline)) {
        float result[3][warpBatch];
        if (active) {
            Corners k;
            FetchCorners(source, position, k);
            for (int v = 0; v < warpBatch; v++) {
                const float x1 = k.weight[0][v], y1 = k.weight[1][v], z1 = k.weight[2][v];
                const float x0 = 1.f - x1, y0 = 1.f - y1, z0 = 1.f - z1;
                // Along x for the four edges: difference and interpolated value
                const float d0 = k.corner[1][v] - k.corner[0][v], d1 = k.corner[3][v] - k.corner[2][v];
                const float d2 = k.corner[5][v] - k.corner[4][v], d3 = k.corner[7][v] - k.corner[6][v];
                const float e0 = k.corner[0][v] * x0 + k.corner[1][v] * x1, e1 = k.corner[2][v] * x0 + k.corner[3][v] * x1;
                const float e2 = k.corner[4][v] * x0 + k.corner[5][v] * x1, e3 = k.corner[6][v] * x0 + k.corner[7][v] * x1;
                const float gx = (d0 * y0 + d1 * y1) * z0 + (d2 * y0 + d3 * y1) * z1 + 0.f;
                const float gy = (e1 - e0) * z0 + (e3 - e2) * z1 + 0.f;
                const float gz = (e2 * y0 + e3 * y1) - (e0 * y0 + e1 * y1) + 0.f;
                result[0][v] = gx == gx ? gx : 0;
                result[1][v] = gy == gy ? gy : 0;
                result[2][v] = gz == gz ? gz : 0;
            }
        }
        for (int axis = 0; axis < 3; axis++)
            for (int v = 0; v < count; v++) gradient[axis][first + v] = mask[first + v] > -1 ? result[axis][v] : 0;
    });
}
/* *************************************************************** */
#ifdef NR_FAST_WARP
/// Eight positions: the voxel below each and the weights of the voxel above it
struct EightCells {
    __m256i previous[3];
    __m256 weight[3];
    __m256 skipped;         // lanes that are not read: outside the mask, or completely outside the floating image
    __m256 outside;         // the latter
};
/// The floating image and the conversion of positions, ready for eight positions at a time
class EightFetcher {
    alignas(32) double toVoxel[3][4][4];    // every number four times
    alignas(32) float limit[3][8];          // a position from 0 to below it can be read
    alignas(32) float beyond[3][8];         // from here on, as below -1, all eight voxels are outside the image
    const float *image;
    // The value there: 0 and NaN stay what they are whatever the weights, of which at least one is 1/8 or more
    bool outsideKnown;
    int64_t offsets[4];                     // to the four rows of a cell
    int nx, slice;

public:
    explicit EightFetcher(const WarpSource& source): image(source.image), outsideKnown(source.padding == 0 || source.padding != source.padding), nx(source.dim[0]), slice(source.dim[0] * source.dim[1]) {
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 4; c++) for (double& lane : toVoxel[r][c]) lane = source.toVoxel[r][c];
            for (float& lane : beyond[r]) lane = static_cast<float>(source.dim[r]);
            // Read() reads two voxels too many along x. They are outside the image after its last row only: leave out the last cells along z.
            for (float& lane : limit[r]) lane = static_cast<float>(source.dim[r] - (r == 2 ? 2 : 1));
        }
        offsets[0] = 0; offsets[1] = nx; offsets[2] = slice; offsets[3] = int64_t(slice) + nx;
    }
    /// Voxels are counted with 32 bits, sizes are converted to single precision
    static bool CanRead(const WarpSource& source) {
        return int64_t(source.dim[0]) * source.dim[1] * source.dim[2] < std::numeric_limits<int>::max() && __builtin_cpu_supports("avx");
    }
    /// unused: lanes outside the mask. Returns false if a used lane is at the border of the image, or not a number.
    __attribute__((always_inline, target("avx"))) bool Locate(const float *const (&position)[3], const __m256 unused, EightCells& to) const {
        __m128 half[3][2];
        for (int h = 0; h < 2; h++) {
            const __m256d x = _mm256_cvtps_pd(_mm_loadu_ps(position[0] + 4 * h)), y = _mm256_cvtps_pd(_mm_loadu_ps(position[1] + 4 * h));
            const __m256d z = _mm256_cvtps_pd(_mm_loadu_ps(position[2] + 4 * h));
            for (int axis = 0; axis < 3; axis++) {
                const __m256d xy = _mm256_add_pd(_mm256_mul_pd(x, _mm256_load_pd(toVoxel[axis][0])), _mm256_mul_pd(y, _mm256_load_pd(toVoxel[axis][1])));
                const __m256d xyz = _mm256_add_pd(xy, _mm256_mul_pd(z, _mm256_load_pd(toVoxel[axis][2])));
                half[axis][h] = _mm256_cvtpd_ps(_mm256_add_pd(xyz, _mm256_load_pd(toVoxel[axis][3])));
            }
        }
        const __m256 all = _mm256_castsi256_ps(_mm256_set1_epi32(-1)), huge = _mm256_set1_ps(1e9f);
        __m256 voxel[3], inside = all, finite = all, beside = _mm256_setzero_ps();
        for (int axis = 0; axis < 3; axis++) {
            const __m256 at = voxel[axis] = _mm256_insertf128_ps(_mm256_castps128_ps256(half[axis][0]), half[axis][1], 1);
            inside = _mm256_and_ps(inside, _mm256_and_ps(_mm256_cmp_ps(at, _mm256_setzero_ps(), _CMP_GE_OQ), _mm256_cmp_ps(at, _mm256_load_ps(limit[axis]), _CMP_LT_OQ)));
            beside = _mm256_or_ps(beside, _mm256_or_ps(_mm256_cmp_ps(at, _mm256_set1_ps(-1.f), _CMP_LT_OQ), _mm256_cmp_ps(at, _mm256_load_ps(beyond[axis]), _CMP_GE_OQ)));
            finite = _mm256_and_ps(finite, _mm256_cmp_ps(_mm256_andnot_ps(_mm256_set1_ps(-0.f), at), huge, _CMP_LT_OQ));
        }
        to.outside = outsideKnown ? _mm256_and_ps(beside, finite) : _mm256_setzero_ps();
        to.skipped = _mm256_or_ps(unused, to.outside);
        if (_mm256_movemask_ps(_mm256_or_ps(inside, to.skipped)) != 0xff) return false;
        for (int axis = 0; axis < 3; axis++) {
            const __m256 at = _mm256_andnot_ps(to.skipped, voxel[axis]);    // the first voxel of the image for skipped lanes
            to.previous[axis] = _mm256_cvttps_epi32(at);                    // not negative, so this rounds down
            to.weight[axis] = _mm256_sub_ps(at, _mm256_cvtepi32_ps(to.previous[axis]));
        }
        return true;
    }
    /// The eight voxels around the positions, corner[x + 2 y + 4 z]
    __attribute__((always_inline, target("avx"))) void Read(const EightCells& cells, __m256 (&corner)[8]) const {
        const __m256i (&previous)[3] = cells.previous;
        const __m128i toRow = _mm_set1_epi32(nx), toSlice = _mm_set1_epi32(slice);
        alignas(16) int index[8];
        const auto setIndex = [&](const __m128i x, const __m128i y, const __m128i z, int *lanes) __attribute__((always_inline, target("avx"))) {
            _mm_store_si128(reinterpret_cast<__m128i*>(lanes), _mm_add_epi32(_mm_add_epi32(x, _mm_mullo_epi32(y, toRow)), _mm_mullo_epi32(z, toSlice)));
        };
        setIndex(_mm256_castsi256_si128(previous[0]), _mm256_castsi256_si128(previous[1]), _mm256_castsi256_si128(previous[2]), index);
        setIndex(_mm256_extractf128_si256(previous[0], 1), _mm256_extractf128_si256(previous[1], 1), _mm256_extractf128_si256(previous[2], 1), index + 4);
        for (int k = 0; k < 4; k++) {
            const float *const row = image + offsets[k];
            // Four voxels of a row for the lanes l and l + 4, of which the first two are needed
            const auto load = [&](const int l) __attribute__((always_inline, target("avx"))) {
                return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(row + index[l])), _mm_loadu_ps(row + index[l + 4]), 1);
            };
            const __m256d first = _mm256_castps_pd(_mm256_unpacklo_ps(load(0), load(1))), second = _mm256_castps_pd(_mm256_unpacklo_ps(load(2), load(3)));
            corner[2 * k] = _mm256_castpd_ps(_mm256_unpacklo_pd(first, second));
            corner[2 * k + 1] = _mm256_castpd_ps(_mm256_unpackhi_pd(first, second));
        }
    }
};
inline __attribute__((always_inline, target("avx"))) __m256 Interpolate(const __m256 a, const __m256 weightA, const __m256 b, const __m256 weightB) {
    return _mm256_add_ps(_mm256_mul_ps(a, weightA), _mm256_mul_ps(b, weightB));
}
/// Calls eight(first voxel, position, unused) for the voxels [begin, end), eight at a time, and rest(from, to) for those it cannot
/// do (it returns false) and for the last ones. Eight voxels outside the mask are given to `outside`.
template<class Eight, class Outside, class Rest>
inline __attribute__((always_inline, target("avx"))) void ForEachEight(const float *const (&field)[3], const int *mask, const size_t begin, const size_t end, const Eight& eight, const Outside& outside, const Rest& rest) {
    size_t i = begin;
    for (; i + 8 <= end; i += 8) {
        const __m256 unused = _mm256_loadu_ps(reinterpret_cast<const float*>(mask + i));    // the sign bit counts
        if (_mm256_movemask_ps(unused) == 0xff) outside(i);
        else {
            const __m256 lanes = _mm256_castsi256_ps(_mm256_insertf128_si256(_mm256_castsi128_si256(
                _mm_srai_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(mask + i)), 31)),
                _mm_srai_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(mask + i + 4)), 31), 1));
            const float *const position[3] = { field[0] + i, field[1] + i, field[2] + i };
            if (!eight(i, position, lanes)) rest(i, i + 8);
        }
    }
    if (i < end) rest(i, end);
}
/// WarpVoxels, eight at a time
template<bool Nearest>
__attribute__((target("avx"))) void WarpEight(const WarpSource& source, const float *const (&field)[3], const int *mask, float *warped, const size_t begin, const size_t end) {
    const EightFetcher fetcher(source);
    const __m256 padding = _mm256_set1_ps(source.padding + 0.f);
    ForEachEight(field, mask, begin, end, [&](const size_t first, const float *const (&position)[3], const __m256 unused) __attribute__((always_inline, target("avx"))) {
        EightCells cells;
        if (!fetcher.Locate(position, unused, cells)) return false;
        const auto store = [&](const __m256 value) __attribute__((always_inline, target("avx"))) {
            _mm256_storeu_ps(warped + first, _mm256_blendv_ps(value, _mm256_loadu_ps(warped + first), unused));
        };
        if (_mm256_movemask_ps(cells.skipped) == 0xff) { store(padding); return true; }
        __m256 corner[8];
        fetcher.Read(cells, corner);
        const __m256 one = _mm256_set1_ps(1.f);
        const auto weightOf = [&](const int axis) __attribute__((always_inline, target("avx"))) {
            return !Nearest ? cells.weight[axis] : _mm256_and_ps(_mm256_cmp_ps(cells.weight[axis], _mm256_set1_ps(.5f), _CMP_GE_OQ), one);
        };
        const __m256 x1 = weightOf(0), y1 = weightOf(1), z1 = weightOf(2);
        const __m256 x0 = _mm256_sub_ps(one, x1), y0 = _mm256_sub_ps(one, y1), z0 = _mm256_sub_ps(one, z1);
        const __m256 lower = Interpolate(Interpolate(corner[0], x0, corner[1], x1), y0, Interpolate(corner[2], x0, corner[3], x1), y1);
        const __m256 upper = Interpolate(Interpolate(corner[4], x0, corner[5], x1), y0, Interpolate(corner[6], x0, corner[7], x1), y1);
        const __m256 result = _mm256_add_ps(Interpolate(lower, z0, upper, z1), _mm256_setzero_ps());
        store(_mm256_blendv_ps(result, padding, cells.outside));
        return true;
    }, [](size_t) {}, [&](const size_t from, const size_t to) { WarpVoxels(Nearest, source, field, mask, warped, from, to); });
}
/// WarpGradientVoxels, eight at a time
__attribute__((target("avx"))) inline void WarpGradientEight(const WarpSource& source, const float *const (&field)[3], const int *mask, float *const (&gradient)[3], const size_t begin, const size_t end) {
    const EightFetcher fetcher(source);
    ForEachEight(field, mask, begin, end, [&](const size_t first, const float *const (&position)[3], const __m256 unused) __attribute__((always_inline, target("avx"))) {
        const __m256 one = _mm256_set1_ps(1.f), zero = _mm256_setzero_ps();
        EightCells cells;
        if (!fetcher.Locate(position, unused, cells)) return false;
        if (_mm256_movemask_ps(cells.skipped) == 0xff) {
            for (int axis = 0; axis < 3; axis++) _mm256_storeu_ps(gradient[axis] + first, zero);
            return true;
        }
        __m256 corner[8];
        fetcher.Read(cells, corner);
        const __m256 x1 = cells.weight[0], y1 = cells.weight[1], z1 = cells.weight[2];
        const __m256 x0 = _mm256_sub_ps(one, x1), y0 = _mm256_sub_ps(one, y1), z0 = _mm256_sub_ps(one, z1);
        // Along x for the four edges: difference and interpolated value
        __m256 d[4], e[4];
        for (int edge = 0; edge < 4; edge++) {
            d[edge] = _mm256_sub_ps(corner[2 * edge + 1], corner[2 * edge]);
            e[edge] = Interpolate(corner[2 * edge], x0, corner[2 * edge + 1], x1);
        }
        const auto store = [&](const int axis, __m256 value) __attribute__((always_inline, target("avx"))) {
            value = _mm256_add_ps(value, zero);
            value = _mm256_and_ps(value, _mm256_cmp_ps(value, value, _CMP_ORD_Q));      // 0 instead of NaN
            _mm256_storeu_ps(gradient[axis] + first, _mm256_andnot_ps(cells.skipped, value));   // the image is flat, or not a number, outside
        };
        store(0, Interpolate(Interpolate(d[0], y0, d[1], y1), z0, Interpolate(d[2], y0, d[3], y1), z1));
        store(1, Interpolate(_mm256_sub_ps(e[1], e[0]), z0, _mm256_sub_ps(e[3], e[2]), z1));
        store(2, _mm256_sub_ps(Interpolate(e[2], y0, e[3], y1), Interpolate(e[0], y0, e[1], y1)));
        return true;
    }, [&](const size_t first) __attribute__((always_inline, target("avx"))) {
        for (int axis = 0; axis < 3; axis++) _mm256_storeu_ps(gradient[axis] + first, _mm256_setzero_ps());
    }, [&](const size_t from, const size_t to) { WarpGradientVoxels(source, field, mask, gradient, from, to); });
}
#endif
/* *************************************************************** */
inline void WarpRow(const bool nearest, const WarpSource& source, const float *const (&field)[3], const int *mask, float *warped, const size_t begin, const size_t end) {
#ifdef NR_FAST_WARP
    if (EightFetcher::CanRead(source)) return nearest ? WarpEight<true>(source, field, mask, warped, begin, end) : WarpEight<false>(source, field, mask, warped, begin, end);
#endif
    WarpVoxels(nearest, source, field, mask, warped, begin, end);
}
inline void WarpGradientRow(const WarpSource& source, const float *const (&field)[3], const int *mask, float *const (&gradient)[3], const size_t begin, const size_t end) {
#ifdef NR_FAST_WARP
    if (EightFetcher::CanRead(source)) return WarpGradientEight(source, field, mask, gradient, begin, end);
#endif
    WarpGradientVoxels(source, field, mask, gradient, begin, end);
}
/* *************************************************************** */
} // namespace NiftyReg::Cpu
