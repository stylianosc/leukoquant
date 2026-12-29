/** @file _reg_splineFast.h
 * [leukoquant] Cubic B-spline transformation of a control point grid, optimised: deformation field, and search for folded voxels.
 *
 * Deformation field: a voxel is the sum of 4 x 4 x 4 control points times their weights. The SSE code of _reg_localTrans.cpp
 * keeps four partial sums, one per control point along x, and adds them up at the end. SplineCell and SplinePair do exactly
 * these sums for two voxels per 256-bit register of AVX, and read the control points where they are instead of copying the 64
 * of every cell. Without AVX the original code runs.
 *
 * Folded voxels: the non-linear registration ends every level with the Jacobian determinant of every voxel, but uses only the
 * voxels where it is 0 or negative. FindFolded first computes all determinants in a cheaper order of the sums (first over y and
 * z, once per control point; then over x, once per voxel). That rounds differently, by less than a bound computed from the size
 * of the control points. Only voxels nearer to 0 than the bound can be folded, and only for them the original sums are done.
 */
#pragma once

#include "CpuOptimised.h"
#include "Maths.hpp"
#include <algorithm>
#include <cstring>
#include <vector>

#if USE_SSE && defined(__SSE3__) && defined(__GNUC__) && defined(__x86_64__)
#define NR_FAST_SPLINE
#include <immintrin.h>

namespace NiftyReg::Cpu {
/* *************************************************************** */
// get_BSplineBasisValues<float>, here so that it can be inlined
inline void BSplineBasis(const float basis, float *values) {
    const float ff = basis * basis, fff = ff * basis, mf = 1.f - basis;
    values[0] = mf * mf * mf / 6.f;
    values[1] = (3.f * fff - 6.f * ff + 4.f) / 6.f;
    values[2] = (-3.f * fff + 3.f * ff + 3.f * basis + 1.f) / 6.f;
    values[3] = fff / 6.f;
}
inline void BSplineBasis(const float basis, float *values, float *first) {
    BSplineBasis(basis, values);
    first[3] = basis * basis / 2.f;
    first[0] = basis - 1.f / 2.f - first[3];
    first[2] = 1.f + first[0] - 2.f * first[3];
    first[1] = -first[0] - first[2] - first[3];
}
/* *************************************************************** */
/// Where the 16 rows of four control points of a cell start, y fastest, relative to the first
struct CellRows {
    size_t at[16];
    CellRows(const size_t row, const size_t slice) { for (int a = 0; a < 16; a++) at[a] = a / 4 * slice + a % 4 * row; }
};
/// 4 x 4 x 4 control points and the weights of one voxel
struct SplinePoint {
    const float *points[3];             // first control point, for x, y and z
    const CellRows *rows;
    const float *xBasis;                // 4 weights along x
    const float *yzBasis;               // 16 products of the weights along y (fastest) and z, eight apart
};
#define NR_AVX_INLINE inline __attribute__((always_inline, target("avx")))
NR_AVX_INLINE __m256 LoadPair(const float *a, const float *b) {
    return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(a)), _mm_loadu_ps(b), 1);
}
NR_AVX_INLINE __m256 SetPair(const float *a, const float *b) {
    return _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_broadcast_ss(a)), _mm_broadcast_ss(b), 1);
}
/// The partial sums of two voxels, four per voxel, for the three coordinates
struct PairSums {
    __m256 x, y, z;
    NR_AVX_INLINE void Clear() { x = y = z = _mm256_setzero_ps(); }
    NR_AVX_INLINE void Add(const __m256 basis, const __m256 px, const __m256 py, const __m256 pz) {
        x = _mm256_add_ps(_mm256_mul_ps(basis, px), x);
        y = _mm256_add_ps(_mm256_mul_ps(basis, py), y);
        z = _mm256_add_ps(_mm256_mul_ps(basis, pz), z);
    }
    /// The four partial sums added up: (0 + 1) + (2 + 3) if pairwise, ((0 + 1) + 2) + 3 if not. The original code uses the first
    /// for grids of exactly five voxels, the second for all others. position: x, y, z and an unused value for both voxels.
    template<bool Pairwise>
    NR_AVX_INLINE void AddUp(float *position) const {
        __m256 total;
        if (Pairwise) total = _mm256_hadd_ps(_mm256_hadd_ps(x, y), _mm256_hadd_ps(z, z));
        else {
            const __m256 xyLow = _mm256_unpacklo_ps(x, y), xyHigh = _mm256_unpackhi_ps(x, y);
            const __m256 zLow = _mm256_unpacklo_ps(z, z), zHigh = _mm256_unpackhi_ps(z, z);
            total = _mm256_add_ps(_mm256_shuffle_ps(xyLow, zLow, _MM_SHUFFLE(1, 0, 1, 0)), _mm256_shuffle_ps(xyLow, zLow, _MM_SHUFFLE(3, 2, 3, 2)));
            total = _mm256_add_ps(total, _mm256_shuffle_ps(xyHigh, zHigh, _MM_SHUFFLE(1, 0, 1, 0)));
            total = _mm256_add_ps(total, _mm256_shuffle_ps(xyHigh, zHigh, _MM_SHUFFLE(3, 2, 3, 2)));
        }
        _mm256_storeu_ps(position, total);
    }
};
/// Two voxels anywhere in the grid
NR_AVX_INLINE void SplinePair(const SplinePoint& p, const SplinePoint& q, float (&position)[8]) {
    const __m256 xBasis = LoadPair(p.xBasis, q.xBasis);
    const float *px = p.points[0], *py = p.points[1], *pz = p.points[2], *qx = q.points[0], *qy = q.points[1], *qz = q.points[2];
    PairSums sums;
    sums.Clear();
    for (int a = 0; a < 16; a++) {
        const size_t atP = p.rows->at[a], atQ = q.rows->at[a];
        sums.Add(_mm256_mul_ps(SetPair(p.yzBasis + a * 8, q.yzBasis + a * 8), xBasis), LoadPair(px + atP, qx + atQ), LoadPair(py + atP, qy + atQ), LoadPair(pz + atP, qz + atQ));
    }
    sums.AddUp<false>(position);
}
/// Up to six neighbouring voxels of a row within the same cell, two per pair, have the control points and the weights along y and
/// z in common. Here the products of their weights: for each of the 16 rows of control points, four per voxel.
constexpr int cellVoxels = 6;
struct alignas(32) CellWeights {
    float product[16][cellVoxels * 4];

    /// xBasis: the weights along x of the voxels, one after the other
    __attribute__((target("avx"))) void Set(const float *yzBasis, const float *xBasis, const int pairs) {
        for (int k = 0; k < pairs; k++) {
            const __m256 x = _mm256_loadu_ps(xBasis + k * 8);
            for (int a = 0; a < 16; a++) _mm256_store_ps(product[a] + k * 8, _mm256_mul_ps(_mm256_broadcast_ss(yzBasis + a), x));
        }
    }
};
/// The positions of the voxels of a cell. One loop over the 16 rows, not one over z and one over y: gcc unrolls a short inner loop
/// and then has more intermediate results than registers.
template<bool Pairwise, int Pairs>
__attribute__((target("avx"))) void SplineCell(const float *px, const float *py, const float *pz, const CellRows& rows, const CellWeights& weights, float (&position)[cellVoxels * 4]) {
    PairSums first, second, third;
    first.Clear(); second.Clear(); third.Clear();
    for (int a = 0; a < 16; a++) {
        const size_t at = rows.at[a];
        const float *product = weights.product[a];
        const __m256 x = _mm256_broadcast_ps(reinterpret_cast<const __m128*>(px + at));
        const __m256 y = _mm256_broadcast_ps(reinterpret_cast<const __m128*>(py + at));
        const __m256 z = _mm256_broadcast_ps(reinterpret_cast<const __m128*>(pz + at));
        first.Add(_mm256_load_ps(product), x, y, z);
        if (Pairs > 1) second.Add(_mm256_load_ps(product + 8), x, y, z);
        if (Pairs > 2) third.Add(_mm256_load_ps(product + 16), x, y, z);
    }
    first.AddUp<Pairwise>(position);
    if (Pairs > 1) second.AddUp<Pairwise>(position + 8);
    if (Pairs > 2) third.AddUp<Pairwise>(position + 16);
}
/* *************************************************************** */
/// Cell and weights of every voxel along an axis of an image aligned with the grid
struct AxisBasis {
    std::vector<int> cell;
    std::vector<float> values, first;   // 4 per voxel; values has one voxel more, so that they can be read in pairs

    /// As in the original loops: from the position within its cell of five voxels (table), or from the position in the image.
    AxisBasis(const int voxels, const float spacing, const bool table): cell(voxels), values((voxels + 1) * 4), first(voxels * 4) {
        for (int i = 0; i < voxels; i++) {
            cell[i] = table ? i / 5 : static_cast<int>(static_cast<float>(i) / spacing);
            float basis = table ? static_cast<float>(i % 5) / 5.f : static_cast<float>(i) / spacing - static_cast<float>(cell[i]);
            if (basis < 0) basis = 0; // rounding error
            BSplineBasis(basis, &values[i * 4], &first[i * 4]);
        }
    }
    bool Within(const int points) const { return cell.empty() || (cell.front() >= 0 && cell.back() + 4 <= points); }
};
/// One row of a deformation field aligned with the grid. Voxels outside the mask are set to 0, or left as they are.
/// FiveVoxels: a cell is exactly five voxels long, so the weights are the same in every cell of the row.
template<bool FiveVoxels>
__attribute__((target("avx"))) void DeformationRow(const float *const (&rowPoints)[3], const CellRows& rows, const float *yzBasis, const AxisBasis& x, const int *mask, const bool keepOutside, float *const (&field)[3], const int voxels) {
    CellWeights weights;
    bool known = false;
    float position[cellVoxels * 4];
    for (int i = 0, count; i < voxels; i += count) {
        const int cell = x.cell[i];
        bool active = mask[i] > -1;
        for (count = 1; count < cellVoxels && i + count < voxels && x.cell[i + count] == cell; count++) active |= mask[i + count] > -1;
        if (active) {
            const int pairs = (count + 1) / 2;
            if (!known) weights.Set(yzBasis, &x.values[i * 4], pairs);
            known = FiveVoxels;         // the first cell is complete, or the only one
            const float *const px = rowPoints[0] + cell, *const py = rowPoints[1] + cell, *const pz = rowPoints[2] + cell;
            if (pairs > 2) SplineCell<FiveVoxels, 3>(px, py, pz, rows, weights, position);
            else if (pairs > 1) SplineCell<FiveVoxels, 2>(px, py, pz, rows, weights, position);
            else SplineCell<FiveVoxels, 1>(px, py, pz, rows, weights, position);
        }
        for (int k = 0; k < count; k++) {
            if (mask[i + k] > -1) for (int axis = 0; axis < 3; axis++) field[axis][i + k] = position[k * 4 + axis];
            else if (!keepOutside) for (int axis = 0; axis < 3; axis++) field[axis][i + k] = 0;
        }
    }
}
/// The deformation field of a grid aligned with it (cubic B-spline, no composition). Returns false, doing nothing, if this
/// processor or this grid is not supported.
inline bool DeformationField(const nifti_image *grid, nifti_image *field, const int *mask, const bool table) {
    if (!__builtin_cpu_supports("avx")) return false;
    const float spacing[3] = { grid->dx / field->dx, grid->dy / field->dy, grid->dz / field->dz };
    // With one voxel or less per cell the original reuses the control points of the previous cell: left to the original
    if (!(spacing[0] > 1 && spacing[1] > 1 && spacing[2] > 1)) return false;
    const AxisBasis x(field->nx, spacing[0], table), y(field->ny, spacing[1], table), z(field->nz, spacing[2], table);
    if (!x.Within(grid->nx) || !y.Within(grid->ny) || !z.Within(grid->nz)) return false;
    const size_t slice = size_t(grid->nx) * grid->ny, points = slice * grid->nz, fieldSlice = size_t(field->nx) * field->ny, voxels = fieldSlice * field->nz;
    const float *gridPtr = static_cast<const float*>(grid->data);
    float *fieldPtr = static_cast<float*>(field->data);
    const CellRows rows(grid->nx, slice);
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < field->nz; k++)
        for (int j = 0; j < field->ny; j++) {
            float yzBasis[16];
            for (int c = 0, a = 0; c < 4; c++) for (int b = 0; b < 4; b++, a++) yzBasis[a] = y.values[j * 4 + b] * z.values[k * 4 + c];
            const float *first = gridPtr + z.cell[k] * slice + size_t(y.cell[j]) * grid->nx;
            const float *const rowPoints[3] = { first, first + points, first + 2 * points };
            const size_t row = k * fieldSlice + size_t(j) * field->nx;
            float *const rowField[3] = { fieldPtr + row, fieldPtr + voxels + row, fieldPtr + 2 * voxels + row };
            if (table) DeformationRow<true>(rowPoints, rows, yzBasis, x, mask + row, true, rowField, field->nx);
            else DeformationRow<false>(rowPoints, rows, yzBasis, x, mask + row, false, rowField, field->nx);
        }
    return true;
}
/* *************************************************************** */
/// Cells and weights of eight positions along one axis; `at`: positions in control points
struct EightBasis {
    alignas(32) int cell[8];
    Lanes values[4];

    NR_AVX_INLINE void Set(const Lanes at) {
        const __m256i previous = _mm256_cvttps_epi32(_mm256_floor_ps(__m256(at)));
        const Lanes difference = at - Lanes(_mm256_cvtepi32_ps(previous));
        const Lanes basis = Lanes(_mm256_andnot_ps(_mm256_cmp_ps(__m256(difference), _mm256_setzero_ps(), _CMP_LT_OQ), __m256(difference))); // rounding error
        _mm256_store_si256(reinterpret_cast<__m256i*>(cell), previous);
        for (int& c : cell) --c;
        // BSplineBasis
        const Lanes ff = basis * basis, fff = ff * basis, mf = 1.f - basis;
        values[0] = mf * mf * mf / 6.f;
        values[1] = (3.f * fff - 6.f * ff + 4.f) / 6.f;
        values[2] = (-3.f * fff + 3.f * ff + 3.f * basis + 1.f) / 6.f;
        values[3] = fff / 6.f;
    }
};
/// One row of a field of positions (in mm) replaced by their positions after the transformation of the grid. `outside` copies
/// the 64 control points of a cell that is partly outside the grid: outside(cell x, y, z, to[3]).
/// The weights are computed for eight voxels at a time, the positions for two.
template<class Outside>
__attribute__((target("avx"))) void ComposeRow(const nifti_image *grid, const mat44& toGrid, const int *mask, float *const (&field)[3], const int voxels, const Outside& outside) {
    const size_t slice = size_t(grid->nx) * grid->ny, points = slice * grid->nz;
    const float *gridPtr = static_cast<const float*>(grid->data);
    const CellRows gridRows(grid->nx, slice), copiedRows(4, 16);
    alignas(32) float real[3][8], xBasis[8][4];
    float copied[2][3][64], position[8];
    Lanes yzBasis[16];
    EightBasis basis[3];
    for (int begin = 0; begin < voxels; begin += 8) {
        const int count = std::min(voxels - begin, 8);
        int active[8], used = 0;
        for (int v = 0; v < count; v++) if (mask[begin + v] > -1) active[used++] = v;
        if (used == 0) continue;
        Lanes millimetres[3];
        for (int axis = 0; axis < 3; axis++) {
            if (count < 8) for (int v = 0; v < 8; v++) real[axis][v] = field[axis][begin + (v < count ? v : 0)];
            millimetres[axis] = Lanes(_mm256_loadu_ps(count < 8 ? real[axis] : field[axis] + begin));
        }
        for (int axis = 0; axis < 3; axis++)
            basis[axis].Set(toGrid.m[axis][0] * millimetres[0] + toGrid.m[axis][1] * millimetres[1] + toGrid.m[axis][2] * millimetres[2] + toGrid.m[axis][3]);
        for (int a = 0; a < 16; a++) yzBasis[a] = basis[1].values[a % 4] * basis[2].values[a / 4];
        // The four weights of each voxel next to each other
        const __m256 low01 = _mm256_unpacklo_ps(__m256(basis[0].values[0]), __m256(basis[0].values[1])), high01 = _mm256_unpackhi_ps(__m256(basis[0].values[0]), __m256(basis[0].values[1]));
        const __m256 low23 = _mm256_unpacklo_ps(__m256(basis[0].values[2]), __m256(basis[0].values[3])), high23 = _mm256_unpackhi_ps(__m256(basis[0].values[2]), __m256(basis[0].values[3]));
        const __m256 ofVoxel[4] = { _mm256_shuffle_ps(low01, low23, 0x44), _mm256_shuffle_ps(low01, low23, 0xee), _mm256_shuffle_ps(high01, high23, 0x44), _mm256_shuffle_ps(high01, high23, 0xee) };
        for (int v = 0; v < 4; v++) {
            _mm_store_ps(xBasis[v], _mm256_castps256_ps128(ofVoxel[v]));
            _mm_store_ps(xBasis[v + 4], _mm256_extractf128_ps(ofVoxel[v], 1));
        }

        SplinePoint point[2];
        for (int k = 0; k < used; k += 2) {
            const int pair = std::min(used - k, 2);
            for (int i = 0; i < pair; i++) {
                const int v = active[k + i], x = basis[0].cell[v], y = basis[1].cell[v], z = basis[2].cell[v];
                SplinePoint& p = point[i];
                p.xBasis = xBasis[v];
                p.yzBasis = reinterpret_cast<const float*>(yzBasis) + v;
                if (x >= 0 && x <= grid->nx - 4 && y >= 0 && y <= grid->ny - 4 && z >= 0 && z <= grid->nz - 4) {
                    const float *first = gridPtr + z * slice + size_t(y) * grid->nx + x;
                    for (int axis = 0; axis < 3; axis++) p.points[axis] = first + axis * points;
                    p.rows = &gridRows;
                } else {
                    outside(x, y, z, copied[i]);
                    for (int axis = 0; axis < 3; axis++) p.points[axis] = copied[i][axis];
                    p.rows = &copiedRows;
                }
            }
            SplinePair(point[0], point[pair - 1], position);
            for (int i = 0; i < pair; i++) for (int axis = 0; axis < 3; axis++) field[axis][begin + active[k + i]] = position[i * 4 + axis];
        }
    }
}
/* *************************************************************** */
struct FoldedVoxel { size_t index; int x, y, z; mat33 jacobian; float determinant; };

/// Jacobian matrix of one voxel with the sums of reg_cubic_spline_jacobian3D (grid aligned with the image)
inline mat33 VoxelJacobian(const float *const (&points)[3], const size_t row, const size_t slice, const float *xBasis, const float *xFirst,
                           const float *yBasis, const float *yFirst, const float *zBasis, const float *zFirst, const mat33& reorientation) {
    float sum[3][3][4] = {};            // coordinate, direction of the derivative, control point along x
    for (int c = 0; c < 4; c++)
        for (int b = 0; b < 4; b++) {
            const float tempX = yBasis[b] * zBasis[c], tempY = yFirst[b] * zBasis[c], tempZ = yBasis[b] * zFirst[c];
            for (int l = 0; l < 4; l++) {
                const float basis[3] = { xFirst[l] * tempX, xBasis[l] * tempY, xBasis[l] * tempZ };
                for (int axis = 0; axis < 3; axis++)
                    for (int d = 0; d < 3; d++) sum[axis][d][l] += basis[d] * points[axis][c * slice + b * row + l];
            }
        }
    mat33 jacobian;
    for (int axis = 0; axis < 3; axis++)
        for (int d = 0; d < 3; d++) jacobian.m[axis][d] = sum[axis][d][0] + sum[axis][d][1] + sum[axis][d][2] + sum[axis][d][3];
    return nifti_mat33_mul(reorientation, jacobian);
}
/// The voxels of a row that could be folded: columns where the determinant is not clearly positive. Returns their number.
/// The sums over y and z are done once per control point (column), then every voxel needs four columns.
NR_CPU_CLONES static int SuspectVoxels(const float *const (&rowPoints)[3], const size_t row, const size_t slice, const int columns, const AxisBasis& x, const float *yBasis, const float *yFirst,
                                       const float *zBasis, const float *zFirst, const float determinantOfGrid, const float threshold, const float largest, const int voxels, float *work, int *suspects) {
    float *column[3][3];                // direction of the derivative, coordinate
    for (int d = 0; d < 3; d++) for (int axis = 0; axis < 3; axis++) column[d][axis] = work + (d * 3 + axis) * columns;
    std::memset(work, 0, 9 * columns * sizeof(float));
    for (int c = 0; c < 4; c++)
        for (int b = 0; b < 4; b++) {
            const float weight[3] = { yBasis[b] * zBasis[c], yFirst[b] * zBasis[c], yBasis[b] * zFirst[c] };
            for (int axis = 0; axis < 3; axis++) {
                const float *from = rowPoints[axis] + c * slice + b * row;
                for (int d = 0; d < 3; d++) {
                    float *to = column[d][axis];
                    const float w = weight[d];
                    for (int i = 0; i < columns; i++) to[i] += w * from[i];
                }
            }
        }
    int count = 0;
    for (int i = 0; i < voxels; i++) {
        const float *basis = &x.values[i * 4], *first = &x.first[i * 4];
        const int cell = x.cell[i];
        float m[3][3];
        for (int axis = 0; axis < 3; axis++) {
            const float *px = column[0][axis] + cell, *py = column[1][axis] + cell, *pz = column[2][axis] + cell;
            m[axis][0] = first[0] * px[0] + first[1] * px[1] + first[2] * px[2] + first[3] * px[3];
            m[axis][1] = basis[0] * py[0] + basis[1] * py[1] + basis[2] * py[2] + basis[3] * py[3];
            m[axis][2] = basis[0] * pz[0] + basis[1] * pz[1] + basis[2] * pz[2] + basis[3] * pz[3];
        }
        const float determinant = determinantOfGrid * (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
                                                       m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
                                                       m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]));
        float size = 0;
        for (int axis = 0; axis < 3; axis++) for (int d = 0; d < 3; d++) size = std::max(size, std::fabs(m[axis][d]));
        // Written so that NaN is a suspect too
        if (!(determinant > threshold && size < largest)) suspects[count++] = i;
    }
    return count;
}
/// All voxels of the reference image where the Jacobian determinant is not positive (or not a number), in the order of the
/// image, with the determinants and matrices of reg_cubic_spline_jacobian3D. Returns false if the grid is not supported.
inline bool FindFolded(const nifti_image *grid, const nifti_image *reference, std::vector<FoldedVoxel>& folded) {
    folded.clear();
    if (grid->datatype != NIFTI_TYPE_FLOAT32 || grid->nz < 4 || grid->num_ext > 0) return false;
    const float spacing[3] = { grid->dx / reference->dx, grid->dy / reference->dy, grid->dz / reference->dz };
    const AxisBasis x(reference->nx, spacing[0], false), y(reference->ny, spacing[1], false), z(reference->nz, spacing[2], false);
    if (!x.Within(grid->nx) || !y.Within(grid->ny) || !z.Within(grid->nz)) return false;
    const mat33 reorientation = Mat44ToMat33(grid->sform_code > 0 ? &grid->sto_ijk : &grid->qto_ijk);
    const size_t slice = size_t(grid->nx) * grid->ny, points = slice * grid->nz;
    const float *gridPtr = static_cast<const float*>(grid->data);

    // Bound of the rounding errors. An element of the matrix before the reorientation is a sum of 64 products of a control
    // point (at most `position`) and a weight; the absolute weights add up to at most 1.5. No value goes through more than 32
    // roundings of relative size 2^-24, in the original order or in the one above; both can be wrong, hence the factor 2.
    // `grown` is the largest sum of absolute values in a row of the reorientation: an error e, or an element of size s, before
    // it is at most grown * e, or grown * s, after it. A determinant has 6 products of 3 elements, so with elements up to L
    // and errors up to E it is wrong by at most 6 ((L + E)^3 - L^3). The threshold is doubled once more to be safe.
    double position = 0, grown = 0;
    for (size_t i = 0; i < points * 3; i++) position = std::max(position, std::fabs(double(gridPtr[i])));
    for (int r = 0; r < 3; r++) grown = std::max(grown, std::fabs(double(reorientation.m[r][0])) + std::fabs(double(reorientation.m[r][1])) + std::fabs(double(reorientation.m[r][2])));
    constexpr double unit = 1.0 / (1 << 24), elementLimit = 4;
    const double error = 2 * grown * 32 * unit * (1.5 * position + elementLimit / grown);
    const double threshold = 2 * 6 * ((elementLimit + error) * (elementLimit + error) * (elementLimit + error) - elementLimit * elementLimit * elementLimit);
    const double largest = elementLimit / grown;
    if (!(position < 1e6)) return false;
    double determinantOfGrid;
    {
        const auto& r = reorientation.m;
        determinantOfGrid = double(r[0][0]) * (double(r[1][1]) * r[2][2] - double(r[1][2]) * r[2][1]) - double(r[0][1]) * (double(r[1][0]) * r[2][2] - double(r[1][2]) * r[2][0]) +
            double(r[0][2]) * (double(r[1][0]) * r[2][1] - double(r[1][1]) * r[2][0]);
    }
    std::vector<std::vector<FoldedVoxel>> perSlice(reference->nz);
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < reference->nz; k++) {
        std::vector<float> work(9 * grid->nx);
        std::vector<int> suspects(reference->nx);
        for (int j = 0; j < reference->ny; j++) {
            const float *first = gridPtr + z.cell[k] * slice + size_t(y.cell[j]) * grid->nx;
            const float *const rowPoints[3] = { first, first + points, first + 2 * points };
            const int count = SuspectVoxels(rowPoints, grid->nx, slice, grid->nx, x, &y.values[j * 4], &y.first[j * 4], &z.values[k * 4], &z.first[k * 4],
                                            float(determinantOfGrid), float(threshold), float(largest), reference->nx, work.data(), suspects.data());
            for (int s = 0; s < count; s++) {
                const int i = suspects[s];
                const float *const cell[3] = { rowPoints[0] + x.cell[i], rowPoints[1] + x.cell[i], rowPoints[2] + x.cell[i] };
                FoldedVoxel voxel{ (size_t(k) * reference->ny + j) * reference->nx + i, i, j, k, {}, 0 };
                voxel.jacobian = VoxelJacobian(cell, grid->nx, slice, &x.values[i * 4], &x.first[i * 4], &y.values[j * 4], &y.first[j * 4], &z.values[k * 4], &z.first[k * 4], reorientation);
                voxel.determinant = nifti_mat33_determ(voxel.jacobian);
                if (!(voxel.determinant > 0)) perSlice[k].push_back(voxel);
            }
        }
    }
    for (const auto& voxels : perSlice) folded.insert(folded.end(), voxels.begin(), voxels.end());
    return true;
}
/* *************************************************************** */
} // namespace NiftyReg::Cpu
#endif
