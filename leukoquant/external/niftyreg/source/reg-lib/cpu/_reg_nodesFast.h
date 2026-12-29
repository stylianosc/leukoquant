/** @file _reg_nodesFast.h
 * [leukoquant] Derivatives of a cubic B-spline transformation at its control points, optimised: used by the penalty terms of the
 * non-linear registration (bending energy, linear energy and Jacobian determinant), which are computed for every step tried.
 *
 * A derivative at a node is a sum over its 3 x 3 x 3 neighbours. Nodes do not depend on each other, so eight neighbouring nodes of
 * a row are computed side by side, one per SIMD lane. Within a lane the 27 products are added in the original order, and the
 * nodes are added to the total one after the other, which keeps every sum the same bit for bit.
 */
#pragma once

#include "CpuOptimised.h"
#include "Maths.hpp"
#include <cstring>
#include <vector>
#if defined(__x86_64__)
#include <immintrin.h>
#endif

#if defined(__GNUC__)
#define NR_FAST_NODES
namespace NiftyReg::Cpu {
/* *************************************************************** */
constexpr int nodeLanes = 8;

/// The nodes of a grid that have all their neighbours: 1 to n - 2 along every axis
struct NodeGrid {
    const float *points[3];             // control points, for x, y and z
    int nx, ny, nz;

    explicit NodeGrid(const nifti_image *grid): nx(grid->nx), ny(grid->ny), nz(grid->nz) {
        const size_t nodes = size_t(nx) * ny * nz;
        for (int axis = 0; axis < 3; axis++) points[axis] = static_cast<const float*>(grid->data) + axis * nodes;
    }
    /// A row needs at least eight nodes
    static bool Supported(const nifti_image *grid) { return IsOptimised() && grid->nx - 2 >= nodeLanes; }
    size_t First(const int y, const int z) const { return (size_t(z) * ny + y) * nx; }
};
/// The 27 neighbours of eight nodes, x fastest. `at`: index of the first of the nodes
class Neighbours {
    const float *values;
    size_t row, slice;
public:
    inline __attribute__((always_inline)) Neighbours(const NodeGrid& grid, const int axis, const size_t at):
        values(grid.points[axis] + at - size_t(grid.nx) * grid.ny - grid.nx - 1), row(grid.nx), slice(size_t(grid.nx) * grid.ny) {}
    inline __attribute__((always_inline)) Lanes operator()(const int a, const int b, const int c) const {
        return Load(values + c * slice + b * row + a);
    }
};
/// Calls eight(x of the first node, first lane to use) for the nodes of a row; the last eight overlap with those before
template<class Eight>
inline __attribute__((always_inline)) void ForNodesOfRow(const NodeGrid& grid, const Eight& eight) {
    for (int x = 1; x < grid.nx - 1; x += nodeLanes) {
        const int start = x < grid.nx - 1 - nodeLanes ? x : grid.nx - 1 - nodeLanes;
        eight(start, x - start);
    }
}
/* *************************************************************** */
/// First derivatives along x, y and z of one coordinate at eight nodes
struct FirstDerivatives {
    Lanes x{}, y{}, z{};
    inline __attribute__((always_inline)) FirstDerivatives(const Neighbours& neighbours, const float *basisX, const float *basisY, const float *basisZ) {
        for (int c = 0, i = 0; c < 3; c++)
            for (int b = 0; b < 3; b++)
                for (int a = 0; a < 3; a++, i++) {
                    const Lanes coefficient = neighbours(a, b, c);
                    x += basisX[i] * coefficient;
                    y += basisY[i] * coefficient;
                    z += basisZ[i] * coefficient;
                }
    }
};
/// row * (a, b, c) as in nifti_mat33_mul
inline __attribute__((always_inline)) Lanes Reorient(const float (&row)[3], const Lanes a, const Lanes b, const Lanes c) {
    return row[0] * a + row[1] * b + row[2] * c;
}
/// Jacobian determinants of the nodes of row (y, z): reg_cubic_spline_jacobian3D at the control points
NR_CPU_CLONES static void NodeDeterminants(const NodeGrid& grid, const int y, const int z, const float *basisX, const float *basisY, const float *basisZ, const mat33& reorientation, float *determinants) {
    ForNodesOfRow(grid, [&](const int x, const int used) __attribute__((always_inline)) {
        const size_t at = grid.First(y, z) + x;
        const FirstDerivatives dx(Neighbours(grid, 0, at), basisX, basisY, basisZ);
        const FirstDerivatives dy(Neighbours(grid, 1, at), basisX, basisY, basisZ);
        const FirstDerivatives dz(Neighbours(grid, 2, at), basisX, basisY, basisZ);
        Lanes m[3][3];
        for (int r = 0; r < 3; r++) {
            m[r][0] = Reorient(reorientation.m[r], dx.x, dy.x, dz.x);
            m[r][1] = Reorient(reorientation.m[r], dx.y, dy.y, dz.y);
            m[r][2] = Reorient(reorientation.m[r], dx.z, dy.z, dz.z);
        }
        float result[nodeLanes];
        for (int l = 0; l < nodeLanes; l++) {       // nifti_mat33_determ
            const double r11 = m[0][0][l], r12 = m[0][1][l], r13 = m[0][2][l], r21 = m[1][0][l], r22 = m[1][1][l], r23 = m[1][2][l];
            const double r31 = m[2][0][l], r32 = m[2][1][l], r33 = m[2][2][l];
            result[l] = static_cast<float>(r11 * r22 * r33 - r11 * r32 * r23 - r21 * r12 * r33 + r21 * r32 * r13 + r31 * r12 * r23 - r31 * r22 * r13);
        }
        std::memcpy(determinants + x - 1 + used, result + used, (nodeLanes - used) * sizeof(float));
    });
}
/// Matrices of the nodes of a row, element by element
class NodeMatrixRow {
    std::vector<float> values;
    int nodes;
public:
    explicit NodeMatrixRow(const int nodesOfRow): values(9 * nodesOfRow), nodes(nodesOfRow) {}
    int Nodes() const { return nodes; }
    float* Element(const int r, const int c) { return &values[(r * 3 + c) * nodes]; }
    const float* Element(const int r, const int c) const { return &values[(r * 3 + c) * nodes]; }
    mat33 Matrix(const int node) const {
        mat33 matrix;
        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) matrix.m[r][c] = Element(r, c)[node];
        return matrix;
    }
};
/// Matrices of the nodes of row (y, z) before the rotation is taken out: reg_spline_approxLinearEnergyValue3D
NR_CPU_CLONES static void NodeMatrices(const NodeGrid& grid, const int y, const int z, const float *basisX, const float *basisY, const float *basisZ, const mat33& reorientation, NodeMatrixRow& matrices) {
    ForNodesOfRow(grid, [&](const int x, int) __attribute__((always_inline)) {
        const size_t at = grid.First(y, z) + x;
        for (int axis = 0; axis < 3; axis++) {
            const FirstDerivatives d(Neighbours(grid, axis, at), basisX, basisY, basisZ);
            for (int r = 0; r < 3; r++) Store(matrices.Element(r, axis) + x - 1, Reorient(reorientation.m[r], d.x, d.y, d.z));
        }
    });
}
/* *************************************************************** */
#if defined(__x86_64__)
#define NR_FAST_LINEAR_ENERGY
#define NR_AVX_INLINE_NODES inline __attribute__((always_inline, target("avx")))
/// Four matrices side by side. The functions follow nifti_mat33_inverse, nifti_mat33_polar and so on, operation by operation and
/// with the same changes between single and double precision.
typedef float Four __attribute__((vector_size(16)));
typedef double FourDouble __attribute__((vector_size(32)));
struct FourMatrices {
    Four m[3][3];

    static NR_AVX_INLINE_NODES FourDouble Double(const Four a) { return FourDouble(_mm256_cvtps_pd(__m128(a))); }
    static NR_AVX_INLINE_NODES Four Single(const FourDouble a) { return Four(_mm256_cvtpd_ps(__m256d(a))); }
    static NR_AVX_INLINE_NODES FourDouble Absolute(const Four a) { return Double(Four(_mm_andnot_ps(_mm_set1_ps(-0.f), __m128(a)))); }
    static NR_AVX_INLINE_NODES Four Root(const Four a) { return Single(FourDouble(_mm256_sqrt_pd(__m256d(Double(a))))); }
    static NR_AVX_INLINE_NODES Four Select(const Four where, const Four a, const Four b) { return Four(_mm_blendv_ps(__m128(b), __m128(a), __m128(where))); }
    /// Single precision mask of a double precision comparison
    static NR_AVX_INLINE_NODES Four Narrow(const __m256d where) {
        const __m256 lanes = _mm256_castpd_ps(where);
        return Four(_mm_shuffle_ps(_mm256_castps256_ps128(lanes), _mm256_extractf128_ps(lanes, 1), _MM_SHUFFLE(2, 0, 2, 0)));
    }
    /// The larger of a and b; a if one of them is not a number and in the first argument
    static NR_AVX_INLINE_NODES Four Larger(const Four a, const Four b) { return Select(Four(_mm_cmplt_ps(__m128(a), __m128(b))), b, a); }

    NR_AVX_INLINE_NODES FourDouble Determinant() const {
        const FourDouble r11 = Double(m[0][0]), r12 = Double(m[0][1]), r13 = Double(m[0][2]), r21 = Double(m[1][0]), r22 = Double(m[1][1]), r23 = Double(m[1][2]);
        const FourDouble r31 = Double(m[2][0]), r32 = Double(m[2][1]), r33 = Double(m[2][2]);
        return r11 * r22 * r33 - r11 * r32 * r23 - r21 * r12 * r33 + r21 * r32 * r13 + r31 * r12 * r23 - r31 * r22 * r13;
    }
    NR_AVX_INLINE_NODES void SetInverse(const FourMatrices& a) {
        const FourDouble r11 = Double(a.m[0][0]), r12 = Double(a.m[0][1]), r13 = Double(a.m[0][2]), r21 = Double(a.m[1][0]), r22 = Double(a.m[1][1]), r23 = Double(a.m[1][2]);
        const FourDouble r31 = Double(a.m[2][0]), r32 = Double(a.m[2][1]), r33 = Double(a.m[2][2]);
        const FourDouble determinant = a.Determinant();
        alignas(32) double inverse[4];
        _mm256_store_pd(inverse, __m256d(determinant));
        // The original divides in the 80-bit format and then rounds to 64 bits, which can differ from one division in 64 bits
        for (double& i : inverse) if (i != 0) i = static_cast<double>(1.0L / i);
        const FourDouble deti = FourDouble(_mm256_load_pd(inverse));
        m[0][0] = Single(deti * (r22 * r33 - r32 * r23));
        m[0][1] = Single(deti * (-r12 * r33 + r32 * r13));
        m[0][2] = Single(deti * (r12 * r23 - r22 * r13));
        m[1][0] = Single(deti * (-r21 * r33 + r31 * r23));
        m[1][1] = Single(deti * (r11 * r33 - r31 * r13));
        m[1][2] = Single(deti * (-r11 * r23 + r21 * r13));
        m[2][0] = Single(deti * (r21 * r32 - r31 * r22));
        m[2][1] = Single(deti * (-r11 * r32 + r31 * r12));
        m[2][2] = Single(deti * (r11 * r22 - r21 * r12));
    }
    NR_AVX_INLINE_NODES Four RowNorm() const {
        const Four r1 = Single(Absolute(m[0][0]) + Absolute(m[0][1]) + Absolute(m[0][2])), r2 = Single(Absolute(m[1][0]) + Absolute(m[1][1]) + Absolute(m[1][2]));
        const Four r3 = Single(Absolute(m[2][0]) + Absolute(m[2][1]) + Absolute(m[2][2]));
        return Larger(Larger(r1, r2), r3);
    }
    NR_AVX_INLINE_NODES Four ColumnNorm() const {
        const Four r1 = Single(Absolute(m[0][0]) + Absolute(m[1][0]) + Absolute(m[2][0])), r2 = Single(Absolute(m[0][1]) + Absolute(m[1][1]) + Absolute(m[2][1]));
        const Four r3 = Single(Absolute(m[0][2]) + Absolute(m[1][2]) + Absolute(m[2][2]));
        return Larger(Larger(r1, r2), r3);
    }
    /// The closest rotations. Returns false if a matrix has no inverse: left to the original.
    NR_AVX_INLINE_NODES bool SetPolar(const FourMatrices& a) {
        FourMatrices x = a, y;
        if (_mm_movemask_ps(_mm_cmpeq_ps(__m128(Single(x.Determinant())), _mm_setzero_ps()))) return false;
        const Four one = { 1.f, 1.f, 1.f, 1.f };
        Four difference = one, active = Four(_mm_castsi128_ps(_mm_set1_epi32(-1)));
        for (int k = 1;; k++) {
            y.SetInverse(x);
            Four gam = one, gmi = one;
            const Four far = Narrow(_mm256_cmp_pd(__m256d(Double(difference)), _mm256_set1_pd(0.3), _CMP_GT_OQ));
            if (_mm_movemask_ps(__m128(far))) {
                const Four alp = Root(x.RowNorm() * x.ColumnNorm()), bet = Root(y.RowNorm() * y.ColumnNorm()), root = Root(bet / alp);
                gam = Select(far, root, one);
                gmi = Select(far, Single(1.0 / Double(root)), one);
            }
            FourDouble sum{};
            FourMatrices z;
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++) {
                    z.m[r][c] = Single(0.5 * Double(gam * x.m[r][c] + gmi * y.m[c][r]));
                    sum += Absolute(z.m[r][c] - x.m[r][c]);
                    m[r][c] = Select(active, z.m[r][c], m[r][c]);       // finished matrices stay as they are
                }
            difference = Single(sum);
            if (k > 100) return true;
            const Four finished = Narrow(_mm256_cmp_pd(__m256d(Double(difference)), _mm256_set1_pd(3.e-6), _CMP_LT_OQ));
            active = Four(_mm_andnot_ps(__m128(finished), __m128(active)));
            if (!_mm_movemask_ps(__m128(active))) return true;
            x = z;
        }
    }
};
/// Adds the linear energy of the nodes of a row to the total, as LinearEnergyOfNode() node by node; one(node) is called for the
/// nodes that cannot be done here. A row has at least four nodes.
template<class One>
__attribute__((target("avx"))) void AddLinearEnergy(const NodeMatrixRow& row, double& total, const One& one) {
    const int nodes = row.Nodes();
    for (int i = 0; i < nodes; i += 4) {
        const int start = i < nodes - 4 ? i : nodes - 4;
        FourMatrices matrix, rotation, inverse;
        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) matrix.m[r][c] = Four(_mm_loadu_ps(row.Element(r, c) + start));
        rotation = matrix;
        if (!rotation.SetPolar(matrix)) {
            for (int l = i - start; l < 4; l++) total += one(row.Matrix(start + l));
            continue;
        }
        inverse.SetInverse(rotation);
        FourMatrices rest;
        for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++) {
                rest.m[r][c] = inverse.m[r][0] * matrix.m[0][c] + inverse.m[r][1] * matrix.m[1][c] + inverse.m[r][2] * matrix.m[2][c];
                if (r == c) rest.m[r][c] = rest.m[r][c] - 1.f;
            }
        FourDouble value{};
        for (int b = 0; b < 3; b++)
            for (int a = 0; a < 3; a++) {
                const FourDouble symmetric = 0.5 * FourMatrices::Double(rest.m[a][b] + rest.m[b][a]);
                value += symmetric * symmetric;
            }
        for (int l = i - start; l < 4; l++) total += value[l];
    }
}
#endif
/* *************************************************************** */
/// Second derivatives of one coordinate at eight nodes
struct SecondDerivatives {
    Lanes xx{}, yy{}, zz{}, xy{}, yz{}, xz{};
    inline __attribute__((always_inline)) SecondDerivatives(const Neighbours& neighbours, const float *const (&basis)[6]) {
        for (int c = 0, i = 0; c < 3; c++)
            for (int b = 0; b < 3; b++)
                for (int a = 0; a < 3; a++, i++) {
                    const Lanes coefficient = neighbours(a, b, c);
                    xx += basis[0][i] * coefficient;
                    yy += basis[1][i] * coefficient;
                    zz += basis[2][i] * coefficient;
                    xy += basis[3][i] * coefficient;
                    yz += basis[4][i] * coefficient;
                    xz += basis[5][i] * coefficient;
                }
    }
    inline __attribute__((always_inline)) Lanes Pure() const { return xx * xx + yy * yy + zz * zz; }
    inline __attribute__((always_inline)) Lanes Mixed() const { return xy * xy + yz * yz + xz * xz; }
};
/// Adds the bending energy of the nodes of row (y, z) to the total: reg_spline_approxBendingEnergyValue3D.
/// basis: second derivatives xx, yy, zz, xy, yz, xz
NR_CPU_CLONES static void AddNodeBending(const NodeGrid& grid, const int y, const int z, const float *const (&basis)[6], double& total) {
    double sum = total;
    ForNodesOfRow(grid, [&](const int x, const int used) __attribute__((always_inline)) {
        const size_t at = grid.First(y, z) + x;
        const SecondDerivatives dx(Neighbours(grid, 0, at), basis), dy(Neighbours(grid, 1, at), basis), dz(Neighbours(grid, 2, at), basis);
        // Single precision up to here; the sums of the three coordinates are in double precision and in this order. The squares
        // of one coordinate are not added up first: that is how the original expression is evaluated.
        const Lanes first = dx.Pure(), mixedX = dx.Mixed(), mixedY = dy.Mixed(), mixedZ = dz.Mixed();
        const Lanes squares[6] = { dy.xx * dy.xx, dy.yy * dy.yy, dy.zz * dy.zz, dz.xx * dz.xx, dz.yy * dz.yy, dz.zz * dz.zz };
        double energy[nodeLanes];
        for (int l = 0; l < nodeLanes; l++)
            energy[l] = first[l] + 2.0 * mixedX[l] + squares[0][l] + squares[1][l] + squares[2][l] + 2.0 * mixedY[l] +
                squares[3][l] + squares[4][l] + squares[5][l] + 2.0 * mixedZ[l];
        for (int l = used; l < nodeLanes; l++) sum += energy[l];
    });
    total = sum;
}
/* *************************************************************** */
} // namespace NiftyReg::Cpu
#endif
