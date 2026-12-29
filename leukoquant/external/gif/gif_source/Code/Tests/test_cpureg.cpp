// The optimised CPU registration (CpuOptimised.h) against the original code, step by step: every number bit for bit.
//   test_cpureg [bench]     bench: also print the time of both on images of the size of a T1
#include "CpuOptimised.h"
#include "_gif_lncc.h"
#include "_gif_regions.h"
#include "_seg_tools.h"
#include "_reg_blockMatching.h"
#include "_reg_globalTrans.h"
#include "_reg_localTrans.h"
#include "_reg_localTrans_jac.h"
#include "_reg_localTrans_regul.h"
#include "_reg_nmi.h"
#include "_reg_lncc.h"
#include "_reg_resampling.h"
#include "_reg_tools.h"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <functional>
#include <random>
#include <vector>

static int failures = 0;
static bool bench = false;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)
static std::mt19937 rng(20261223);
static float Uniform(float low, float high) { return std::uniform_real_distribution<float>(low, high)(rng); }
static double Seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static const float nan_ = std::numeric_limits<float>::quiet_NaN();

/// Runs f with the original and with the optimised code; prints both times when benchmarking.
template<class Function> static void Both(const char *name, Function f) {
    double seconds[2];
    for (int optimised = 0; optimised < 2; ++optimised) {
        NiftyReg::Cpu::SetOptimised(optimised);
        const double start = Seconds();
        f(optimised);
        seconds[optimised] = Seconds() - start;
    }
    if (bench) std::printf("  %-34s %8.1f ms -> %7.1f ms  (%.1f x)\n", name, seconds[0] * 1e3, seconds[1] * 1e3, seconds[0] / seconds[1]);
}
/// Bit for bit, so that NaN equals NaN and 0 differs from -0.
template<class T> static size_t Different(const T *a, const T *b, const size_t n) {
    size_t different = 0;
    for (size_t i = 0; i < n; ++i) different += std::memcmp(a + i, b + i, sizeof(T)) != 0;
    return different;
}

static NiftiImage MakeImage(int nx, int ny, int nz, float spacing) {
    const int dims[8] = { 3, nx, ny, nz, 1, 1, 1, 1 };
    nifti_image *n = nifti_make_new_nim(dims, NIFTI_TYPE_FLOAT32, 1);
    nifti_update_dims_from_array(n);
    n->dx = n->dy = n->dz = n->pixdim[1] = n->pixdim[2] = n->pixdim[3] = spacing;
    n->scl_slope = 1; n->qfac = 1; n->qform_code = n->sform_code = 1;
    n->quatern_b = 0.02f; n->quatern_c = -0.05f; n->quatern_d = 0.03f;
    n->qoffset_x = -91.3f; n->qoffset_y = -120.7f; n->qoffset_z = -75.9f;
    n->qto_xyz = nifti_quatern_to_mat44(n->quatern_b, n->quatern_c, n->quatern_d, n->qoffset_x, n->qoffset_y, n->qoffset_z, n->dx, n->dy, n->dz, n->qfac);
    n->qto_ijk = nifti_mat44_inverse(n->qto_xyz);
    n->sto_xyz = n->qto_xyz; n->sto_ijk = n->qto_ijk;
    return NiftiImage(n, NiftiImage::Copy::Acquire);
}
/// Smooth blobs with noise in a dark surrounding; shift moves the pattern, so that two images are related but not equal.
static void Fill(NiftiImage& image, const float shift, const bool flat) {
    float *d = static_cast<float*>(image->data);
    for (int z = 0, i = 0; z < image->nz; ++z) for (int y = 0; y < image->ny; ++y) for (int x = 0; x < image->nx; ++x, ++i) {
        const float u = (x + shift) / image->nx - .5f, v = (y - shift) / image->ny - .5f, w = (z + shift / 2) / image->nz - .5f;
        const bool inside = u * u + v * v + w * w < .2f;
        d[i] = inside ? 500 + 300 * std::sin(17 * u) * std::cos(23 * v + 9 * w) + Uniform(-30, 30) : flat ? 0 : Uniform(0, 5);
    }
}

/// change(voxel, x, y, z, warped image or not): another value for a voxel, for images that are hard to tell apart
static void CheckBlockMatching(const char *name, int nx, int ny, int nz, float nans, float masked, bool flat, int percent,
                               const std::function<float(float, int, int, int, bool)>& change = nullptr) {
    NiftiImage reference = MakeImage(nx, ny, nz, 1), warped = MakeImage(nx, ny, nz, 1);
    Fill(reference, 0, flat); Fill(warped, 2.3f, flat);
    if (change) for (int i = 0; i < int(reference->nvox); ++i) for (NiftiImage *image : { &reference, &warped }) {
        float& voxel = static_cast<float*>((*image)->data)[i];
        voxel = change(voxel, i % nx, i / nx % ny, i / nx / ny, image == &warped);
    }
    std::vector<int> mask(reference->nvox, 0);
    for (int& m : mask) if (Uniform(0, 1) < masked) m = -1;
    float *r = static_cast<float*>(reference->data), *w = static_cast<float*>(warped->data);
    if (nans > 0) {
        for (size_t i = 0; i < reference->nvox; ++i) { if (Uniform(0, 1) < nans) r[i] = nan_; if (Uniform(0, 1) < nans) w[i] = nan_; }
        for (size_t i = 0; i < reference->nvox; ++i) if (int(i % nx) < nx / 5) w[i] = nan_;     // outside the floating image
    }
    _reg_blockMatchingParam params[2];
    for (auto& p : params) initialise_block_matching_method(reference, &p, percent, 50, 1, mask.data());
    for (auto& p : params) for (int i = 0; i < p.activeBlockNumber * 3; ++i) p.referencePosition[i] = p.warpedPosition[i] = -7;
    Both(name, [&](int k) { block_matching_method(reference, warped, &params[k], mask.data()); });
    CHECK(params[0].activeBlockNumber > 0 && params[0].definedActiveBlockNumber > 0);
    CHECK(params[0].definedActiveBlockNumber == params[1].definedActiveBlockNumber);
    CHECK(Different(params[0].referencePosition, params[1].referencePosition, params[0].activeBlockNumber * 3) == 0);
    CHECK(Different(params[0].warpedPosition, params[1].warpedPosition, params[0].activeBlockNumber * 3) == 0);
}

static float* Data(NiftiImage& image) { return static_cast<float*>(image->data); }
/// An image with three values per voxel (deformation field or gradient) in the space of another
static NiftiImage MakeField(const NiftiImage& space) {
    NiftiImage field(space, NiftiImage::Copy::ImageInfo);
    field.setDim(NiftiDim::NDim, 5); field.setDim(NiftiDim::T, 1); field.setDim(NiftiDim::U, 3);
    field.setPixDim(NiftiDim::T, 1); field.setPixDim(NiftiDim::U, 1);
    field.realloc();
    return field;
}
/// Grid with a node every `spacing` voxels: an affine far from the identity plus a random displacement of every node (in mm)
static NiftiImage MakeGrid(const NiftiImage& reference, const float spacing, const float displacement) {
    const float mm[3] = { spacing * reference->dx, spacing * reference->dy, spacing * reference->dz };
    NiftiImage grid;
    reg_createControlPointGrid<float>(grid, reference, mm);         // positions, not displacements
    float *d = Data(grid);
    const size_t n = grid.nVoxelsPerVolume();
    for (size_t i = 0; i < n; ++i) {
        const float x = d[i], y = d[n + i], z = d[2 * n + i];
        d[i] = 1.02f * x + .03f * y - 1.3f + Uniform(-displacement, displacement);
        d[n + i] = -.02f * x + .97f * y + .01f * z + 2.1f + Uniform(-displacement, displacement);
        d[2 * n + i] = .01f * y + 1.01f * z + .4f + Uniform(-displacement, displacement);
    }
    return grid;
}
static std::vector<int> MakeMask(const size_t n, const float masked) {
    std::vector<int> mask(n, 0);
    for (int& m : mask) if (Uniform(0, 1) < masked) m = -1;
    return mask;
}

/// Deformation field of a grid, with and without composition; warped image and its gradient
static void CheckWarp(const char *name, int nx, int ny, int nz, float voxel, float spacing, float displacement, float masked, float nans) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel), floating = MakeImage(nx + 3, ny - 2, nz + 1, voxel);
    Fill(floating, 1.7f, false);
    for (size_t i = 0; i < floating->nvox; ++i) if (Uniform(0, 1) < nans) Data(floating)[i] = nan_;
    NiftiImage grid = MakeGrid(reference, spacing, displacement);
    std::vector<int> mask = MakeMask(reference->nvox, masked);
    NiftiImage field[2] = { MakeField(reference), MakeField(reference) };
    const size_t bytes = field[0]->nvox;
    for (auto& f : field) for (size_t i = 0; i < bytes; ++i) Data(f)[i] = -3;
    Both("deformation field", [&](int k) { reg_spline_getDeformationField(grid, field[k], mask.data(), false, true); });
    CHECK(Different(Data(field[0]), Data(field[1]), bytes) == 0);
    Both("deformation field, no table", [&](int k) { reg_spline_getDeformationField(grid, field[k], nullptr, false, true, true); });
    CHECK(Different(Data(field[0]), Data(field[1]), bytes) == 0);
    // Positions that are not numbers or far beyond any image (a conversion to int is only defined for these on x86)
    for (size_t i = 0; i < bytes; ++i) if (nans > 0 && Uniform(0, 1) < nans) {
#if defined(__x86_64__)
        const float position = Uniform(0, 1) < .5f ? nan_ : 1e12f;
#else
        const float position = 5000;
#endif
        for (auto& f : field) Data(f)[i] = position;
    }
    for (const float padding : { 0.f, nan_, 7.f }) {
        NiftiImage warped[2] = { NiftiImage(reference, NiftiImage::Copy::ImageInfoAndAllocData), NiftiImage(reference, NiftiImage::Copy::ImageInfoAndAllocData) };
        for (auto& w : warped) for (size_t i = 0; i < w->nvox; ++i) Data(w)[i] = -5;
        Both("warp", [&](int k) { reg_resampleImage(floating, warped[k], field[k], mask.data(), 1, padding); });
        size_t different = 0, outside = 0;      // the sign of NaN does not matter
        for (size_t i = 0; i < reference->nvox; ++i) {
            const float a = Data(warped[0])[i], b = Data(warped[1])[i];
            different += a != a ? b == b : Different(&a, &b, 1);
            outside += a != a;
        }
        CHECK(different == 0);
        if (padding != padding) CHECK(outside > 0);
        for (auto& w : warped) for (size_t i = 0; i < w->nvox; ++i) Data(w)[i] = -5;
        Both("warp, nearest neighbour", [&](int k) { reg_resampleImage(floating, warped[k], field[k], mask.data(), 0, padding); });
        different = 0;
        for (size_t i = 0; i < reference->nvox; ++i) {
            const float a = Data(warped[0])[i], b = Data(warped[1])[i];
            different += a != a ? b == b : Different(&a, &b, 1);
        }
        CHECK(different == 0);
        NiftiImage gradient[2] = { MakeField(reference), MakeField(reference) };
        Both("image gradient", [&](int k) { reg_getImageGradient(floating, gradient[k], field[k], mask.data(), 1, padding, 0); });
        CHECK(Different(Data(gradient[0]), Data(gradient[1]), bytes) == 0);
    }
    // Composition: positions partly outside the grid
    for (auto& f : field) { std::memset(f->data, 0, bytes * sizeof(float)); reg_getDeformationFromDisplacement(f); }
    std::vector<float> shift(bytes);
    for (float& v : shift) v = Uniform(-2, 2) + (Uniform(0, 1) < .02f ? Uniform(-60, 60) : 0);
    for (auto& f : field) for (size_t i = 0; i < bytes; ++i) Data(f)[i] += shift[i];
    Both("composition", [&](int k) { reg_spline_getDeformationField(grid, field[k], mask.data(), true, true); });
    CHECK(Different(Data(field[0]), Data(field[1]), bytes) == 0);
}

/// Positions on the border of the image: exactly on the first and last voxels, between them and the outside, and half way. A voxel
/// outside the image counts only if its weight is not 0, so padding with NaN must not reach a position on the last voxel.
static void CheckWarpBorder(const char *name, int nx, int ny, int nz) {
    if (bench) std::printf("%s\n", name);
    NiftiImage floating = MakeImage(nx, ny, nz, 1);
    floating->quatern_b = floating->quatern_c = floating->quatern_d = 0;      // positions in mm are voxels
    floating->qoffset_x = floating->qoffset_y = floating->qoffset_z = 0;
    Mat44Eye(&floating->qto_xyz); Mat44Eye(&floating->qto_ijk); Mat44Eye(&floating->sto_xyz); Mat44Eye(&floating->sto_ijk);
    Fill(floating, 1.7f, false);
    NiftiImage field = MakeField(floating);
    const size_t voxels = floating->nvox;
    const int dim[3] = { nx, ny, nz };
    std::vector<bool> onVoxel(voxels, true);        // every coordinate on a voxel of the image
    const float offsets[8] = { 0, 0, 0, .3f, .5f, .7f, -.3f, 1e-30f };
    for (size_t i = 0; i < voxels; ++i)
        for (int axis = 0; axis < 3; ++axis) {
            const float voxel = Uniform(0, 1) < .4f ? dim[axis] - 1.f : Uniform(0, 1) < .4f ? 0.f : std::floor(Uniform(0, dim[axis] - .001f));
            const float position = voxel + offsets[int(Uniform(0, 7.999f))];
            Data(field)[axis * voxels + i] = position;
            if (position != voxel) onVoxel[i] = false;
        }
    const std::vector<int> mask(voxels, 0);
    for (const float padding : { nan_, 0.f, 7.f })
        for (const int interpolation : { 1, 0 }) {
            NiftiImage warped[2] = { NiftiImage(floating, NiftiImage::Copy::ImageInfoAndAllocData), NiftiImage(floating, NiftiImage::Copy::ImageInfoAndAllocData) };
            Both("warp, border", [&](int k) { reg_resampleImage(floating, warped[k], field, mask.data(), interpolation, padding); });
            size_t different = 0, lost = 0, outside = 0, checked = 0;
            for (size_t i = 0; i < voxels; ++i) {
                const float a = Data(warped[0])[i], b = Data(warped[1])[i];
                different += a != a ? b == b : Different(&a, &b, 1);
                outside += a != a;
                if (!onVoxel[i]) continue;
                const float *at = Data(field) + i;
                const size_t from = (size_t(at[2 * voxels]) * ny + size_t(at[voxels])) * nx + size_t(at[0]);
                lost += Different(&b, Data(floating) + from, 1);
                ++checked;
            }
            CHECK(different == 0);
            CHECK(checked > voxels / 20 && lost == 0);
            if (padding != padding) CHECK(outside > voxels / 20);
        }
}

/// Label propagation: a deformation that is known around the region of interest only gives the same values inside it, as the spline
/// between its voxels reads no other (GIF::PropagateAllSubjectsInformation).
static void CheckRegion(const char *name, int nx, int ny, int nz) {
    if (bench) std::printf("%s\n", name);
    NiftiImage space = MakeImage(nx, ny, nz, 1.1f), complete = MakeField(space), partial = MakeField(space);
    const size_t voxels = space->nvox;
    std::vector<int> target(voxels, 0);
    for (int z = 0, i = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x, ++i)     // a corner of the image and single voxels
        target[i] = (x < nx / 2 && y < ny / 3 && z > nz / 2) || Uniform(0, 1) < .0005f;
    std::vector<int> region = gif_fusion::VoxelsInside(target.data(), voxels), around = gif_fusion::Grow(region, nx, ny, nz, 3);
    size_t wrong = 0, left = 0;
    for (int z = 0, i = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x, ++i) {
        bool near = false;
        for (int c = std::max(z - 3, 0); c <= std::min(z + 3, nz - 1); ++c) for (int b = std::max(y - 3, 0); b <= std::min(y + 3, ny - 1); ++b)
            for (int a = std::max(x - 3, 0); a <= std::min(x + 3, nx - 1); ++a) near |= target[(size_t(c) * ny + b) * nx + a] != 0;
        wrong += (around[i] == 0) != near;
        left += !near;
    }
    CHECK(wrong == 0 && left > voxels / 10);
    std::memset(complete->data, 0, complete->nvox * sizeof(float));
    reg_getDeformationFromDisplacement(complete);
    for (size_t i = 0; i < complete->nvox; ++i) Data(complete)[i] += Uniform(-2, 2);
    for (size_t i = 0; i < complete->nvox; ++i) Data(partial)[i] = around[i % voxels] < 0 ? nan_ : Data(complete)[i];
    NiftiImage composed[3] = { MakeField(space), MakeField(space), MakeField(space) };
    for (auto& c : composed) { std::memset(c->data, 0, c->nvox * sizeof(float)); reg_getDeformationFromDisplacement(c); }
    Both("composition at the voxels", [&](int k) { reg_spline_getDeformationField(k ? partial : complete, composed[k], k ? region.data() : nullptr, true, true); });
    size_t different = 0, inside = 0;
    for (size_t i = 0; i < complete->nvox; ++i) {
        const bool used = region[i % voxels] > -1;
        inside += used;
        different += Different(Data(composed[used ? 0 : 2]) + i, Data(composed[1]) + i, 1);     // not touched outside
    }
    CHECK(different == 0 && inside > 0);
}

/// Folding corrected at every voxel. expected: number of corrections that the original must need (-1: any)
static void CheckFolding(const char *name, int nx, int ny, int nz, float voxel, float spacing, float displacement, int expected, unsigned maxIterations = 20) {
    NiftiImage reference = MakeImage(nx, ny, nz, voxel);
    NiftiImage start = MakeGrid(reference, spacing, displacement), grid[2] = { NiftiImage(start), NiftiImage(start) };
    unsigned iterations[2] = {};
    bool folded[2] = {}, supported = true;
    Both(name, [&](int k) {
        if (k == 1) { supported = reg_spline_removeFolding(grid[1], reference, maxIterations, iterations[1], folded[1]); return; }
        double value = reg_spline_getJacobianPenaltyTerm(grid[0], reference, false);
        while (value != value && iterations[0] < maxIterations) { value = reg_spline_correctFolding(grid[0], reference, false); ++iterations[0]; }
        folded[0] = value != value;
    });
    if (bench) std::printf("    %u iterations, %s\n", iterations[0], folded[0] ? "still folded" : "not folded");
#if USE_SSE
    CHECK(supported);
    CHECK(iterations[0] == iterations[1] && folded[0] == folded[1]);
    CHECK(Different(Data(grid[0]), Data(grid[1]), start->nvox) == 0);
#endif
    if (expected == 0) CHECK(iterations[0] == 0);
    if (expected > 0) CHECK(iterations[0] >= unsigned(expected) && Different(Data(grid[0]), Data(start), start->nvox) > 0);
}

/// Penalty terms at the nodes: Jacobian (not a number if a node is folded), bending energy and linear energy
static void CheckPenalties(const char *name, int nx, int ny, int nz, float voxel, float spacing, float displacement, bool folded) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel), grid = MakeGrid(reference, spacing, displacement);
    double value[2];
    const auto same = [&] { return value[0] == value[1] || (value[0] != value[0] && value[1] != value[1]); };
    Both("Jacobian penalty", [&](int k) { value[k] = reg_spline_getJacobianPenaltyTerm(grid, reference, true); });
    CHECK(same() && (value[0] != value[0]) == folded);
    Both("bending energy", [&](int k) { value[k] = reg_spline_approxBendingEnergy(grid); });
    CHECK(same() && value[0] > 0);
    Both("linear energy", [&](int k) { value[k] = reg_spline_approxLinearEnergy(grid); });
    CHECK(same() && value[0] > 0);
}

/// Gradient of the similarity: for every voxel, then smoothed and read at the nodes
static void CheckNmiGradient(const char *name, int nx, int ny, int nz, float voxel, float spacing, float masked, float nans) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel), warped = MakeImage(nx, ny, nz, voxel), gradient = MakeField(reference);
    Fill(reference, 0, true); Fill(warped, 2.3f, false);
    for (size_t i = 0; i < gradient->nvox; ++i) Data(gradient)[i] = Uniform(0, 1) < nans ? nan_ : Uniform(0, 1) < .1f ? 0 : Uniform(-40, 40);
    for (size_t i = 0; i < warped->nvox; ++i) if (Uniform(0, 1) < nans) Data(warped)[i] = nan_;
    std::vector<int> mask = MakeMask(reference->nvox, masked);
    NiftiImage voxelGradient[2] = { MakeField(reference), MakeField(reference) };
    double value[2];
    Both("similarity and its gradient", [&](int k) {
        // The intensities are scaled to the 64 + 4 bins, as reg_f3d does
        NiftiImage ref(reference), war(warped);
        for (auto *image : { &ref, &war }) for (size_t i = 0; i < (*image)->nvox; ++i) Data(*image)[i] = Data(*image)[i] / 900 * 67;
        reg_nmi nmi;
        nmi.SetTimePointWeight(0, 1);
        nmi.InitialiseMeasure(ref, war, mask.data(), war, gradient, voxelGradient[k], nullptr);
        value[k] = nmi.GetSimilarityMeasureValue();
        nmi.GetVoxelBasedSimilarityMeasureGradient(0);
    });
    CHECK(value[0] == value[1] && value[0] > 0);
    CHECK(Different(Data(voxelGradient[0]), Data(voxelGradient[1]), gradient->nvox) == 0);
    size_t used = 0;
    for (size_t i = 0; i < gradient->nvox; ++i) used += Data(voxelGradient[0])[i] != 0;
    CHECK(used > gradient->nvox / 20);

    NiftiImage grid = MakeGrid(reference, spacing, 0), nodes[2] = { NiftiImage(grid), NiftiImage(grid) };
    bool supported = true;
    Both("smoothing at the nodes", [&](int k) {
        const float mm[3] = { grid->dx, grid->dy, grid->dz };
        const bool fast = reg_spline_smoothAtNodes(nodes[k], voxelGradient[k], mm);
        if (k == 1) supported = fast; else CHECK(!fast);
        if (!fast) {                            // Compute::ConvolveImage
            ConvolutionWorkspace workspace;
            workspace.useFloatAccumulation = true;
            for (int axis = 0; axis < 3; ++axis) {
                const float sigma[3] = { mm[axis], mm[axis], mm[axis] };
                const bool axes[3] = { axis == 0, axis == 1, axis == 2 };
                workspace.densityValid = false;
                reg_tools_kernelConvolution(voxelGradient[k], sigma, ConvKernelType::Cubic, nullptr, nullptr, axes, &workspace);
            }
        }
        reg_voxelCentricToNodeCentric(nodes[k], voxelGradient[k], .9f, false, &reference->sto_ijk);
    });
#if USE_SSE
    CHECK(supported);
#endif
    CHECK(Different(Data(nodes[0]), Data(nodes[1]), grid->nvox) == 0);
}

/// The local correlation of reg_f3d and its gradient, for a series of evaluations like those of a registration: the optimised code keeps
/// what depends on the reference and on the mask only, and the voxels that the warped image has a value for change now and then.
/// side: the mask holds only voxels up to this column, and no row or slice near the border
static void CheckLnccSimilarity(const char *name, int nx, int ny, int nz, float voxel, float kernel, float masked, float nans, int side) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel), gradient = MakeField(reference);
    Fill(reference, 0, true);
    for (size_t i = 0; i < gradient->nvox; ++i) Data(gradient)[i] = Uniform(0, 1) < .1f ? 0 : Uniform(-40, 40);
    // A constant region: its standard deviation is 0 or a rounding error, so the correlation is not a number there
    for (int z = 0; z < nz / 3; ++z) for (int y = 0; y < ny / 2; ++y) std::fill_n(Data(reference) + (size_t(z) * ny + y) * nx, nx / 2, 5.f);
    std::vector<int> mask = MakeMask(reference->nvox, masked);
    if (side) for (size_t i = 0; i < mask.size(); ++i)
        if (int(i % nx) > side || i / nx % ny < 4 || int(i / nx % ny) > ny - 6 || i / nx / ny < 3 || int(i / nx / ny) > nz - 5) mask[i] = -1;
    NiftiImage warped[2] = { MakeImage(nx, ny, nz, voxel), MakeImage(nx, ny, nz, voxel) };      // what the measures look at
    NiftiImage voxelGradient[2] = { MakeField(reference), MakeField(reference) };
    NiftiImage ref[2] = { NiftiImage(reference), NiftiImage(reference) };                       // rescaled by the measure
    reg_lncc measure[2];
    for (int k = 0; k < 2; ++k) {
        Fill(warped[k], 2.3f, false);
        measure[k].SetTimePointWeight(0, .7);
        measure[k].SetKernelStandardDeviation(0, kernel);
        measure[k].InitialiseMeasure(ref[k], warped[k], mask.data(), warped[k], gradient, voxelGradient[k], nullptr);
    }
    for (int step = 0; step < 4; ++step) {
        NiftiImage next = MakeImage(nx, ny, nz, voxel);
        Fill(next, 2.3f - .4f * step, false);
        // Steps 0 and 1 lack the same voxels, step 2 others, step 3 has a value everywhere
        std::mt19937 missing(step < 2 ? 1 : step);
        for (size_t i = 0; i < next->nvox; ++i) {
            Data(next)[i] /= 900;
            if (step < 3 && std::uniform_real_distribution<float>(0, 1)(missing) < nans) Data(next)[i] = nan_;
        }
        double value[2];
        for (int k = 0; k < 2; ++k) std::copy_n(Data(next), next->nvox, Data(warped[k]));
        Both("LNCC", [&](int k) { value[k] = measure[k].GetSimilarityMeasureValue(); });
        CHECK(value[0] == value[1] && value[0] > 0);
        if (step == 1) continue;                    // as after a trial step that was not taken
        Both("LNCC gradient", [&](int k) { measure[k].GetVoxelBasedSimilarityMeasureGradient(0); });
        CHECK(Different(Data(voxelGradient[0]), Data(voxelGradient[1]), gradient->nvox) == 0);
        size_t used = 0;
        for (size_t i = 0; i < gradient->nvox; ++i) used += Data(voxelGradient[0])[i] != 0;
        CHECK(used > gradient->nvox / 30);
    }
}

/// The same for steps like those of a registration to an atlas without a face: the mask has the shape of a brain, and the warped image
/// has no values in front of and below a surface that moves a little from step to step, so few voxels of the mask change.
static void CheckLnccSteps(const char *name, int nx, int ny, int nz, float voxel, int steps) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel), gradient = MakeField(reference);
    Fill(reference, 0, true);
    for (size_t i = 0; i < gradient->nvox; ++i) Data(gradient)[i] = Uniform(-40, 40);
    std::vector<int> mask(reference->nvox, -1);
    for (int z = 0, i = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x, ++i) {
        const float u = (x + .5f) / nx - .5f, v = (y + .5f) / ny - .52f, w = (z + .5f) / nz - .55f;
        if (u * u / .17f + v * v / .2f + w * w / .17f < 1) mask[i] = i;
    }
    Data(reference)[(size_t(nz / 2) * ny + ny / 2) * nx + nx / 2] = nan_;       // the reference can lack values, too
    NiftiImage warped[2] = { MakeImage(nx, ny, nz, voxel), MakeImage(nx, ny, nz, voxel) };
    NiftiImage voxelGradient[2] = { MakeField(reference), MakeField(reference) };
    NiftiImage ref[2] = { NiftiImage(reference), NiftiImage(reference) };
    reg_lncc measure[2];
    for (int k = 0; k < 2; ++k) {
        Fill(warped[k], 2.3f, false);
        measure[k].SetTimePointWeight(0, 1);
        measure[k].SetKernelStandardDeviation(0, 5);
        measure[k].InitialiseMeasure(ref[k], warped[k], mask.data(), warped[k], gradient, voxelGradient[k], nullptr);
    }
    for (int step = 0; step < steps; ++step) {
        NiftiImage next = MakeImage(nx, ny, nz, voxel);
        Fill(next, 2.3f - .1f * step, false);
        for (int z = 0, i = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x, ++i) {
            Data(next)[i] /= 900;
            const float front = .85f * ny - .3f * z + 2 * std::sin(x * .2f) + (step == 2 ? 0 : .7f * step);     // steps 1 and 3 are far apart
            if (y > front) Data(next)[i] = nan_;
        }
        if (step == 4) Data(next)[(size_t(nz / 2) * ny + ny / 3) * nx + nx / 2] = INFINITY;     // for the original code
        double value[2];
        for (int k = 0; k < 2; ++k) std::copy_n(Data(next), next->nvox, Data(warped[k]));
        Both("LNCC", [&](int k) { value[k] = measure[k].GetSimilarityMeasureValue(); });
        CHECK(value[0] == value[1] && value[0] > 0);
        if (step % 3 == 1) continue;
        Both("LNCC gradient", [&](int k) { measure[k].GetVoxelBasedSimilarityMeasureGradient(0); });
        CHECK(Different(Data(voxelGradient[0]), Data(voxelGradient[1]), gradient->nvox) == 0);
    }
}

/// Local correlation distance of GIF::createDistanceLNCC(), for atlases one after the other: the class keeps what depends on the
/// target only. change: the region of interest differs from atlas to atlas
static void CheckLncc(const char *name, int nx, int ny, int nz, float voxel, float std, bool change) {
    if (bench) std::printf("%s\n", name);
    NiftiImage reference = MakeImage(nx, ny, nz, voxel);
    Fill(reference, 0, false);
    const size_t n = reference->nvox;
    gif_fusion::CpuLncc fast;
    std::vector<int> roi(n);
    for (int atlas = 0; atlas < 3; ++atlas) {
        NiftiImage input = MakeImage(nx, ny, nz, voxel);
        Fill(input, 1.3f * (atlas + 1), false);
        if (atlas == 0 || change)
            for (size_t i = 0; i < n; ++i) {            // an ellipsoid with holes
                const float x = (i % nx) / (.5f * nx) - 1, y = (i / nx % ny) / (.5f * ny) - 1, z = (i / nx / ny) / (.5f * nz) - 1;
                roi[i] = x * x + y * y + z * z < .8f && Uniform(0, 1) > .01f;
            }
        for (size_t i = 0; i < n; ++i) if (!roi[i]) Data(input)[i] = nan_;
        std::vector<float> result[2] = { std::vector<float>(n), std::vector<float>(n) };
        bool supported = false;
        Both("local correlation", [&](int k) {
            const float *ref = Data(reference), *in = Data(input);
            if (k == 1) { supported = fast.Compute(ref, in, roi.data(), nx, ny, nz, &reference->dx, std, result[1].data()); return; }
            NiftiImage image[5];
            for (auto& m : image) m = NiftiImage(reference, NiftiImage::Copy::ImageInfoAndAllocData);
            for (size_t i = 0; i < n; ++i) {
                Data(image[0])[i] = ref[i] * in[i];
                Data(image[1])[i] = ref[i]; Data(image[2])[i] = ref[i] * ref[i];
                Data(image[3])[i] = in[i]; Data(image[4])[i] = in[i] * in[i];
            }
            for (auto& m : image) GaussianSmoothing5D_nifti(m, roi.data(), std);
            const float *cov = Data(image[0]), *rm = Data(image[1]), *rs = Data(image[2]), *im = Data(image[3]), *is = Data(image[4]);
            for (size_t i = 0; i < n; ++i) {
                result[0][i] = nan_;
                if (!roi[i]) continue;
                const float refStd = rs[i] - rm[i] * rm[i], inStd = is[i] - im[i] * im[i];
                result[0][i] = 0;
                result[0][i] += 1.0f - (cov[i] - im[i] * rm[i]) / sqrtf(refStd * inStd);
            }
        });
        CHECK(supported);
        size_t different = 0, numbers = 0;              // the sign of NaN does not matter
        for (size_t i = 0; i < n; ++i) {
            const float a = result[0][i], b = result[1][i];
            different += a != a ? b == b : Different(&a, &b, 1);
            numbers += a == a;
        }
        CHECK(different == 0);
        CHECK(numbers > n / 5);
        // A target with NaN inside the region of interest is left to the original
        if (atlas == 2) {
            NiftiImage bad(reference);
            for (size_t i = 0; i < n; ++i) if (roi[i]) { Data(bad)[i] = nan_; break; }
            CHECK(!fast.Compute(Data(bad), Data(input), roi.data(), nx, ny, nz, &reference->dx, std, result[1].data()));
        }
    }
}

int main(int argc, char **argv) {
    bench = argc > 1 && !std::strcmp(argv[1], "bench");
    CheckBlockMatching("block matching", 64, 60, 56, 0, 0, false, 100);
    CheckBlockMatching("block matching, dark background", 64, 60, 56, 0, 0, true, 50);
    CheckBlockMatching("block matching, odd sizes", 45, 51, 38, 0, 0, false, 100);
    CheckBlockMatching("block matching, NaN and mask", 45, 51, 38, .02f, .05f, false, 100);
    CheckBlockMatching("block matching, many NaN", 40, 40, 40, .2f, .2f, false, 100);
    CheckBlockMatching("block matching, little contrast on a bright image", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool) { return 90000 + v / 50; });
    CheckBlockMatching("block matching, contrast near the precision", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool) { return 90000 + v / 5000; });
    CheckBlockMatching("block matching, tiny values", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool) { return v * 1e-12f; });
    CheckBlockMatching("block matching, huge values", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool) { return v * 1e8f; });
    CheckBlockMatching("block matching, a few outliers", 40, 44, 36, 0, 0, false, 100, [](float v, int x, int y, int z, bool) { return (x * 7 + y * 5 + z * 3) % 97 == 0 ? v * 1e4f : v; });
    CheckBlockMatching("block matching, waves: many displacements equally good", 40, 44, 36, 0, 0, false, 100, [](float, int x, int y, int z, bool) {
        return 100 + 10 * std::sin(x * float(M_PI)) + 40 * std::sin(x * float(M_PI) / 2 + y * float(M_PI) / 2) + z % 2; });
    CheckBlockMatching("block matching, ramp: all displacements nearly equal", 40, 44, 36, 0, 0, false, 100, [](float v, int x, int y, int z, bool warped) {
        return x * 3.f + y * 2.f + z + (warped ? v * 1e-5f : 0); });
    CheckBlockMatching("block matching, inverted contrast", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool warped) { return warped ? 1000 - v : v; });
    CheckBlockMatching("block matching, few grey levels", 40, 44, 36, 0, 0, false, 100, [](float v, int, int, int, bool) { return std::floor(v / 200); });
    // Images that end at the surface of a brain, as those of the atlases do, and the same with images that are hard to tell apart
    const auto brain = [](const int nx, const int ny, const int nz, const bool cutReference, const bool cutWarped, const std::function<float(float, int, int, int)>& value) {
        return [=](const float v, const int x, const int y, const int z, const bool warped) {
            const float shift = warped ? .8f : 0, a = (x + shift + .5f) / nx - .5f, b = (y + .5f) / ny - .5f, c = (z - shift + .5f) / nz - .5f;
            const bool outside = a * a + b * b + c * c > .16f + .01f * std::sin(x * .9f) * std::sin(y * .7f + z * .5f);
            return outside && (warped ? cutWarped : cutReference) ? nan_ : value ? value(v, x, y, z) : v;
        };
    };
    const std::mt19937 stream = rng;        // the tests below keep their random numbers: some need a grid that folds
    for (int cut = 1; cut < 4; ++cut) {
        const char *const names[] = { "", "block matching, brain only, reference", "block matching, brain only, warped image", "block matching, brain only, both" };
        const auto check = [&](const std::function<float(float, int, int, int)>& value) {
            CheckBlockMatching(names[cut], 48, 52, 45, 0, 0, false, 100, brain(48, 52, 45, cut & 1, cut & 2, value));
        };
        check(nullptr);
        check([](float v, int, int, int) { return 90000 + v / 50; });
        check([](float v, int, int, int) { return 90000 + v / 5000; });
        check([](float v, int, int, int) { return v * 1e-12f; });
        check([](float v, int, int, int) { return v * 1e5f; });
        check([](float v, int x, int y, int z) { return (x * 7 + y * 5 + z * 3) % 97 == 0 ? v * 1e4f : v; });
        check([](float v, int x, int y, int z) { return (x * 7 + y * 5 + z * 3) % 997 == 0 ? INFINITY : v; });
        check([](float v, int x, int y, int z) { return x * 3.f + y * 2.f + z + v * 1e-5f; });
        check([](float, int x, int y, int z) { return 100 + 40 * std::sin(x * float(M_PI) / 2 + y * float(M_PI) / 2) + z % 2; });
        check([](float v, int, int, int) { return std::floor(v / 200); });
        check([](float v, int x, int, int) { return x % 9 < 6 ? 5.f : v; });          // flat parts
        if (bench) CheckBlockMatching(names[cut], 176, 240, 256, 0, 0, false, 50, brain(176, 240, 256, cut & 1, cut & 2, nullptr));
    }
    rng = stream;
    if (bench) CheckBlockMatching("block matching, T1 size", 176, 240, 256, 0, 0, true, 50);
    // Grids of exactly five voxels use a table; 1.1 mm voxels and other spacings do not
    CheckWarp("spline and warp, 5 voxels", 47, 52, 39, 1, 5, 1, 0, 0);
    CheckWarp("spline and warp, mask and NaN", 47, 52, 39, 1, 5, 2, .3f, .01f);
    CheckWarp("spline and warp, 1.1 mm voxels", 33, 40, 29, 1.1f, 5, 1, .1f, 0);
    CheckWarp("spline and warp, 2.5 voxels", 33, 40, 29, 2, 2.5f, 1, 0, 0);
    CheckWarp("spline and warp, much outside the image", 47, 52, 39, 1, 5, 60, .2f, .002f);
    CheckWarpBorder("warp, border of the image", 47, 52, 39);
    CheckWarpBorder("warp, border of a small image", 9, 8, 7);
    CheckRegion("region of interest", 47, 52, 39);
    CheckFolding("folding: none", 47, 52, 39, 1, 5, .3f, 0);
    CheckFolding("folding: a few voxels", 47, 52, 39, 1, 5, 5.5f, 1);
    CheckFolding("folding: many, 1.1 mm voxels", 40, 37, 33, 1.1f, 5, 7.5f, 2);
    CheckFolding("folding: more than can be removed", 40, 37, 33, 1, 5, 7, 3, 3);
    CheckFolding("folding: 2.5 voxels", 40, 37, 33, 2, 2.5f, 5.5f, 1);
    CheckPenalties("penalty terms", 47, 52, 39, 1, 5, 1, false);
    CheckPenalties("penalty terms, folded nodes", 47, 52, 39, 1, 5, 14, true);
    CheckPenalties("penalty terms, 2.5 voxels", 43, 40, 29, 2, 2.5f, 1, false);
    CheckPenalties("penalty terms, short rows", 22, 40, 29, 1, 5, 1, false);
    CheckNmiGradient("similarity gradient", 47, 52, 39, 1, 5, 0, 0);
    CheckNmiGradient("similarity gradient, mask and NaN", 47, 52, 39, 1.1f, 5, .3f, .02f);
    CheckNmiGradient("similarity gradient, 2.5 voxels", 33, 40, 29, 2, 2.5f, 0, 0);
    CheckLnccSimilarity("LNCC as similarity", 47, 52, 39, 1, 5, 0, 0, 0);
    CheckLnccSimilarity("LNCC as similarity, mask and NaN", 45, 51, 38, 2, 5, .3f, .02f, 0);
    CheckLnccSimilarity("LNCC as similarity, small region", 48, 40, 33, 1.1f, 5, .1f, .01f, 27);
    CheckLnccSimilarity("LNCC as similarity, 4 mm voxels", 41, 36, 40, 4, 5, 0, .1f, 0);
    CheckLnccSimilarity("LNCC as similarity, kernel in voxels, larger than the image", 21, 30, 17, 1, -8, 0, .01f, 0);
    CheckLnccSteps("LNCC as similarity, steps of a registration", 50, 61, 57, 2, 8);
    CheckLnccSteps("LNCC as similarity, steps of a registration, 4 mm voxels", 43, 60, 63, 4, 6);
    CheckLncc("local correlation", 47, 52, 39, 1, -2.5f, false);
    CheckLncc("local correlation, 1.1 mm voxels, new region every time", 41, 33, 38, 1.1f, -5, true);
    CheckLncc("local correlation, kernel larger than the image", 9, 30, 11, 1, 4, false);
    if (bench) {
        CheckLncc("local correlation, T1 size", 176, 240, 256, 1, -2.5f, false);
        CheckWarp("spline and warp, T1 size", 176, 240, 256, 1, 5, 1, 0, 0);
        CheckRegion("region of interest, T1 size", 176, 240, 256);
        CheckFolding("folding, T1 size", 176, 240, 256, 1, 5, 5, 1);
        CheckPenalties("penalty terms, T1 size", 176, 240, 256, 1, 5, 1, false);
        CheckLnccSteps("LNCC as similarity, steps of a registration, size in GIF", 88, 128, 128, 2, 4);
        CheckLnccSimilarity("LNCC as similarity, T1 size", 176, 240, 256, 1, 5, .5f, .001f, 0);
        CheckNmiGradient("similarity gradient, T1 size", 176, 240, 256, 1, 5, 0, 0);
    }
    if (failures) { std::printf("%d checks FAILED\n", failures); return 1; }
    std::puts("test_cpureg: all tests passed");
    return 0;
}
