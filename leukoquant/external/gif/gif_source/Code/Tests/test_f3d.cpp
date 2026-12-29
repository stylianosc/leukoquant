// Whole registrations with the settings of GIF, once with the optimised code of NiftyReg and once with its original code. The
// transformation must be the same bit for bit: the affine matrix of reg_aladin and the control points of reg_f3d, with NMI and with
// LNCC as the similarity, for images with and without voxels that have no value (NaN), and on voxels of 1 mm and of another size.
// Usage: test_f3d [bench] [file]    bench: larger images, and the time of each registration
//   file: all transformations are written to it, to compare two builds. The program can also be built with a NiftyReg without
//   optimised code, the unmodified one, which gives the file to compare with.
#if __has_include("CpuOptimised.h")
#include "CpuOptimised.h"
#else
namespace NiftyReg::Cpu { static void SetOptimised(bool) {} }
#endif
#include "_reg_aladin_sym.h"
#include "_reg_f3d.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d (%s): %s\n", __LINE__, name, #cond); ++failures; } } while (0)

// A smooth object with detail on several scales in a background of low values. `bend` deforms it. withoutBackground: the voxels
// far from the object have no value, as in atlases whose skull was removed.
static NiftiImage MakeImage(const int n, const float bend, const float voxel, const bool withoutBackground) {
    const int dims[8] = { 3, n, n + 8, n - 8, 1, 1, 1, 1 };
    nifti_image *im = nifti_make_new_nim(dims, NIFTI_TYPE_FLOAT32, 1);
    im->scl_slope = 1; im->qform_code = im->sform_code = 1; im->qfac = 1;
    im->dx = im->dy = im->dz = im->pixdim[1] = im->pixdim[2] = im->pixdim[3] = voxel;
    im->qoffset_x = im->qoffset_y = im->qoffset_z = -n * voxel / 2;
    im->qto_xyz = im->sto_xyz = nifti_quatern_to_mat44(0, 0, 0, im->qoffset_x, im->qoffset_y, im->qoffset_z, voxel, voxel, voxel, 1);
    im->qto_ijk = im->sto_ijk = nifti_mat44_inverse(im->qto_xyz);
    im->nt = im->nu = im->nv = im->nw = im->dim[4] = im->dim[5] = im->dim[6] = im->dim[7] = 1;     // as in an image read from a file
    float *d = static_cast<float*>(im->data);
    for (int z = 0; z < im->nz; ++z) for (int y = 0; y < im->ny; ++y) for (int x = 0; x < im->nx; ++x) {
        const float u = (x - im->nx / 2.f) / n + bend * std::sin(22.f * y / n), v = (y - im->ny / 2.f) / n + bend * std::cos(19.f * z / n),
                    w = (z - im->nz / 2.f) / n + 0.7f * bend * std::sin(17.f * x / n);
        const float r = std::sqrt(u * u + 1.3f * v * v + 1.6f * w * w);
        *d++ = r > 0.45f && withoutBackground ? NAN : r > 0.42f ? 3.f + std::sin(40 * u)
             : 400.f + 250.f * std::sin(23 * u) * std::cos(19 * v) + 180.f * std::sin(31 * w + 5 * u);
    }
    return NiftiImage(im, NiftiImage::Copy::Acquire);
}

// GIF::RegisterSubjectAffine
static mat44 Affine(const NiftiImage& reference, const NiftiImage& floating, const NiftiImage& mask) {
    reg_aladin_sym<float> aladin;
    aladin.SetInputReference(reference);
    aladin.SetInputFloating(floating);
    aladin.SetInputMask(mask);
    aladin.SetLevelsToPerform(2);
    aladin.SetPerformAffine(1);
    aladin.SetBlockStepSize(1);
    aladin.SetVerbose(false);
    aladin.Run();
    return *aladin.GetTransformationMatrix();
}

// GIF::RegisterSubjectNRR, with fewer iterations
static NiftiImage NonLinear(const NiftiImage& reference, const NiftiImage& floating, const NiftiImage& mask, const mat44& affine, const bool nmi) {
    reg_f3d<float> f3d(1, 1);
    f3d.SetReferenceImage(reference);
    f3d.SetFloatingImage(floating);
    f3d.SetReferenceMask(mask);
    f3d.DoNotPrintOutInformation();
    f3d.SetAffineTransformation(affine);
    f3d.SetJacobianLogWeight(0.0001f);
    f3d.SetBendingEnergyWeight(0.005f);
    f3d.SetMaximalIterationNumber(40);
    f3d.SetLevelNumber(4);
    f3d.SetLevelToPerform(3);
    f3d.SetSpacing(0, -5.f);
    if (!nmi) f3d.UseLNCC(0, 5.f);
    f3d.UseLinearInterpolation();
    f3d.Run();
    return NiftiImage(f3d.GetControlPointPositionImage(), NiftiImage::Copy::Image);
}

static bool bench = false;
static FILE *results = nullptr;

template<class Function>
static auto Timed(const char *name, const bool optimised, Function function) {
    NiftyReg::Cpu::SetOptimised(optimised);
    const auto start = std::chrono::steady_clock::now();
    auto result = function();
    if (bench) std::printf("  %-28s %-10s %8.2f s\n", name, optimised ? "optimised" : "original", std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    NiftyReg::Cpu::SetOptimised(true);
    return result;
}

static void Check(const char *name, const int size, const float voxel, const bool withoutBackground) {
    std::printf("%s\n", name);
    const NiftiImage reference = MakeImage(size, 0, voxel, false), floating = MakeImage(size, 0.03f, voxel, withoutBackground);
    NiftiImage mask(reference, NiftiImage::Copy::Image);
    float *m = static_cast<float*>(mask->data);
    for (size_t i = 0; i < mask->nvox; ++i) m[i] = i % size > 5;

    const mat44 affine = Timed("affine", true, [&] { return Affine(reference, floating, mask); });
    const mat44 original = Timed("affine", false, [&] { return Affine(reference, floating, mask); });
    CHECK(!std::memcmp(&affine, &original, sizeof(mat44)));
    if (results) std::fwrite(&affine, sizeof(mat44), 1, results);

    for (const bool nmi : { false, true }) {
        const char *similarity = nmi ? "non-linear, NMI" : "non-linear, LNCC";
        const auto run = [&] { return NonLinear(reference, floating, mask, affine, nmi); };
        const NiftiImage grid = Timed(similarity, true, run), originalGrid = Timed(similarity, false, run), again = run();
        CHECK(grid->nvox == originalGrid->nvox && !std::memcmp(grid->data, originalGrid->data, grid->nvox * sizeof(float)));
        CHECK(!std::memcmp(grid->data, again->data, grid->nvox * sizeof(float)));       // the same when repeated
        if (results) std::fwrite(grid->data, sizeof(float), grid->nvox, results);
        // It has to have done something: the control points are not where the affine transformation puts them
        CHECK(std::abs(grid->dx - 10 * voxel) < 1e-3);
        double moved = 0;
        const size_t nodes = size_t(grid->nx) * grid->ny * grid->nz;
        const mat44 toWorld = affine * grid->sto_xyz;
        size_t i = 0;
        for (int z = 0; z < grid->nz; ++z) for (int y = 0; y < grid->ny; ++y) for (int x = 0; x < grid->nx; ++x, ++i)
            for (int c = 0; c < 3; ++c) {
                const float position = static_cast<const float*>(grid->data)[c * nodes + i];
                CHECK(std::isfinite(position));
                moved = std::max(moved, std::abs(position - (double(toWorld.m[c][0]) * x + toWorld.m[c][1] * y + toWorld.m[c][2] * z + toWorld.m[c][3])));
            }
        std::printf("  %s: control points moved by up to %.2f mm\n", similarity, moved);
        CHECK(moved > 0.2);
    }
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; ++i)
        if (!std::strcmp(argv[i], "bench")) bench = true;
        else if (!(results = std::fopen(argv[i], "wb"))) { std::printf("cannot write %s\n", argv[i]); return 1; }
    const int size = bench ? 176 : 72;
    Check("voxels of 1 mm", size, 1, false);
    Check("voxels of 1 mm, no value outside the object", size, 1, true);
    if (!bench) Check("voxels of 1.2 mm", size, 1.2f, false);
    if (results) std::fclose(results);
    std::printf(failures ? "test_f3d: %d FAILED\n" : "test_f3d: all passed\n", failures);
    return failures != 0;
}
