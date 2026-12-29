// HalvedImages (the images shared by all registrations of a run) against the pyramids that reg_aladin and reg_f3d make
// themselves: every level bit for bit, headers included, for even, odd and small sizes, NaN voxels, oblique orientations
// and a qform that does not match the image size.
#include "HalvedImages.h"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <random>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)

static std::mt19937 rng(20261222);

static NiftiImage MakeImage(int nx, int ny, int nz, float spacing, bool oblique, int nans) {
    const int dims[8] = { 3, nx, ny, nz, 1, 1, 1, 1 };
    nifti_image *n = nifti_make_new_nim(dims, NIFTI_TYPE_FLOAT32, 1);
    nifti_update_dims_from_array(n);
    n->dx = n->dy = n->dz = n->pixdim[1] = n->pixdim[2] = n->pixdim[3] = spacing;
    n->scl_slope = 1;
    n->qform_code = n->sform_code = 1;
    n->qfac = oblique ? -1 : 1;
    if (oblique) { n->quatern_b = 0.11f; n->quatern_c = -0.31f; n->quatern_d = 0.52f; }
    n->qoffset_x = -91.3f; n->qoffset_y = 120.7f; n->qoffset_z = -75.9f;
    n->qto_xyz = nifti_quatern_to_mat44(n->quatern_b, n->quatern_c, n->quatern_d, n->qoffset_x, n->qoffset_y, n->qoffset_z, n->dx, n->dy, n->dz, n->qfac);
    n->qto_ijk = nifti_mat44_inverse(n->qto_xyz);
    n->sto_xyz = n->qto_xyz; n->sto_ijk = n->qto_ijk;
    float *d = static_cast<float*>(n->data);
    for (size_t i = 0; i < n->nvox; ++i) d[i] = std::uniform_real_distribution<float>(-50, 1200)(rng);
    for (int i = 0; i < nans; ++i) d[rng() % n->nvox] = std::numeric_limits<float>::quiet_NaN();
    if (nans) for (size_t i = 0; i < n->nvox / 5; ++i) d[i] = std::numeric_limits<float>::quiet_NaN();     // empty slices
    return NiftiImage(n, NiftiImage::Copy::Acquire);
}

static void CheckSame(const NiftiImage& a, const NiftiImage& b) {
    CHECK(a->nvox == b->nvox && a->nx == b->nx && a->ny == b->ny && a->nz == b->nz && a->datatype == b->datatype);
    CHECK(!memcmp(a->dim, b->dim, sizeof(a->dim)) && !memcmp(a->pixdim, b->pixdim, sizeof(a->pixdim)));
    CHECK(a->dx == b->dx && a->dy == b->dy && a->dz == b->dz && a->scl_slope == b->scl_slope && a->scl_inter == b->scl_inter);
    CHECK(!memcmp(&a->qto_xyz, &b->qto_xyz, sizeof(mat44)) && !memcmp(&a->qto_ijk, &b->qto_ijk, sizeof(mat44)));
    CHECK(!memcmp(&a->sto_xyz, &b->sto_xyz, sizeof(mat44)) && !memcmp(&a->sto_ijk, &b->sto_ijk, sizeof(mat44)));
    const float *x = static_cast<const float*>(a->data), *y = static_cast<const float*>(b->data);
    size_t different = 0;
    for (size_t i = 0; i < a->nvox && a->nvox == b->nvox; ++i) different += !(x[i] == y[i] || (x[i] != x[i] && y[i] != y[i]));
    CHECK(different == 0);
}

static double Seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// The level counts of the affine (3 levels, 2 performed) and the non-linear registration (4 levels, 3 performed).
static void CheckPyramids(const NiftiImage& image, const char *name) {
    double start = Seconds();
    const auto halved = HalvedImages::OfImage(image, 3);
    const double shared = Seconds() - start;
    NiftiImage mask(image);
    float *m = static_cast<float*>(mask->data);
    for (size_t i = 0; i < mask->nvox; ++i) m[i] = rng() % 3 > 0;
    const auto halvedMask = HalvedImages::OfMask<float>(mask, 3);
    for (unsigned levels = 3; levels <= 4; ++levels) {
        std::vector<NiftiImage> expected(levels - 1), got(levels - 1);
        start = Seconds();
        reg_createImagePyramid<float>(image, expected, levels, levels - 1);
        const double original = Seconds() - start;
        halved->CopyImages(got, levels, levels - 1);
        std::vector<std::unique_ptr<int[]>> expectedMask(levels - 1), gotMask(levels - 1);
        reg_createMaskPyramid<float>(mask, expectedMask, levels, levels - 1);
        halvedMask->CopyMasks(gotMask, levels, levels - 1);
        for (unsigned l = 0; l < levels - 1; ++l) {
            CheckSame(expected[l], got[l]);
            CHECK(!memcmp(expectedMask[l].get(), gotMask[l].get(), expected[l].nVoxelsPerVolume() * sizeof(int)));
        }
        if (levels == 4) std::printf("%s: original %.3f s, shared %.3f s\n", name, original, shared);
    }
}

// A 3D image whose header says 0 volumes instead of 1 (nifti_make_new_nim() writes that) must be halved the same way, whatever
// the heap holds: reg_downsampleImage() used to read the smoothing width from beyond the end of an empty array.
static void CheckNoTimePoint() {
    NiftiImage one = MakeImage(80, 90, 70, 1.f, false, 0);
    one->nt = one->nu = one->dim[4] = one->dim[5] = 1;
    for (const float junk : { -3.f, 0.4f, 2.f }) {
        bool axes[8] = { false, true, true, true, false, false, false, false };
        NiftiImage expected(one), got(one);
        got->nt = got->nu = got->dim[4] = got->dim[5] = 0;
        // Leave freed blocks full of a plausible width where a small allocation will land
        std::vector<std::unique_ptr<float[]>> blocks(64);
        for (auto& block : blocks) { block.reset(new float[4]); std::fill_n(block.get(), 4, junk); }
        volatile float used = blocks.back()[3]; (void)used;     // keeps the compiler from dropping the writes
        blocks.clear();
        reg_downsampleImage<float>(got, 1, axes);
        reg_downsampleImage<float>(expected, 1, axes);
        CHECK(got->nvox == expected->nvox && !memcmp(got->data, expected->data, expected->nvox * sizeof(float)));
    }
}

int main() {
    CheckNoTimePoint();
    CheckPyramids(MakeImage(256, 256, 170, 1.f, false, 0), "even");
    CheckPyramids(MakeImage(181, 217, 143, 1.05f, true, 0), "odd, oblique");
    CheckPyramids(MakeImage(131, 97, 64, 1.2f, true, 500), "NaN");
    CheckPyramids(MakeImage(150, 70, 33, 0.9f, false, 50), "axes that are not halved");
    NiftiImage wrong = MakeImage(90, 100, 110, 1.f, false, 0);
    wrong->qto_ijk.m[0][3] += 7;    // the kept voxels are not every second one: must take the original path
    CheckPyramids(wrong, "qform that does not fit");
    std::printf(failures ? "test_halved: %d FAILED\n" : "test_halved: all passed\n", failures);
    return failures != 0;
}
