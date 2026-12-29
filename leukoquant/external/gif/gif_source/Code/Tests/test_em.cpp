// The tissue segmentation (seg_EM of NiftySeg) with the functions of _seg_EM_optimised.cpp against the original ones: the
// probabilities and the bias corrected image must be identical to the last bit. Options as in GIF.
// Also: voxels without a value (NaN, infinite) must not change the segmentation of the others.
#include "_seg_EM.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <random>
#include <vector>

using Image = std::unique_ptr<nifti_image, decltype(&nifti_image_free)>;
static int failures = 0;
#define CHECK(condition) do { if (!(condition)) { ++failures; std::printf("FAIL line %d: %s\n", __LINE__, #condition); } } while (0)

static Image MakeImage(const int nx, const int ny, const int nz, const int nt) {
    const int dims[8] = { nt > 1 ? 4 : 3, nx, ny, nz, nt, 1, 1, 1 };
    Image image(nifti_make_new_nim(dims, NIFTI_TYPE_FLOAT32, 1), nifti_image_free);
    image->nt = nt; image->nu = 1; image->scl_slope = 1;
    return image;
}

struct Result { std::vector<float> probabilities, corrected; double seconds; };

/// The hole: a cube of 3 x 3 x 3 voxels off the centre
static bool InHole(const size_t i, const int nx, const int ny, const int nz) {
    return std::abs(int(i % nx) - nx / 2) < 2 && std::abs(int(i / nx % ny) - ny / 3) < 2 && std::abs(int(i / nx / ny) - nz / 2) < 2;
}

/// A head of nested shells. `hard`: with a NaN in the image, an empty class and voxels without any prior. `hole`: value of the
/// voxels of the hole, nullptr for none.
static Result Segment(const bool optimised, const int nx, const int ny, const int nz, const int classes, const bool hard, const float *hole = nullptr) {
    std::mt19937 rng(1);
    std::normal_distribution<float> noise(0, 12);
    Image image = MakeImage(nx, ny, nz, 1), mask = MakeImage(nx, ny, nz, 1), prior = MakeImage(nx, ny, nz, classes);
    float *t = static_cast<float*>(image->data), *m = static_cast<float*>(mask->data), *p = static_cast<float*>(prior->data);
    const size_t count = size_t(nx) * ny * nz;
    for (size_t i = 0; i < count; ++i) {
        const float x = 2.f * (i % nx) / nx - 1, y = 2.f * (i / nx % ny) / ny - 1, z = 2.f * (i / nx / ny) / nz - 1;
        const float r = 1.2f * std::sqrt(x * x + y * y + z * z);
        const int c = std::max(0, std::min(classes - 1, int(r * (classes - 2) + 0.7f * std::sin(9 * x) * std::cos(8 * y) + 0.5f * std::sin(10 * z) + 1)));
        t[i] = std::max(0.f, (60 + 50 * (c * 5 % classes)) * (1 + 0.2f * x + 0.1f * z) + noise(rng));
        m[i] = r < 1;
        for (int k = 0; k < classes; ++k) p[i + k * count] = k == c ? 0.7f : std::abs(k - c) == 1 ? 0.15f : k == 0 ? 0.01f : 0;
        if (hard) {
            p[i + (classes - 1) * count] = 0;
            if (i % 5003 == 0) for (int k = 0; k < classes; ++k) p[i + k * count] = 0;
        }
    }
    if (hard) t[count / 2 + nx / 2] = std::numeric_limits<float>::quiet_NaN();
    if (hole) for (size_t i = 0; i < count; ++i) if (InHole(i, nx, ny, nz)) t[i] = *hole;
    seg_EM em(classes, 1, 1);
    em.SetOptimised(optimised);
    em.SetInputImage(image.get()); em.SetMaskImage(mask.get()); em.SetPriorImage(prior.get());
    em.SetVerbose(0);
    char name[] = "test.nii";
    em.SetFilenameOut(name);
    em.SetMaximalIterationNumber(30); em.SetMinIterationNumber(6);     // enough for the bias field, which starts late
    em.SetBiasField(4, 0.1f);
    em.SetMRF(0.15f);
    const auto start = std::chrono::steady_clock::now();
    em.Run_EM();
    const Image probabilities(em.GetResult(), nifti_image_free), corrected(em.GetBiasCorrected(name), nifti_image_free);
    Result result;
    result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto values = [](const Image& im) { const float *d = static_cast<const float*>(im->data); return std::vector<float>(d, d + im->nvox); };
    result.probabilities = values(probabilities);
    result.corrected = values(corrected);
    return result;
}

/// The same to the last bit; NaN is the same whatever its bits
static size_t Different(const std::vector<float>& a, const std::vector<float>& b) {
    size_t different = a.size() != b.size();
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) different += std::memcmp(&a[i], &b[i], 4) && !(a[i] != a[i] && b[i] != b[i]);
    return different;
}

/// One hole of 27 voxels must leave the rest of the image as it is, up to what 27 voxels weigh. (One NaN used to switch off the
/// correction of the bias field in the whole image, and with it to change the segmentation everywhere.)
static void CheckHole(const bool optimised, const float value) {
    const int nx = 61, ny = 50, nz = 43, classes = 7;
    const Result whole = Segment(optimised, nx, ny, nz, classes, false), hole = Segment(optimised, nx, ny, nz, classes, false, &value);
    const size_t count = size_t(nx) * ny * nz;
    double change = 0, corrected = 0;
    size_t voxels = 0;
    for (size_t i = 0; i < count; ++i) {
        float sum = 0, largest = 0;
        for (int k = 0; k < classes; ++k) {
            const float p = hole.probabilities[i + k * count];
            sum += p;
            largest = std::max(largest, std::abs(p - whole.probabilities[i + k * count]));
        }
        if (InHole(i, nx, ny, nz)) { CHECK(sum == 0); CHECK(!std::isfinite(hole.corrected[i])); continue; }      // no value, no tissue
        CHECK(std::isfinite(sum) && std::isfinite(hole.corrected[i]));
        change += largest;
        corrected += std::abs(hole.corrected[i] - whole.corrected[i]);
        ++voxels;
    }
    std::printf("hole of %g, %s: probabilities change by %.6f and intensities by %.4f on average\n", value, optimised ? "optimised" : "original",
                change / voxels, corrected / voxels);
    CHECK(change / voxels < 0.001 && corrected / voxels < 0.1);
}

int main() {
    for (const bool optimised : { false, true })
        for (const float value : { std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity() }) CheckHole(optimised, value);
    const struct { int nx, ny, nz, classes; bool hard; } cases[] = { { 176, 240, 160, 9, false }, { 61, 50, 43, 7, false }, { 61, 50, 43, 5, true } };
    for (const auto& c : cases) {
        const Result original = Segment(false, c.nx, c.ny, c.nz, c.classes, c.hard), optimised = Segment(true, c.nx, c.ny, c.nz, c.classes, c.hard);
        const size_t probabilities = Different(original.probabilities, optimised.probabilities), corrected = Different(original.corrected, optimised.corrected);
        std::printf("%d x %d x %d, %d classes%s: %zu probabilities and %zu intensities differ; original %.2f s, optimised %.2f s\n", c.nx, c.ny, c.nz,
                    c.classes, c.hard ? ", hard" : "", probabilities, corrected, original.seconds, optimised.seconds);
        CHECK(probabilities == 0 && corrected == 0);
        // The comparison is of something: more than one class is found
        CHECK(std::count_if(optimised.probabilities.begin(), optimised.probabilities.end(), [](float v) { return v > 0.1f && v < 0.9f; }) > 100);
    }
    if (failures) std::printf("test_em: %d FAILED\n", failures); else std::printf("test_em: all passed\n");
    return failures != 0;
}
