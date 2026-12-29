// Tests of mapImage::getPairs(): the loops of the segmentation step visit only the pairs it returns, where they used to
// call getValue() for all 255 labels. The two are the same if getPairs() returns exactly the labels whose value is not 0,
// with that value, in ascending order (sums in single precision depend on the order).
#include "_seg_GIF.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <random>

static int failures = 0;
#define CHECK(cond) do { if (!(cond)) { std::printf("FAIL line %d: %s\n", __LINE__, #cond); ++failures; } } while (0)

// Compares the pairs of every voxel with getValue(); also the running sum over all labels, as the loops compute it.
static void CheckAgainstGetValue(mapImage &image, const std::vector<int> &mask) {
    unsigned char labels[256];
    float values[256];
    for (int voxel = 0; voxel < (int)mask.size(); ++voxel) {
        const int present = image.getPairs(voxel, labels, values);
        if (mask[voxel] <= 0) {
            CHECK(present == 0);
            CHECK(std::isnan(image.getValue(voxel, 0)));
            continue;
        }
        int k = 0;
        float sumOverAll = 0, sumOverPresent = 0;
        for (int label = 0; label < 256; ++label) {
            const float value = image.getValue(voxel, label);
            sumOverAll += value;
            if (value == 0) continue;
            CHECK(k < present && labels[k] == label && values[k] == value);
            ++k;
        }
        CHECK(k == present);
        for (int j = 0; j < present; ++j) sumOverPresent += values[j];
        CHECK(sumOverAll == sumOverPresent);
    }
}

// The mask of the tissue segmentation, for the tissue classes of the atlas (labels.xml): 0 background, 1 CSF, 2 grey matter,
// 3 white matter, 4 deep grey matter, 5 brain stem, 6 to 8 outside the brain.
static void CheckSegmentationMask() {
    CHECK(!gif_fusion::InSegmentationMask(0, true));
    for (int tissue = 1; tissue <= 8; ++tissue) CHECK(gif_fusion::InSegmentationMask(tissue, true));
    // -segmask 0: the original rule
    for (int tissue = 0; tissue <= 8; ++tissue) CHECK(gif_fusion::InSegmentationMask(tissue, false) == (tissue > 4));
}

// Voxels of the scan without a value leave the mask, whatever kind of "no value" it is and in whichever image of the scan.
static void CheckMissingVoxels() {
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    std::vector<float> scan = { 1, nan, 3, 0, -inf, 6,   1, 2, 3, inf, 5, 6 };      // two images of six voxels
    std::vector<int> mask = { 1, 1, 1, 1, 1, 0 };
    CHECK(gif_fusion::LeaveOutMissing(scan.data(), 6, 2, mask.data()) == 3);
    CHECK((mask == std::vector<int>{ 1, 0, 1, 0, 0, 0 }));
    // Infinite values become NaN, which NiftyReg takes for a missing value; all others stay
    for (int i : { 1, 4, 9 }) CHECK(std::isnan(scan[i]));
    CHECK(scan[0] == 1 && scan[2] == 3 && scan[3] == 0 && scan[5] == 6 && scan[7] == 2 && scan[10] == 5);

    // Nothing missing: nothing changes, 0 is a value like any other
    std::vector<float> whole = { 0, -1, 2 };
    std::vector<int> all = { 1, 1, 0 };
    CHECK(gif_fusion::LeaveOutMissing(whole.data(), 3, 1, all.data()) == 0);
    CHECK((whole == std::vector<float>{ 0, -1, 2 } && all == std::vector<int>{ 1, 1, 0 }));
}

// The masks TIV and Brain, with the whole list of labels and tissues of our labels.xml (names shortened where they do not matter).
static void CheckMasksOfLabels() {
    using Names = std::map<int, std::string>;
    using Tissues = std::vector<std::vector<int>>;
    const Names tissues = { { 0, "Non-Brain Outer Tissue" }, { 1, "Cerebral Spinal Fluid" }, { 2, "Grey Matter" }, { 3, "White Matter" },
        { 4, "Deep Grey Matter" }, { 5, "Brain Stem and Pons" }, { 6, "Non-brain low" }, { 7, "Non-brain med" }, { 8, "Non-brain hight" } };
    Tissues ofLabel(255);
    ofLabel[0] = { 0 }; ofLabel[1] = { 6 }; ofLabel[2] = { 7 }; ofLabel[3] = { 8 };
    for (int l : { 4, 5, 12, 16, 43, 44, 47, 50, 51, 52, 53 }) ofLabel[l] = { 1 };
    for (int l : { 24, 31, 37, 38, 56, 57, 58, 59, 60, 61 }) ofLabel[l] = { 3, 4 };
    for (int l : { 32, 33, 48, 49 }) ofLabel[l] = { 2, 4 };
    for (int l : { 35, 36 }) ofLabel[l] = { 5 };
    for (int l : { 62, 63 }) ofLabel[l] = { 3, 4, 5 };
    for (int l : { 54, 55, 64, 65, 66, 67, 70, 76, 77, 96, 97 }) ofLabel[l] = { 4 };
    for (int l : { 41, 42, 81, 82, 83, 84, 85, 86, 87, 89, 90, 91, 92, 93, 94 }) ofLabel[l] = { 3 };
    for (int l : { 39, 40, 72, 73, 74 }) ofLabel[l] = { 2 };
    for (int l = 101; l <= 208; ++l) ofLabel[l] = { 2 };
    Names labels;
    for (int l = 0; l < 255; ++l) if (!ofLabel[l].empty()) labels[l] = "Label " + std::to_string(l);
    labels[1] = "NonBrain Low"; labels[2] = "NonBrain Mid"; labels[3] = "NonBrain High"; labels[4] = "Non-ventricular CSF";

    // TIV exactly the labels from 4, Brain exactly those from 5, and no label that the atlas does not have
    const auto masks = gif_fusion::MasksOfLabels(ofLabel, tissues, labels);
    CHECK(masks.size() == 256);
    for (int l = 0; l < 256; ++l) {
        const bool known = l < 255 && !ofLabel[l].empty();
        CHECK(masks[l].tiv == (known && l >= 4));
        CHECK(masks[l].brain == (known && l >= 5));
    }

    // The names decide, not the numbers, in upper or lower case; a label with one tissue of the brain belongs to the masks
    const auto other = gif_fusion::MasksOfLabels({ { 0 }, { 2 }, { 1 }, { 7 }, { 6, 2 } }, tissues,
                                                 { { 1, "Cortex" }, { 2, "non-ventricular csf" }, { 3, "Skull" }, { 4, "Edge" } });
    CHECK(other[1].tiv && other[1].brain && other[2].tiv && !other[2].brain && !other[3].tiv && !other[3].brain && other[4].brain);
    // Label 0 is the background, whatever the atlas says about it
    Tissues background(ofLabel); background[0] = { 2 };
    CHECK(!gif_fusion::MasksOfLabels(background, tissues, labels)[0].tiv);

    // An atlas whose names do not settle the masks is an error
    const auto fails = [](const Tissues& t, const Names& tissueNames, const Names& labelNames) {
        try { gif_fusion::MasksOfLabels(t, tissueNames, labelNames); } catch (const std::runtime_error&) { return true; }
        return false;
    };
    CHECK(!fails(ofLabel, tissues, labels));
    CHECK(fails(ofLabel, {}, labels));
    CHECK(fails(ofLabel, tissues, {}));
    CHECK(fails({}, tissues, labels));
    Names oneMissing(tissues); oneMissing.erase(7);
    CHECK(fails(ofLabel, oneMissing, labels));
    CHECK(fails({ { 0 }, { 6 }, { 1 } }, tissues, { { 2, "Non-ventricular CSF" } }));     // no brain

    // -tivmask 0: the rule of upstream
    const auto upstream = gif_fusion::MasksOfLabelsUpstream();
    CHECK(upstream.size() == 256);
    for (int l = 0; l < 256; ++l) CHECK(upstream[l].tiv == (l >= 1) && upstream[l].brain == (l >= 2));
}

int main() {
    CheckSegmentationMask();
    CheckMissingVoxels();
    CheckMasksOfLabels();
    std::mt19937 rng(20261221);
    const int voxels = 3000;
    std::vector<int> mask(voxels);
    for (int &m : mask) m = rng() % 4 != 0;

    // Labels are added in random order, and one voxel holds all 256 labels.
    std::vector<std::map<int, float>> expected(voxels);
    mask[0] = 1;
    mapImage maps(voxels, mask.data());
    for (int voxel = 0; voxel < voxels; ++voxel) {
        if (!mask[voxel]) continue;
        const int additions = voxel == 0 ? 0 : rng() % 40;
        for (int a = 0; a < additions; ++a) {
            const int label = rng() % 256;
            const float weight = std::uniform_real_distribution<float>(1e-6f, 1.f)(rng);
            expected[voxel][label] += weight;
            maps.addToPair(voxel, label, weight);
        }
        if (voxel == 0)
            for (int label = 255; label >= 0; --label) {
                expected[0][label] = 1.f / (label + 1);
                maps.addToPair(0, label, 1.f / (label + 1));
            }
    }
    CheckAgainstGetValue(maps, mask);

    // The pairs of every voxel are the sums that were put in, and the label with the largest sum is the first one of them.
    unsigned char labels[256];
    float values[256];
    for (int voxel = 0; voxel < voxels; ++voxel) {
        if (!mask[voxel]) continue;
        CHECK(maps.getPairs(voxel, labels, values) == (int)expected[voxel].size());
        int k = 0, best = 0;
        float largest = 0;
        for (const auto &entry : expected[voxel]) {
            CHECK(labels[k] == entry.first && values[k] == entry.second);
            if (entry.second > largest) { largest = entry.second; best = entry.first; }
            ++k;
        }
        CHECK(maps.getKeyWithMaxVal(voxel) == best);
    }

    std::printf(failures ? "%d check(s) failed\n" : "test_labels: all checks passed\n", failures);
    return failures != 0;
}
