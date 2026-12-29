/** @file _reg_blockMatchingFast.h
 * [leukoquant] Block matching of one 4 x 4 x 4 block against its 7 x 7 x 7 displacements, optimised.
 *
 * The original computes one displacement after the other: two sums over the 64 voxels for the means, three for the variances and
 * the covariance. Displacements do not depend on each other, so here the seven along x are computed side by side, one per SIMD
 * lane, for several rows of y at once. Within a lane the 64 voxels are added in the original order, which keeps every sum the
 * same bit for bit. The warped voxels a block can meet (10 x 10 x 10) are first copied into a small buffer with NaN outside the
 * image, so no bounds are checked in the loops.
 *
 * Only the best displacement is used. EstimateRows() first estimates the correlation of all of them with fewer operations, and only
 * the rows that can hold the best one get the original sums.
 */
#pragma once

#include "CpuOptimised.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#if defined(__GNUC__)
#define NR_FAST_BLOCK_MATCHING
namespace NiftyReg::Cpu {
/* *************************************************************** */
constexpr int fastRange = 3;                        // displacements of -3 to 3 voxels
constexpr int fastSteps = 2 * fastRange + 1;
constexpr int areaWidth = 4 + 2 * fastRange;        // voxels a block can meet along an axis
constexpr int areaStride = areaWidth + 2;           // a row can be read eight voxels at a time from its first four positions
constexpr int blockSize = 64;
constexpr int maxChosen = 40;                       // with more candidates than this, of 49 rows, all rows are done

typedef int32_t LaneMask __attribute__((vector_size(32)));

struct Block {
    float reference[blockSize];                     // 0 where the voxel is not used
    int32_t used[blockSize];                        // -1: voxel inside the mask and not NaN, 0: not used
    float area[areaWidth * areaWidth * areaStride]; // warped image around the block, NaN outside the image
    bool complete;                                  // every voxel of the block and of the area can be used
};

struct Match { float bestCC; int x, y, z; bool found; };

/// Position of voxel a of the block within the area, for displacement (-3, m - 3, n - 3).
inline __attribute__((always_inline)) const float* AreaRow(const Block& block, const int n, const int m, const int z, const int y) {
    return block.area + ((n + z) * areaWidth + m + y) * areaStride;
}
/// The original's last step for one displacement. It is only needed if the correlation can beat the best one so far; the
/// margin of 1e-5 is far above the rounding errors of the three operations it stands for (below 1e-6 together).
inline __attribute__((always_inline)) void Consider(Match& match, const float referenceVar, const float warpedVar, const float covariance, const int l, const int m, const int n) {
    const float product = referenceVar * warpedVar;
    const double best = match.bestCC;
    if (double(covariance) * covariance < best * best * product * (1 - 1e-5)) return;
    const float localCC = product > 0 ? fabs(covariance / sqrt(product)) : 0;
    if (localCC > match.bestCC) {
        match.bestCC = localCC + 1.0e-7f;
        match.x = l - fastRange; match.y = m - fastRange; match.z = n - fastRange;
        match.found = true;
    }
}
/// The running totals of one row of displacements
struct RowSums {
    Lanes warpedVar, covariance;
    inline __attribute__((always_inline)) void Add(const Lanes reference, const Lanes warped) {
        warpedVar += warped * warped;
        covariance += reference * warped;
    }
    inline __attribute__((always_inline)) void Finish(Match& match, const float referenceVar, const int m, const int n) const {
        // The test at the start of Consider() for all displacements at once, as most rows hold no better one. In single precision:
        // its rounding errors, below 1e-6, are covered by the same margin as long as the numbers are neither tiny nor huge.
        const Lanes bound = (match.bestCC * match.bestCC * referenceVar * (1 - 1e-5f)) * warpedVar;
        const LaneMask unused = { 0, 0, 0, 0, 0, 0, 0, -1 };
        const LaneMask worse = ((covariance * covariance < bound) & (bound > 1e-30f) & (bound < 1e30f)) | unused;
        uint64_t part[4];
        std::memcpy(part, &worse, sizeof(part));
        if ((part[0] & part[1] & part[2] & part[3]) == ~uint64_t(0)) return;
        for (int l = 0; l < fastSteps; l++) Consider(match, referenceVar, warpedVar[l], covariance[l], l, m, n);
    }
};
/// Rows m0 to m0 + Rows - 1 (3 or 4) of the displacements along y, all voxels used: the sums of the reference are the same
/// everywhere.
template<int Rows>
inline __attribute__((always_inline)) void MatchRows(const Block& block, const float *deviation, const float referenceVar, const Lanes *warpedMean, const int n, const int m0, Match& match) {
    RowSums s0{}, s1{}, s2{}, s3{};
    const Lanes mean0 = warpedMean[m0], mean1 = warpedMean[m0 + 1], mean2 = warpedMean[m0 + 2], mean3 = warpedMean[Rows > 3 ? m0 + 3 : m0];
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++) {
            const float *row = AreaRow(block, n, m0, z, y);
            for (int x = 0; x < 4; x++, a++) {
                const float d = deviation[a];
                const Lanes reference = { d, d, d, d, d, d, d, d };
                s0.Add(reference, Load(row + x) - mean0);
                s1.Add(reference, Load(row + areaStride + x) - mean1);
                s2.Add(reference, Load(row + 2 * areaStride + x) - mean2);
                if (Rows > 3) s3.Add(reference, Load(row + 3 * areaStride + x) - mean3);
            }
        }
    s0.Finish(match, referenceVar, m0, n);
    s1.Finish(match, referenceVar, m0 + 1, n);
    s2.Finish(match, referenceVar, m0 + 2, n);
    if (Rows > 3) s3.Finish(match, referenceVar, m0 + 3, n);
}
/// The exact sums for up to four rows of displacements along x, given as n * fastSteps + m, in the order of the original
template<int Rows>
inline __attribute__((always_inline)) void MatchChosenRows(const Block& block, const float *deviation, const float referenceVar, const int *chosen, Match& match) {
    const float *first[4];
    for (int i = 0; i < 4; i++) first[i] = AreaRow(block, chosen[i < Rows ? i : 0] / fastSteps, chosen[i < Rows ? i : 0] % fastSteps, 0, 0);
    const auto row = [&](const int i, const int z, const int y) __attribute__((always_inline)) { return first[i] + (z * areaWidth + y) * areaStride; };
    Lanes mean0{}, mean1{}, mean2{}, mean3{};
    for (int z = 0; z < 4; z++)
        for (int y = 0; y < 4; y++)
            for (int x = 0; x < 4; x++) {
                mean0 += Load(row(0, z, y) + x);
                if (Rows > 1) mean1 += Load(row(1, z, y) + x);
                if (Rows > 2) mean2 += Load(row(2, z, y) + x);
                if (Rows > 3) mean3 += Load(row(3, z, y) + x);
            }
    mean0 /= float(blockSize); mean1 /= float(blockSize); mean2 /= float(blockSize); mean3 /= float(blockSize);
    RowSums s0{}, s1{}, s2{}, s3{};
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++)
            for (int x = 0; x < 4; x++, a++) {
                const float d = deviation[a];
                const Lanes reference = { d, d, d, d, d, d, d, d };
                s0.Add(reference, Load(row(0, z, y) + x) - mean0);
                if (Rows > 1) s1.Add(reference, Load(row(1, z, y) + x) - mean1);
                if (Rows > 2) s2.Add(reference, Load(row(2, z, y) + x) - mean2);
                if (Rows > 3) s3.Add(reference, Load(row(3, z, y) + x) - mean3);
            }
    s0.Finish(match, referenceVar, chosen[0] % fastSteps, chosen[0] / fastSteps);
    if (Rows > 1) s1.Finish(match, referenceVar, chosen[1] % fastSteps, chosen[1] / fastSteps);
    if (Rows > 2) s2.Finish(match, referenceVar, chosen[2] % fastSteps, chosen[2] / fastSteps);
    if (Rows > 3) s3.Finish(match, referenceVar, chosen[3] % fastSteps, chosen[3] / fastSteps);
}
/// The larger one of every lane
inline __attribute__((always_inline)) Lanes Larger(const Lanes a, const Lanes b) {
    return Lanes((LaneMask(a) & (a > b)) | (LaneMask(b) & ~(a > b)));
}
/// Sums over the 4 x 4 x 4 voxels of the block for all displacements, along x, then y, then z: seven additions at most are on the
/// way of a value. from: areaWidth x areaWidth rows of areaStride values.
inline __attribute__((always_inline)) void BoxSums(const float *from, Lanes (&boxes)[fastSteps][fastSteps]) {
    Lanes alongY[areaWidth][fastSteps];
    for (int z = 0; z < areaWidth; z++) {
        Lanes pair[areaWidth - 1], previous{};
        for (int y = 0; y < areaWidth; y++, from += areaStride) {
            const Lanes alongX = (Load(from) + Load(from + 1)) + (Load(from + 2) + Load(from + 3));
            if (y > 0) pair[y - 1] = previous + alongX;
            previous = alongX;
        }
        for (int m = 0; m < fastSteps; m++) alongY[z][m] = pair[m] + pair[m + 2];
    }
    for (int m = 0; m < fastSteps; m++) {
        Lanes pair[areaWidth - 1];
        for (int z = 0; z < areaWidth - 1; z++) pair[z] = alongY[z][m] + alongY[z + 1][m];
        for (int n = 0; n < fastSteps; n++) boxes[n][m] = pair[n] + pair[n + 2];
    }
}
/// Lists the rows of displacements (n * fastSteps + m, ascending) that hold a doubtful one, or one whose correlation is estimated to be
/// at most 1e-3 below the largest one. estimate: squared correlations times `scale`, 0 or less where they do not count; best: the largest ones.
inline __attribute__((always_inline)) int ChooseRows(const Lanes *estimate, const LaneMask *doubtful, const Lanes best, const float scale, int *chosen) {
    const LaneMask lanes = { -1, -1, -1, -1, -1, -1, -1, 0 };
    float largest = 0;
    for (int l = 0; l < fastSteps; l++) largest = std::max(largest, best[l]);
    const float correlation = std::max(std::sqrt(largest / scale) - 1e-3f, 0.f), needed = correlation * correlation * scale;
    int number = 0;
    for (int r = 0; r < fastSteps * fastSteps; r++) {
        const LaneMask candidate = ((estimate[r] >= needed) & lanes) | doubtful[r];
        uint64_t part[4];
        std::memcpy(part, &candidate, sizeof(part));
        chosen[number] = r;
        number += (part[0] | part[1] | part[2] | part[3]) != 0;
    }
    return number;
}
/// Estimates the correlation of all displacements and lists the rows (n * fastSteps + m, ascending) that can hold the best one.
/// Returns their number, or -1 if the reference block is too flat for an estimate.
///
/// The covariance needs one multiplication and one addition per voxel: the deviations of the reference add up to nearly 0, so the
/// mean of the warped block can be taken off afterwards. The mean and the variance come from sums over boxes, which neighbouring
/// displacements share. All of it is relative to the mean of the area, so that little is lost when the squares are subtracted.
///
/// Why this finds the same displacement. u = 2^-24 is the relative error of one operation; no sum here or in the original goes
/// through more than 70 of them. R and W: largest absolute value of the reference block and of the warped one. An estimate counts if
///     referenceVar >= 64e-6 R^2,    variance >= 1.3e-4 centre^2    and    64 variance >= sum of squares.
/// Then the original's error in the warped mean, at most 64 u W, changes its correlation by less than 3e-5; the roundings of the
/// estimated covariance count for less than 7e-5, those of the estimated variance for less than 4e-5. Together the two
/// correlations differ by less than e = 2e-4. A displacement whose estimate does not count is always a candidate. The others are
/// left out if their estimate is more than 1e-3 below the largest one: then their true value is at least 1e-3 - 2 e = 6e-4 below that
/// of the best displacement. The original takes a displacement if it is better than the last one taken by more than 1e-7. With or
/// without the ones left out, everything that is less than 5e-4 below the best is compared with the same last one, except for those
/// that come before the first displacement within 5e-4 + 343e-7 of the best, which is taken in both cases. So the last one taken,
/// the result, is the same.
inline __attribute__((always_inline)) int EstimateRows(const Block& block, const float *deviation, const float referenceVar, int *chosen) {
    float largest = 0, rest = 0;
    for (int a = 0; a < blockSize; a++) {
        largest = std::max(largest, std::fabs(block.reference[a]));
        rest += deviation[a];
    }
    if (!(referenceVar >= 64e-6f * largest * largest && referenceVar > 1e-15f && referenceVar < 1e15f)) return -1;

    // The warped image relative to its mean around the block (of eight of the ten columns, which is near enough)
    constexpr int rowsOfArea = areaWidth * areaWidth;
    Lanes sum{};
    for (int r = 0; r < rowsOfArea; r++) sum += Load(block.area + r * areaStride);
    float centre = 0;
    for (int l = 0; l < 8; l++) centre += sum[l];
    centre /= 8 * rowsOfArea;
    alignas(32) float area[rowsOfArea * areaStride + 4], square[rowsOfArea * areaStride + 4];
    for (int i = 0; i < rowsOfArea * areaStride; i += 8) {
        const Lanes value = Load(block.area + i) - centre;
        Store(area + i, value);
        Store(square + i, value * value);
    }
    Lanes total[fastSteps][fastSteps], squares[fastSteps][fastSteps];
    BoxSums(area, total);
    BoxSums(square, squares);
    // The squared correlations times referenceVar; not used where `doubtful`
    Lanes estimate[fastSteps * fastSteps], best{};
    LaneMask doubtful[fastSteps * fastSteps];
    const LaneMask lanes = { -1, -1, -1, -1, -1, -1, -1, 0 };
    const float tooFlat = std::max(1.3e-4f * centre * centre, 1e-15f), meanOfRest = rest / blockSize;
    for (int n = 0; n < fastSteps; n++) {
        Lanes c0{}, c1{}, c2{}, c3{}, c4{}, c5{}, c6{};
        for (int z = 0, a = 0; z < 4; z++)
            for (int y = 0; y < 4; y++) {
                const float *row = area + ((n + z) * areaWidth + y) * areaStride;
                for (int x = 0; x < 4; x++, a++) {
                    const float d = deviation[a];
                    const Lanes reference = { d, d, d, d, d, d, d, d };
                    c0 += reference * Load(row + x);
                    c1 += reference * Load(row + areaStride + x);
                    c2 += reference * Load(row + 2 * areaStride + x);
                    c3 += reference * Load(row + 3 * areaStride + x);
                    c4 += reference * Load(row + 4 * areaStride + x);
                    c5 += reference * Load(row + 5 * areaStride + x);
                    c6 += reference * Load(row + 6 * areaStride + x);
                }
            }
        const Lanes covariances[fastSteps] = { c0, c1, c2, c3, c4, c5, c6 };
        for (int m = 0; m < fastSteps; m++) {
            const int r = n * fastSteps + m;
            const Lanes sum = total[n][m];
            const Lanes variance = squares[n][m] - sum * sum * (1.f / blockSize), covariance = covariances[m] - sum * meanOfRest;
            // Written so that a value that is not a number is doubtful
            const LaneMask counts = (variance >= tooFlat) & (64 * variance >= squares[n][m]) & (variance < 1e15f);
            doubtful[r] = ~counts & lanes;
            estimate[r] = Lanes(LaneMask(covariance * covariance / variance) & counts & lanes);
            best = Larger(best, estimate[r]);
        }
    }
    return ChooseRows(estimate, doubtful, best, referenceVar, chosen);
}
inline __attribute__((always_inline)) void MatchComplete(const Block& block, Match& match) {
    float referenceMean = 0, referenceVar = 0, deviation[blockSize];
    for (int a = 0; a < blockSize; a++) referenceMean += block.reference[a];
    referenceMean /= float(blockSize);
    for (int a = 0; a < blockSize; a++) {
        deviation[a] = block.reference[a] - referenceMean;
        referenceVar += deviation[a] * deviation[a];
    }
    int chosen[fastSteps * fastSteps + 1];
    const int number = EstimateRows(block, deviation, referenceVar, chosen);
    if (number >= 0 && number <= maxChosen) {
        int i = 0;
        for (; i + 4 <= number; i += 4) MatchChosenRows<4>(block, deviation, referenceVar, chosen + i, match);
        if (number - i == 3) MatchChosenRows<3>(block, deviation, referenceVar, chosen + i, match);
        else if (number - i == 2) MatchChosenRows<2>(block, deviation, referenceVar, chosen + i, match);
        else if (number - i == 1) MatchChosenRows<1>(block, deviation, referenceVar, chosen + i, match);
        return;
    }
    for (int n = 0; n < fastSteps; n++) {
        static_assert(fastSteps == 7, "one total per displacement along y");
        Lanes t0{}, t1{}, t2{}, t3{}, t4{}, t5{}, t6{};
        for (int z = 0; z < 4; z++)
            for (int y = 0; y < 4; y++) {
                const float *row = AreaRow(block, n, 0, z, y);
                for (int x = 0; x < 4; x++) {
                    t0 += Load(row + x);
                    t1 += Load(row + areaStride + x);
                    t2 += Load(row + 2 * areaStride + x);
                    t3 += Load(row + 3 * areaStride + x);
                    t4 += Load(row + 4 * areaStride + x);
                    t5 += Load(row + 5 * areaStride + x);
                    t6 += Load(row + 6 * areaStride + x);
                }
            }
        Lanes warpedMean[fastSteps] = { t0, t1, t2, t3, t4, t5, t6 };
        for (Lanes& mean : warpedMean) mean /= float(blockSize);
        MatchRows<4>(block, deviation, referenceVar, warpedMean, n, 0, match);
        MatchRows<3>(block, deviation, referenceVar, warpedMean, n, 4, match);
    }
}
/// The exact sums for one row of displacements of a block with voxels that cannot be used, others for every displacement: they add 0
/// to the sums and are not counted.
inline __attribute__((always_inline)) void MatchPartialRow(const Block& block, const int n, const int m, Match& match) {
    Lanes referenceMean{}, warpedMean{}, referenceVar{}, warpedVar{}, covariance{};
    LaneMask count{}, valid[blockSize];
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++) {
            const float *row = AreaRow(block, n, m, z, y);
            for (int x = 0; x < 4; x++, a++) {
                const Lanes warped = Load(row + x);
                valid[a] = (warped == warped) & block.used[a];
                const Lanes reference = Lanes{} + block.reference[a];
                referenceMean += Lanes(LaneMask(reference) & valid[a]);
                warpedMean += Lanes(LaneMask(warped) & valid[a]);
                count -= valid[a];
            }
        }
    bool enough = false;
    for (int l = 0; l < fastSteps; l++) enough |= count[l] > blockSize / 2;
    if (!enough) return;
    Lanes voxelNumber;
    for (int l = 0; l < 8; l++) voxelNumber[l] = float(count[l]);
    referenceMean /= voxelNumber;
    warpedMean /= voxelNumber;
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++) {
            const float *row = AreaRow(block, n, m, z, y);
            for (int x = 0; x < 4; x++, a++) {
                const Lanes reference = Lanes(LaneMask(block.reference[a] - referenceMean) & valid[a]);
                const Lanes warped = Lanes(LaneMask(Load(row + x) - warpedMean) & valid[a]);
                referenceVar += reference * reference;
                warpedVar += warped * warped;
                covariance += reference * warped;
            }
        }
    for (int l = 0; l < fastSteps; l++)
        if (count[l] > blockSize / 2) Consider(match, referenceVar[l], warpedVar[l], covariance[l], l, m, n);
}
/// EstimateRows() for a block with voxels that cannot be used. Here the mean and the variance of the reference depend on the
/// displacement, too. With N voxels, the deviations r and w of both images from any constant, and sums over the N voxels:
///     covariance = sum r w - sum r sum w / N,    variance of the warped block = sum w^2 - (sum w)^2 / N,    the same for r.
///
/// The argument of EstimateRows() holds with these numbers. An estimate counts if, for r as for w, 16 variance >= sum of squares, and
///     variance of the reference >= 64e-6 R^2,    variance of the warped block >= 1.3e-4 centre^2.
/// The original's errors in both means change its correlation by less than 3e-5, its other roundings by less than 1e-5. No value here
/// goes through more than 20 operations before its sum is complete (sums of 16 voxels, then of four of these). So the covariance is
/// known to 63 u sqrt(sum r^2 sum w^2), at most 63 u 16 = 6.1e-5 of the correlation, and each variance to 63 u times its sum of
/// squares, half of which, 3.1e-5, goes into the correlation. Together less than e = 2e-4 again.
inline __attribute__((always_inline)) int EstimatePartialRows(const Block& block, int *chosen) {
    // The voxels of the reference that can be used: where they are in a row of the area, and their deviation from their mean
    int offset[blockSize], voxels = 0;
    float deviation[blockSize], square[blockSize], largest = 0, mean = 0;
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++)
            for (int x = 0; x < 4; x++, a++) {
                if (!block.used[a]) continue;
                offset[voxels] = (z * areaWidth + y) * areaStride + x;
                deviation[voxels++] = block.reference[a];
                mean += block.reference[a];
                largest = std::max(largest, std::fabs(block.reference[a]));
            }
    if (voxels <= blockSize / 2) return 0;      // too few for every displacement
    mean /= voxels;
    float sumOfAll = 0, squaresOfAll = 0;       // for displacements with a value for all of them
    for (int first = 0; first < voxels; first += 16) {
        float sum = 0, squares = 0;
        for (int k = first; k < std::min(first + 16, voxels); k++) {
            deviation[k] -= mean;
            square[k] = deviation[k] * deviation[k];
            sum += deviation[k];
            squares += square[k];
        }
        sumOfAll += sum;
        squaresOfAll += squares;
    }

    // The warped image relative to its mean around the block, 0 where it has no value
    constexpr int rowsOfArea = areaWidth * areaWidth, size = rowsOfArea * areaStride;
    Lanes sum{};
    LaneMask number{};
    for (int r = 0; r < rowsOfArea; r++) {
        const Lanes value = Load(block.area + r * areaStride);
        sum += Lanes(LaneMask(value) & (value == value));
        number -= value == value;
    }
    float centre = 0;
    int withValue = 0;
    for (int l = 0; l < 8; l++) { centre += sum[l]; withValue += number[l]; }
    if (withValue) centre /= withValue;
    alignas(32) float area[size + 4], areaSquare[size + 4], one[size + 4];      // one: 1 where there is a value
    alignas(32) float valid[size + 4];                                          // the same as a mask for the bits of a number
    const Lanes ones = Lanes{} + 1;
    LaneMask all = LaneMask{} - 1;
    for (int i = 0; i < size; i += 8) {
        const Lanes value = Load(block.area + i);
        const LaneMask known = value == value;
        const Lanes relative = Lanes(LaneMask(value - centre) & known);
        Store(area + i, relative);
        Store(areaSquare + i, relative * relative);
        Store(one + i, Lanes(LaneMask(ones) & known));
        Store(valid + i, Lanes(known));
        all &= known;
    }
    bool warpedComplete = true;
    for (int l = 0; l < 8; l++) warpedComplete &= all[l] != 0;

    // With all voxels of the reference, neighbouring displacements share the sums of the warped image
    const bool referenceComplete = voxels == blockSize;
    Lanes boxes[3][fastSteps][fastSteps];
    if (referenceComplete) {
        BoxSums(area, boxes[0]);
        BoxSums(areaSquare, boxes[1]);
        BoxSums(one, boxes[2]);
    }
    const LaneMask lanes = { -1, -1, -1, -1, -1, -1, -1, 0 };
    const auto any = [](const LaneMask mask) __attribute__((always_inline)) {
        uint64_t part[4];
        std::memcpy(part, &mask, sizeof(part));
        return (part[0] | part[1] | part[2] | part[3]) != 0;
    };
    // Adds up value(voxel) in groups of 16
    const auto total = [&](const auto& value) __attribute__((always_inline)) {
        Lanes result{};
        for (int first = 0; first < voxels; first += 16) {
            Lanes group{};
            for (int k = first; k < std::min(first + 16, voxels); k++) group += value(k);
            result += group;
        }
        return result;
    };
    Lanes estimate[fastSteps * fastSteps], best{};      // squared correlations, -1 for what is not compared
    LaneMask doubtful[fastSteps * fastSteps];
    const float tooFlat = std::max(1.3e-4f * centre * centre, 1e-15f), referenceTooFlat = std::max(64e-6f * largest * largest, 1e-15f);
    for (int n = 0; n < fastSteps; n++)
        for (int m = 0; m < fastSteps; m++) {
            const int r = n * fastSteps + m;
            const ptrdiff_t start = (n * areaWidth + m) * areaStride;
            const float *const warped = area + start, *const warpedSquare = areaSquare + start, *const mask = valid + start;
            Lanes count = Lanes{} + float(voxels);
            if (referenceComplete) count = boxes[2][n][m];
            else if (!warpedComplete) count = total([&](const int k) __attribute__((always_inline)) { return Load(one + start + offset[k]); });
            const LaneMask enough = (count > float(blockSize / 2)) & lanes;
            estimate[r] = Lanes{} - 1;
            doubtful[r] = LaneMask{};
            if (!any(enough)) continue;

            const Lanes products = total([&](const int k) __attribute__((always_inline)) { return deviation[k] * Load(warped + offset[k]); });
            Lanes sumW, squaresW;
            if (referenceComplete) {
                sumW = boxes[0][n][m];
                squaresW = boxes[1][n][m];
            } else {
                sumW = total([&](const int k) __attribute__((always_inline)) { return Load(warped + offset[k]); });
                squaresW = total([&](const int k) __attribute__((always_inline)) { return Load(warpedSquare + offset[k]); });
            }
            Lanes sumR = Lanes{} + sumOfAll, squaresR = Lanes{} + squaresOfAll;
            if (!warpedComplete && any((count < float(voxels)) & lanes)) {
                sumR = total([&](const int k) __attribute__((always_inline)) { return Lanes(LaneMask(Lanes{} + deviation[k]) & LaneMask(Load(mask + offset[k]))); });
                squaresR = total([&](const int k) __attribute__((always_inline)) { return Lanes(LaneMask(Lanes{} + square[k]) & LaneMask(Load(mask + offset[k]))); });
            }
            const Lanes meanW = sumW / count;
            const Lanes varianceW = squaresW - sumW * meanW, varianceR = squaresR - sumR * sumR / count, covariance = products - sumR * meanW;
            // Written so that a value that is not a number is doubtful
            const LaneMask counts = (varianceW >= tooFlat) & (16 * varianceW >= squaresW) & (varianceW < 1e15f) &
                (varianceR >= referenceTooFlat) & (16 * varianceR >= squaresR) & (varianceR < 1e15f);
            const LaneMask compared = counts & enough;
            doubtful[r] = ~counts & enough;
            estimate[r] = Lanes((LaneMask(covariance / varianceW * (covariance / varianceR)) & compared) | (LaneMask(Lanes{} - 1) & ~compared));
            best = Larger(best, estimate[r]);
        }
    return ChooseRows(estimate, doubtful, best, 1, chosen);
}
inline __attribute__((always_inline)) void MatchPartial(const Block& block, Match& match) {
    int chosen[fastSteps * fastSteps + 1];
    const int number = EstimatePartialRows(block, chosen);
    for (int i = 0; i < number; i++) MatchPartialRow(block, chosen[i] / fastSteps, chosen[i] % fastSteps, match);
}
NR_CPU_CLONES static void MatchBlock(const Block& block, Match& match) {
    if (block.complete) MatchComplete(block, match);
    else MatchPartial(block, match);
}
/// ReadBlock for a block that is inside the image with all its displacements. Returns false if a voxel cannot be used.
NR_CPU_CLONES static bool ReadInnerBlock(Block& block, const float *reference, const float *warped, const int *mask, const size_t nx, const size_t slice, const size_t first) {
    int32_t usable = -1;
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++) {
            const size_t row = first + z * slice + y * nx;
            for (int x = 0; x < 4; x++, a++) {
                block.reference[a] = reference[row + x];
                block.used[a] = -1;
                usable &= -(reference[row + x] == reference[row + x] && mask[row + x] > -1);
            }
        }
    if (!usable) return false;
    LaneMask numbers = LaneMask{} - 1;
    float *to = block.area;
    for (int z = 0; z < areaWidth; z++) {
        const float *from = warped + first + z * slice - fastRange * (slice + nx + 1);
        for (int y = 0; y < areaWidth; y++, from += nx, to += areaStride) {
            const Lanes begin = Load(from), end = Load(from + areaWidth - 8);       // overlapping: ten voxels
            Store(to, begin);
            Store(to + areaWidth - 8, end);
            to[areaWidth] = to[areaWidth + 1] = 0;
            numbers &= (begin == begin) & (end == end);
        }
    }
    int32_t complete = -1;
    for (int l = 0; l < 8; l++) complete &= numbers[l];
    return block.complete = complete != 0;
}
/// Copy the block and the warped voxels around it. (x0, y0, z0): first voxel of the block.
inline void ReadBlock(Block& block, const float *reference, const float *warped, const int *mask, const int *dim, const int x0, const int y0, const int z0) {
    const size_t nx = dim[0], slice = nx * dim[1];
    const auto inner = [](const int from, const int voxels) { return from >= fastRange && from + 4 + fastRange <= voxels; };
    if (inner(x0, dim[0]) && inner(y0, dim[1]) && inner(z0, dim[2]) &&
        ReadInnerBlock(block, reference, warped, mask, nx, slice, z0 * slice + y0 * nx + x0)) return;
    bool complete = true;
    for (int z = 0, a = 0; z < 4; z++)
        for (int y = 0; y < 4; y++)
            for (int x = 0; x < 4; x++, a++) {
                block.reference[a] = 0;
                block.used[a] = 0;
                if (x0 + x < dim[0] && y0 + y < dim[1] && z0 + z < dim[2]) {
                    const size_t index = (z0 + z) * slice + (y0 + y) * nx + x0 + x;
                    if (reference[index] == reference[index] && mask[index] > -1) {
                        block.reference[a] = reference[index];
                        block.used[a] = -1;
                    }
                }
                complete &= block.used[a] != 0;
            }
    const float outside = std::numeric_limits<float>::quiet_NaN();
    float *to = block.area;
    for (int z = z0 - fastRange; z < z0 - fastRange + areaWidth; z++)
        for (int y = y0 - fastRange; y < y0 - fastRange + areaWidth; y++, to += areaStride) {
            const bool inside = z >= 0 && z < dim[2] && y >= 0 && y < dim[1];
            for (int x = 0; x < areaWidth; x++) {
                const int column = x0 - fastRange + x;
                to[x] = inside && column >= 0 && column < dim[0] ? warped[z * slice + y * nx + column] : outside;
                complete &= to[x] == to[x];
            }
            to[areaWidth] = to[areaWidth + 1] = 0;  // read with the eighth lane, never used
        }
    block.complete = complete;
}
/* *************************************************************** */
} // namespace NiftyReg::Cpu
#endif
