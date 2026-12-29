/*
 *  _reg_nmi.cpp
 *
 *
 *  Created by Marc Modat on 25/03/2009.
 *  Copyright (c) 2009-2018, University College London
 *  Copyright (c) 2018, NiftyReg Developers.
 *  All rights reserved.
 *  See the LICENSE.txt file in the nifty_reg root folder
 *
 */

#include "_reg_nmi.h"
#if defined(__x86_64__)
#include <immintrin.h>
#endif
#include "CpuOptimised.h"

/* *************************************************************** */
reg_nmi::reg_nmi(): reg_measure() {
    for (int i = 0; i < 255; ++i) {
        this->referenceBinNumber[i] = 68;
        this->floatingBinNumber[i] = 68;
    }
    NR_FUNC_CALLED();
}
/* *************************************************************** */
reg_nmi::~reg_nmi() {
    this->DeallocateHistogram();
    NR_FUNC_CALLED();
}
/* *************************************************************** */
void reg_nmi::DeallocateHistogram() {
    int timePoint = this->referenceTimePoints;
    // Free the joint histograms and the entropy arrays
    if (this->jointHistogramPro != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->jointHistogramPro[i] != nullptr)
                free(this->jointHistogramPro[i]);
            this->jointHistogramPro[i] = nullptr;
        }
        free(this->jointHistogramPro);
    }
    this->jointHistogramPro = nullptr;
    if (this->jointHistogramProBw != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->jointHistogramProBw[i] != nullptr)
                free(this->jointHistogramProBw[i]);
            this->jointHistogramProBw[i] = nullptr;
        }
        free(this->jointHistogramProBw);
    }
    this->jointHistogramProBw = nullptr;

    if (this->jointHistogramLog != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->jointHistogramLog[i] != nullptr)
                free(this->jointHistogramLog[i]);
            this->jointHistogramLog[i] = nullptr;
        }
        free(this->jointHistogramLog);
    }
    this->jointHistogramLog = nullptr;
    if (this->jointHistogramLogBw != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->jointHistogramLogBw[i] != nullptr)
                free(this->jointHistogramLogBw[i]);
            this->jointHistogramLogBw[i] = nullptr;
        }
        free(this->jointHistogramLogBw);
    }
    this->jointHistogramLogBw = nullptr;

    if (this->entropyValues != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->entropyValues[i] != nullptr)
                free(this->entropyValues[i]);
            this->entropyValues[i] = nullptr;
        }
        free(this->entropyValues);
    }
    this->entropyValues = nullptr;
    if (this->entropyValuesBw != nullptr) {
        for (int i = 0; i < timePoint; ++i) {
            if (this->entropyValuesBw[i] != nullptr)
                free(this->entropyValuesBw[i]);
            this->entropyValuesBw[i] = nullptr;
        }
        free(this->entropyValuesBw);
    }
    this->entropyValuesBw = nullptr;
    NR_FUNC_CALLED();
}
/* *************************************************************** */
void reg_nmi::InitialiseMeasure(nifti_image *refImg,
                                nifti_image *floImg,
                                int *refMask,
                                nifti_image *warpedImg,
                                nifti_image *warpedGrad,
                                nifti_image *voxelBasedGrad,
                                nifti_image *localWeightSim,
                                int *floMask,
                                nifti_image *warpedImgBw,
                                nifti_image *warpedGradBw,
                                nifti_image *voxelBasedGradBw) {
    // Set the pointers using the parent class function
    reg_measure::InitialiseMeasure(refImg,
                                   floImg,
                                   refMask,
                                   warpedImg,
                                   warpedGrad,
                                   voxelBasedGrad,
                                   localWeightSim,
                                   floMask,
                                   warpedImgBw,
                                   warpedGradBw,
                                   voxelBasedGradBw);

    // Deallocate all allocated arrays
    this->DeallocateHistogram();
    // Reference and floating are resampled between 2 and bin-3
    for (int i = 0; i < this->referenceTimePoints; ++i) {
        if (this->timePointWeights[i] > 0) {
            reg_intensityRescale(this->referenceImage,
                                 i,
                                 2.f,
                                 this->referenceBinNumber[i] - 3.f);
            reg_intensityRescale(this->floatingImage,
                                 i,
                                 2.f,
                                 this->floatingBinNumber[i] - 3.f);
        }
    }
    // Create the joint histograms
    this->jointHistogramPro = (double**)calloc(255, sizeof(double*));
    this->jointHistogramLog = (double**)calloc(255, sizeof(double*));
    this->entropyValues = (double**)calloc(255, sizeof(double*));
    if (this->isSymmetric) {
        this->jointHistogramProBw = (double**)calloc(255, sizeof(double*));
        this->jointHistogramLogBw = (double**)calloc(255, sizeof(double*));
        this->entropyValuesBw = (double**)calloc(255, sizeof(double*));
    }
    for (int i = 0; i < this->referenceTimePoints; ++i) {
        if (this->timePointWeights[i] > 0) {
            // Compute the total number of bin
            this->totalBinNumber[i] = this->referenceBinNumber[i] * this->floatingBinNumber[i] +
                this->referenceBinNumber[i] + this->floatingBinNumber[i];
            this->jointHistogramLog[i] = (double*)calloc(this->totalBinNumber[i], sizeof(double));
            this->jointHistogramPro[i] = (double*)calloc(this->totalBinNumber[i], sizeof(double));
            this->entropyValues[i] = (double*)calloc(4, sizeof(double));
            if (this->isSymmetric) {
                this->jointHistogramLogBw[i] = (double*)calloc(this->totalBinNumber[i], sizeof(double));
                this->jointHistogramProBw[i] = (double*)calloc(this->totalBinNumber[i], sizeof(double));
                this->entropyValuesBw[i] = (double*)calloc(4, sizeof(double));
            }
        }
    }

    for (int i = 0; i < this->referenceTimePoints; ++i)
        NR_DEBUG("Weight for time point " << i << ": " << this->timePointWeights[i]);
    NR_FUNC_CALLED();
}
/* *************************************************************** */
template <class DataType>
void reg_getNmiValue(const nifti_image *referenceImage,
                     const nifti_image *warpedImage,
                     const double *timePointWeights,
                     const int referenceTimePoints,
                     const unsigned short *referenceBinNumber,
                     const unsigned short *floatingBinNumber,
                     const unsigned short *totalBinNumber,
                     double **jointHistogramLog,
                     double **jointHistogramPro,
                     double **entropyValues,
                     const int *referenceMask,
                     const bool approximation) {
    // Create pointers to the image data arrays
    const DataType *refImagePtr = static_cast<DataType*>(referenceImage->data);
    const DataType *warImagePtr = static_cast<DataType*>(warpedImage->data);
    // Useful variable
    const size_t voxelNumber = NiftiImage::calcVoxelNumber(referenceImage, 3);
    // Iterate over all active time points
    for (int t = 0; t < referenceTimePoints; ++t) {
        if (timePointWeights[t] > 0) {
            NR_DEBUG("Computing NMI for time point " << t);
            // Define some pointers to the current histograms
            double *jointHistoProPtr = jointHistogramPro[t];
            double *jointHistoLogPtr = jointHistogramLog[t];
            // Empty the joint histogram
            memset(jointHistoProPtr, 0, totalBinNumber[t] * sizeof(double));
            // Fill the joint histograms
            const DataType *refPtr = &refImagePtr[t * voxelNumber];
            const DataType *warPtr = &warImagePtr[t * voxelNumber];
            if (approximation == false) {
                // No approximation is used for the Parzen windowing
                for (size_t voxel = 0; voxel < voxelNumber; ++voxel) {
                    if (referenceMask[voxel] > -1) {
                        const DataType refValue = refPtr[voxel];
                        const DataType warValue = warPtr[voxel];
                        if (refValue == refValue && warValue == warValue) {
                            for (int r = int(refValue - 1); r < int(refValue + 3); ++r) {
                                if (0 <= r && r < referenceBinNumber[t]) {
                                    const double refBasis = GetBasisSplineValue(refValue - r);
                                    for (int w = int(warValue - 1); w < int(warValue + 3); ++w) {
                                        if (0 <= w && w < floatingBinNumber[t]) {
                                            const double warBasis = GetBasisSplineValue(warValue - w);
                                            jointHistoProPtr[r + w * referenceBinNumber[t]] += refBasis * warBasis;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                // An approximation is used for the Parzen windowing. First intensities are binarised then
                // the histogram is convolved with a spine kernel function.
                // The fill uses integer counts, so per-thread partial histograms merged afterwards
                // produce a result that is bit-identical to the serial version regardless of order.
                const int jointBinNumber = referenceBinNumber[t] * floatingBinNumber[t];
#ifdef _OPENMP
#pragma omp parallel default(none) \
    shared(voxelNumber, referenceMask, refPtr, warPtr, \
    referenceBinNumber, floatingBinNumber, jointHistoProPtr, jointBinNumber, t)
#endif // _OPENMP
                {
                    std::vector<double> localHisto(jointBinNumber, 0.0);
#ifdef WIN32
                    long voxel;
#pragma omp for
                    for (voxel = 0; voxel < (long)voxelNumber; ++voxel) {
#else
#pragma omp for
                    for (size_t voxel = 0; voxel < voxelNumber; ++voxel) {
#endif
                        if (referenceMask[voxel] > -1) {
                            const DataType refValue = refPtr[voxel];
                            const DataType warValue = warPtr[voxel];
                            if (refValue == refValue && warValue == warValue &&
                                0 <= refValue && refValue < referenceBinNumber[t] &&
                                0 <= warValue && warValue < floatingBinNumber[t]) {
                                ++localHisto[static_cast<int>(refValue) + static_cast<int>(warValue) * referenceBinNumber[t]];
                            }
                        }
                    }
                    // Merge the per-thread histograms into the shared one
#ifdef _OPENMP
#pragma omp critical
#endif // _OPENMP
                    for (int i = 0; i < jointBinNumber; ++i)
                        jointHistoProPtr[i] += localHisto[i];
                }
                // Convolve the histogram with a cubic B-spline kernel
                constexpr double kernel[3]{ GetBasisSplineValue(-1.0), GetBasisSplineValue(0.0), GetBasisSplineValue(-1.0) };
                // Histogram is first smooth along the reference axis
                memset(jointHistoLogPtr, 0, totalBinNumber[t] * sizeof(double));
                for (int f = 0; f < floatingBinNumber[t]; ++f) {
                    for (int r = 0; r < referenceBinNumber[t]; ++r) {
                        double value = 0;
                        int index = r - 1;
                        double *ptrHisto = &jointHistoProPtr[index + referenceBinNumber[t] * f];

                        for (int it = 0; it < 3; it++) {
                            if (-1 < index && index < referenceBinNumber[t])
                                value += *ptrHisto * kernel[it];
                            ++ptrHisto;
                            ++index;
                        }
                        jointHistoLogPtr[r + referenceBinNumber[t] * f] = value;
                    }
                }
                // Histogram is then smooth along the warped floating axis
                for (int r = 0; r < referenceBinNumber[t]; ++r) {
                    for (int f = 0; f < floatingBinNumber[t]; ++f) {
                        double value = 0;
                        int index = f - 1;
                        double *ptrHisto = &jointHistoLogPtr[r + referenceBinNumber[t] * index];

                        for (int it = 0; it < 3; it++) {
                            if (-1 < index && index < floatingBinNumber[t])
                                value += *ptrHisto * kernel[it];
                            ptrHisto += referenceBinNumber[t];
                            ++index;
                        }
                        jointHistoProPtr[r + referenceBinNumber[t] * f] = value;
                    }
                }
            }
            // Normalise the histogram
            double activeVoxel = 0;
            for (int i = 0; i < totalBinNumber[t]; ++i)
                activeVoxel += jointHistoProPtr[i];
            entropyValues[t][3] = activeVoxel;
            for (int i = 0; i < totalBinNumber[t]; ++i)
                jointHistoProPtr[i] /= activeVoxel;
            // Marginalise over the reference axis
            for (int r = 0; r < referenceBinNumber[t]; ++r) {
                double sum = 0;
                int index = r;
                for (int f = 0; f < floatingBinNumber[t]; ++f) {
                    sum += jointHistoProPtr[index];
                    index += referenceBinNumber[t];
                }
                jointHistoProPtr[referenceBinNumber[t] * floatingBinNumber[t] + r] = sum;
            }
            // Marginalise over the warped floating axis
            for (int f = 0; f < floatingBinNumber[t]; ++f) {
                double sum = 0;
                int index = referenceBinNumber[t] * f;
                for (int r = 0; r < referenceBinNumber[t]; ++r, ++index)
                    sum += jointHistoProPtr[index];
                jointHistoProPtr[referenceBinNumber[t] * floatingBinNumber[t] + referenceBinNumber[t] + f] = sum;
            }
            // Set the log values to zero
            memset(jointHistoLogPtr, 0, totalBinNumber[t] * sizeof(double));
            // Compute the entropy of the reference image
            double referenceEntropy = 0;
            for (int r = 0; r < referenceBinNumber[t]; ++r) {
                const double valPro = jointHistoProPtr[referenceBinNumber[t] * floatingBinNumber[t] + r];
                if (valPro > 0) {
                    const double valLog = log(valPro);
                    referenceEntropy -= valPro * valLog;
                    jointHistoLogPtr[referenceBinNumber[t] * floatingBinNumber[t] + r] = valLog;
                }
            }
            entropyValues[t][0] = referenceEntropy;
            // Compute the entropy of the warped floating image
            double warpedEntropy = 0;
            for (int f = 0; f < floatingBinNumber[t]; ++f) {
                const double valPro = jointHistoProPtr[referenceBinNumber[t] * floatingBinNumber[t] + referenceBinNumber[t] + f];
                if (valPro > 0) {
                    const double valLog = log(valPro);
                    warpedEntropy -= valPro * valLog;
                    jointHistoLogPtr[referenceBinNumber[t] * floatingBinNumber[t] + referenceBinNumber[t] + f] = valLog;
                }
            }
            entropyValues[t][1] = warpedEntropy;
            // Compute the joint entropy
            double jointEntropy = 0;
            for (int i = 0; i < referenceBinNumber[t] * floatingBinNumber[t]; ++i) {
                const double valPro = jointHistoProPtr[i];
                if (valPro > 0) {
                    const double valLog = log(valPro);
                    jointEntropy -= valPro * valLog;
                    jointHistoLogPtr[i] = valLog;
                }
            }
            entropyValues[t][2] = jointEntropy;
        } // if active time point
    } // iterate over all time point in the reference image
}
/* *************************************************************** */
static double GetSimilarityMeasureValue(const nifti_image *referenceImage,
                                        const nifti_image *warpedImage,
                                        const double *timePointWeights,
                                        const int referenceTimePoints,
                                        const unsigned short *referenceBinNumber,
                                        const unsigned short *floatingBinNumber,
                                        const unsigned short *totalBinNumber,
                                        double **jointHistogramLog,
                                        double **jointHistogramPro,
                                        double **entropyValues,
                                        const int *referenceMask,
                                        const bool approximation) {
    std::visit([&](auto&& refImgDataType) {
        using RefImgDataType = std::decay_t<decltype(refImgDataType)>;
        reg_getNmiValue<RefImgDataType>(referenceImage,
                                        warpedImage,
                                        timePointWeights,
                                        referenceTimePoints,
                                        referenceBinNumber,
                                        floatingBinNumber,
                                        totalBinNumber,
                                        jointHistogramLog,
                                        jointHistogramPro,
                                        entropyValues,
                                        referenceMask,
                                        approximation);
    }, NiftiImage::getFloatingDataType(referenceImage));

    double nmi = 0;
    for (int t = 0; t < referenceTimePoints; ++t) {
        if (timePointWeights[t] > 0)
            nmi += timePointWeights[t] * (entropyValues[t][0] + entropyValues[t][1]) / entropyValues[t][2];
    }
    return nmi;
}
/* *************************************************************** */
double reg_nmi::GetSimilarityMeasureValueFw() {
    return ::GetSimilarityMeasureValue(this->referenceImage,
                                       this->warpedImage,
                                       this->timePointWeights,
                                       this->referenceTimePoints,
                                       this->referenceBinNumber,
                                       this->floatingBinNumber,
                                       this->totalBinNumber,
                                       this->jointHistogramLog,
                                       this->jointHistogramPro,
                                       this->entropyValues,
                                       this->referenceMask,
                                       this->approximatePw);
}
/* *************************************************************** */
double reg_nmi::GetSimilarityMeasureValueBw() {
    return ::GetSimilarityMeasureValue(this->floatingImage,
                                       this->warpedImageBw,
                                       this->timePointWeights,
                                       this->referenceTimePoints,
                                       this->floatingBinNumber,
                                       this->referenceBinNumber,
                                       this->totalBinNumber,
                                       this->jointHistogramLogBw,
                                       this->jointHistogramProBw,
                                       this->entropyValuesBw,
                                       this->floatingMask,
                                       this->approximatePw);
}
/* *************************************************************** */
template <class DataType>
static void reg_getVoxelBasedNmiGradient2d(const nifti_image *referenceImage,
                                           const nifti_image *warpedImage,
                                           const unsigned short *referenceBinNumber,
                                           const unsigned short *floatingBinNumber,
                                           const double *const *jointHistogramLog,
                                           const double *const *entropyValues,
                                           const nifti_image *warpedGradient,
                                           nifti_image *measureGradientImage,
                                           const int *referenceMask,
                                           const int currentTimePoint,
                                           const double timePointWeight) {
#ifdef WIN32
    long i;
    const long voxelNumber = (long)NiftiImage::calcVoxelNumber(referenceImage, 2);
#else
    size_t i;
    const size_t voxelNumber = NiftiImage::calcVoxelNumber(referenceImage, 2);
#endif
    // Pointers to the image data
    const DataType *refImagePtr = static_cast<DataType*>(referenceImage->data);
    const DataType *refPtr = &refImagePtr[currentTimePoint * voxelNumber];
    const DataType *warImagePtr = static_cast<DataType*>(warpedImage->data);
    const DataType *warPtr = &warImagePtr[currentTimePoint * voxelNumber];

    // Pointers to the spatial gradient of the warped image
    const DataType *warGradPtrX = static_cast<DataType*>(warpedGradient->data);
    const DataType *warGradPtrY = &warGradPtrX[voxelNumber];

    // Pointers to the measure of similarity gradient
    DataType *measureGradPtrX = static_cast<DataType*>(measureGradientImage->data);
    DataType *measureGradPtrY = &measureGradPtrX[voxelNumber];

    // Create pointers to the current joint histogram
    const double *logHistoPtr = jointHistogramLog[currentTimePoint];
    const double *entropyPtr = entropyValues[currentTimePoint];
    const double nmi = (entropyPtr[0] + entropyPtr[1]) / entropyPtr[2];
    const size_t referenceOffset = referenceBinNumber[currentTimePoint] * floatingBinNumber[currentTimePoint];
    const size_t floatingOffset = referenceOffset + referenceBinNumber[currentTimePoint];

    // Iterate over all voxel
#ifdef _OPENMP
#pragma omp parallel for default(none) \
    shared(voxelNumber,referenceMask,refPtr,warPtr,referenceBinNumber,floatingBinNumber, \
    logHistoPtr,referenceOffset,floatingOffset,measureGradPtrX,measureGradPtrY, \
    warGradPtrX,warGradPtrY,entropyPtr,nmi,currentTimePoint,timePointWeight)
#endif // _OPENMP
    for (i = 0; i < voxelNumber; ++i) {
        // Check if the voxel belongs to the image mask
        if (referenceMask[i] > -1) {
            DataType refValue = refPtr[i], warValue = warPtr[i];
            if (refValue == refValue && warValue == warValue) {
                DataType gradX = warGradPtrX[i], gradY = warGradPtrY[i];
                double jointDeriv[2]{}, refDeriv[2]{}, warDeriv[2]{};
                for (int r = int(refValue - 1.f); r < int(refValue + 3.f); ++r) {
                    if (-1 < r && r < referenceBinNumber[currentTimePoint]) {
                        for (int w = int(warValue - 1.f); w < int(warValue + 3.f); ++w) {
                            if (-1 < w && w < floatingBinNumber[currentTimePoint]) {
                                const double common = GetBasisSplineValue<double>(refValue - r) *
                                    GetBasisSplineDerivativeValue<double>(warValue - w);
                                const double jointLog = logHistoPtr[r + w * referenceBinNumber[currentTimePoint]];
                                const double refLog = logHistoPtr[r + referenceOffset];
                                const double warLog = logHistoPtr[w + floatingOffset];
                                if (gradX == gradX) {
                                    jointDeriv[0] += common * gradX * jointLog;
                                    refDeriv[0] += common * gradX * refLog;
                                    warDeriv[0] += common * gradX * warLog;
                                }
                                if (gradY == gradY) {
                                    jointDeriv[1] += common * gradY * jointLog;
                                    refDeriv[1] += common * gradY * refLog;
                                    warDeriv[1] += common * gradY * warLog;
                                }
                            }
                        }
                    }
                }
                measureGradPtrX[i] += static_cast<DataType>(timePointWeight * (refDeriv[0] + warDeriv[0] -
                                                                               nmi * jointDeriv[0]) / (entropyPtr[2] * entropyPtr[3]));
                measureGradPtrY[i] += static_cast<DataType>(timePointWeight * (refDeriv[1] + warDeriv[1] -
                                                                               nmi * jointDeriv[1]) / (entropyPtr[2] * entropyPtr[3]));
            }// Check that the values are defined
        } // mask
    } // loop over all voxel
}
/* *************************************************************** */
#ifdef __GNUC__
/// [leukoquant] What reg_getVoxelBasedNmiGradient3d needs for every voxel of one time point
struct NmiGradient {
    const float *reference, *warped, *gradient[3];
    float *measure[3];
    const int *mask;
    int referenceBins, floatingBins;
    const double *jointLog, *referenceLog, *warpedLog;
    double nmi, normaliser, weight;     // normaliser: joint entropy times number of voxels
};
/// The voxels [begin, end) of reg_getVoxelBasedNmiGradient3d with the same sums in the same order: the three directions of the
/// gradient are computed side by side, and the spline is evaluated once per bin instead of once per pair of bins.
NR_CPU_CLONES static void NmiGradientVoxels(const NmiGradient& in, const size_t begin, const size_t end) {
    typedef double Directions __attribute__((vector_size(32)));     // x, y, z and one that stays 0
    for (size_t i = begin; i < end; ++i) {
        if (in.mask[i] < 0) continue;
        const float refValue = in.reference[i], warValue = in.warped[i];
        if (refValue != refValue || warValue != warValue) continue;
        // A direction without a gradient does not contribute
        const float x = in.gradient[0][i], y = in.gradient[1][i], z = in.gradient[2][i];
        const Directions gradient = { x == x ? x : 0., y == y ? y : 0., z == z ? z : 0., 0. };
        if (gradient[0] == 0 && gradient[1] == 0 && gradient[2] == 0) continue;     // would add 0
        const int firstW = int(warValue - 1.f), lastW = int(warValue + 3.f);
        double warDerivative[8];
        for (int w = firstW; w < lastW; ++w) warDerivative[w - firstW] = GetBasisSplineDerivativeValue<double>(warValue - w);
        Directions jointDeriv{}, refDeriv{}, warDeriv{};
        for (int r = int(refValue - 1.f); r < int(refValue + 3.f); ++r) {
            if (r < 0 || r >= in.referenceBins) continue;
            const double refBasis = GetBasisSplineValue<double>(refValue - r), refLog = in.referenceLog[r];
            for (int w = firstW; w < lastW; ++w) {
                if (w < 0 || w >= in.floatingBins) continue;
                const Directions common = refBasis * warDerivative[w - firstW] * gradient;
                refDeriv += common * refLog;
                warDeriv += common * in.warpedLog[w];
                jointDeriv += common * in.jointLog[r + w * in.referenceBins];
            }
        }
        const Directions value = in.weight * (refDeriv + warDeriv - in.nmi * jointDeriv) / in.normaliser;
        for (int axis = 0; axis < 3; ++axis) in.measure[axis][i] += static_cast<float>(value[axis]);
    }
}
#if defined(__x86_64__)
#define NR_FAST_NMI_GRADIENT
#define NR_AVX_INLINE_NMI static inline __attribute__((always_inline, target("avx")))
NR_AVX_INLINE_NMI __m256d Absolute(const __m256d x) { return _mm256_andnot_pd(_mm256_set1_pd(-0.), x); }
NR_AVX_INLINE_NMI __m256d Below(const __m256d x, const double limit) { return _mm256_cmp_pd(x, _mm256_set1_pd(limit), _CMP_LT_OQ); }
/// GetBasisSplineValue<double> of four numbers
NR_AVX_INLINE_NMI __m256d BasisSplineValues(const __m256d origX) {
    const __m256d x = Absolute(origX), far = _mm256_sub_pd(x, _mm256_set1_pd(2));
    const __m256d nearFactor = _mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(.5), x), _mm256_set1_pd(1));
    const __m256d nearValue = _mm256_add_pd(_mm256_set1_pd(2.f / 3.f), _mm256_mul_pd(_mm256_mul_pd(nearFactor, x), x));
    const __m256d negative = _mm256_xor_pd(far, _mm256_set1_pd(-0.));
    const __m256d farValue = _mm256_div_pd(_mm256_mul_pd(_mm256_mul_pd(negative, far), far), _mm256_set1_pd(6));
    return _mm256_and_pd(_mm256_blendv_pd(farValue, nearValue, Below(x, 1)), Below(x, 2));
}
/// GetBasisSplineDerivativeValue<double> of four numbers
NR_AVX_INLINE_NMI __m256d BasisSplineDerivatives(const __m256d origX) {
    const __m256d x = Absolute(origX), far = _mm256_sub_pd(x, _mm256_set1_pd(2)), sign = _mm256_and_pd(origX, _mm256_set1_pd(-0.));
    const __m256d nearValue = _mm256_mul_pd(_mm256_sub_pd(_mm256_mul_pd(_mm256_set1_pd(1.5), x), _mm256_set1_pd(2)), origX);
    const __m256d farValue = _mm256_xor_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(-.5), far), far), sign);
    return _mm256_and_pd(_mm256_blendv_pd(farValue, nearValue, Below(x, 1)), Below(x, 2));
}
/// NmiGradientVoxels written out for AVX: the spline is evaluated for four bins at once, and the 4 x 4 pairs of bins are a loop of
/// fixed length. Voxels that meet other than four existing bins per image are left to NmiGradientVoxels.
__attribute__((target("avx"))) static void NmiGradientVoxelsAvx(const NmiGradient& in, const size_t begin, const size_t end) {
    const __m128 steps = _mm_setr_ps(0, 1, 2, 3);
    const __m256d weight = _mm256_set1_pd(in.weight), nmi = _mm256_set1_pd(in.nmi), normaliser = _mm256_set1_pd(in.normaliser);
    for (size_t i = begin; i < end; ++i) {
        if (in.mask[i] < 0) continue;
        const float refValue = in.reference[i], warValue = in.warped[i];
        if (refValue != refValue || warValue != warValue) continue;
        // A direction without a gradient does not contribute: 0 instead of NaN
        const __m128 direction = _mm_setr_ps(in.gradient[0][i], in.gradient[1][i], in.gradient[2][i], 0);
        const __m128 defined = _mm_and_ps(direction, _mm_cmpord_ps(direction, direction));
        if (_mm_movemask_ps(_mm_cmpneq_ps(defined, _mm_setzero_ps())) == 0) continue;     // would add 0
        const int firstR = int(refValue - 1.f), firstW = int(warValue - 1.f);
        if (firstR < 0 || int(refValue + 3.f) != firstR + 4 || firstR + 4 > in.referenceBins ||
            firstW < 0 || int(warValue + 3.f) != firstW + 4 || firstW + 4 > in.floatingBins) {
            NmiGradientVoxels(in, i, i + 1);
            continue;
        }
        const auto distances = [&](const float value, const int first) __attribute__((always_inline, target("avx"))) {
            return _mm256_cvtps_pd(_mm_sub_ps(_mm_set1_ps(value), _mm_add_ps(_mm_set1_ps(float(first)), steps)));
        };
        const __m256d gradient = _mm256_cvtps_pd(defined), derivative = BasisSplineDerivatives(distances(warValue, firstW));
        alignas(32) double basis[4], pair[4][4];
        _mm256_store_pd(basis, BasisSplineValues(distances(refValue, firstR)));
        for (int r = 0; r < 4; ++r) _mm256_store_pd(pair[r], _mm256_mul_pd(_mm256_broadcast_sd(basis + r), derivative));
        const double *const refLog = in.referenceLog + firstR, *const warLog = in.warpedLog + firstW;
        const double *const jointLog = in.jointLog + firstR + size_t(firstW) * in.referenceBins;
        __m256d jointDeriv = _mm256_setzero_pd(), refDeriv = jointDeriv, warDeriv = jointDeriv;
        for (int r = 0; r < 4; ++r) {
            const __m256d rowLog = _mm256_broadcast_sd(refLog + r);
            for (int w = 0; w < 4; ++w) {
                const __m256d common = _mm256_mul_pd(_mm256_broadcast_sd(&pair[r][w]), gradient);
                refDeriv = _mm256_add_pd(refDeriv, _mm256_mul_pd(common, rowLog));
                warDeriv = _mm256_add_pd(warDeriv, _mm256_mul_pd(common, _mm256_broadcast_sd(warLog + w)));
                jointDeriv = _mm256_add_pd(jointDeriv, _mm256_mul_pd(common, _mm256_broadcast_sd(jointLog + r + size_t(w) * in.referenceBins)));
            }
        }
        const __m256d sum = _mm256_sub_pd(_mm256_add_pd(refDeriv, warDeriv), _mm256_mul_pd(nmi, jointDeriv));
        alignas(16) float value[4];
        _mm_store_ps(value, _mm256_cvtpd_ps(_mm256_div_pd(_mm256_mul_pd(weight, sum), normaliser)));
        for (int axis = 0; axis < 3; ++axis) in.measure[axis][i] += value[axis];
    }
}
#endif
#endif
/* *************************************************************** */
template <class DataType>
static void reg_getVoxelBasedNmiGradient3d(const nifti_image *referenceImage,
                                           const nifti_image *warpedImage,
                                           const unsigned short *referenceBinNumber,
                                           const unsigned short *floatingBinNumber,
                                           const double *const *jointHistogramLog,
                                           const double *const *entropyValues,
                                           const nifti_image *warpedGradient,
                                           nifti_image *measureGradientImage,
                                           const int *referenceMask,
                                           const int currentTimePoint,
                                           const double timePointWeight) {
#ifdef WIN32
    long i;
    const long voxelNumber = (long)NiftiImage::calcVoxelNumber(referenceImage, 3);
#else
    size_t i;
    const size_t voxelNumber = NiftiImage::calcVoxelNumber(referenceImage, 3);
#endif
    // Pointers to the image data
    const DataType *refImagePtr = static_cast<DataType*>(referenceImage->data);
    const DataType *refPtr = &refImagePtr[currentTimePoint * voxelNumber];
    const DataType *warImagePtr = static_cast<DataType*>(warpedImage->data);
    const DataType *warPtr = &warImagePtr[currentTimePoint * voxelNumber];

    // Pointers to the spatial gradient of the warped image
    const DataType *warGradPtrX = static_cast<DataType*>(warpedGradient->data);
    const DataType *warGradPtrY = &warGradPtrX[voxelNumber];
    const DataType *warGradPtrZ = &warGradPtrY[voxelNumber];

    // Pointers to the measure of similarity gradient
    DataType *measureGradPtrX = static_cast<DataType*>(measureGradientImage->data);
    DataType *measureGradPtrY = &measureGradPtrX[voxelNumber];
    DataType *measureGradPtrZ = &measureGradPtrY[voxelNumber];

    // Create pointers to the current joint histogram
    const double *logHistoPtr = jointHistogramLog[currentTimePoint];
    const double *entropyPtr = entropyValues[currentTimePoint];
    const double nmi = (entropyPtr[0] + entropyPtr[1]) / entropyPtr[2];
    const size_t referenceOffset = referenceBinNumber[currentTimePoint] * floatingBinNumber[currentTimePoint];
    const size_t floatingOffset = referenceOffset + referenceBinNumber[currentTimePoint];
#ifdef __GNUC__
    if constexpr (std::is_same_v<DataType, float>) {
        if (NiftyReg::Cpu::IsOptimised()) {
            const NmiGradient in{ refPtr, warPtr, { warGradPtrX, warGradPtrY, warGradPtrZ }, { measureGradPtrX, measureGradPtrY, measureGradPtrZ },
                referenceMask, referenceBinNumber[currentTimePoint], floatingBinNumber[currentTimePoint],
                logHistoPtr, logHistoPtr + referenceOffset, logHistoPtr + floatingOffset, nmi, entropyPtr[2] * entropyPtr[3], timePointWeight };
            const size_t slice = size_t(referenceImage->nx) * referenceImage->ny;
            auto *compute = NmiGradientVoxels;
#ifdef NR_FAST_NMI_GRADIENT
            if (__builtin_cpu_supports("avx")) compute = NmiGradientVoxelsAvx;
#endif
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int z = 0; z < referenceImage->nz; ++z)
                compute(in, z * slice, (z + 1) * slice);
            return;
        }
    }
#endif
    // Iterate over all voxel
#ifdef _OPENMP
#pragma omp parallel for default(none) \
    shared(voxelNumber,referenceMask,refPtr,warPtr,referenceBinNumber,floatingBinNumber, \
    logHistoPtr,referenceOffset,floatingOffset,measureGradPtrX,measureGradPtrY,measureGradPtrZ, \
    warGradPtrX,warGradPtrY,warGradPtrZ,entropyPtr,nmi,currentTimePoint,timePointWeight)
#endif // _OPENMP
    for (i = 0; i < voxelNumber; ++i) {
        // Check if the voxel belongs to the image mask
        if (referenceMask[i] > -1) {
            DataType refValue = refPtr[i], warValue = warPtr[i];
            if (refValue == refValue && warValue == warValue) {
                DataType gradX = warGradPtrX[i], gradY = warGradPtrY[i], gradZ = warGradPtrZ[i];
                double jointDeriv[3]{}, refDeriv[3]{}, warDeriv[3]{};
                for (int r = int(refValue - 1.f); r < int(refValue + 3.f); ++r) {
                    if (-1 < r && r < referenceBinNumber[currentTimePoint]) {
                        for (int w = int(warValue - 1.f); w < int(warValue + 3.f); ++w) {
                            if (-1 < w && w < floatingBinNumber[currentTimePoint]) {
                                const double common = GetBasisSplineValue<double>(refValue - r) *
                                    GetBasisSplineDerivativeValue<double>(warValue - w);
                                const double jointLog = logHistoPtr[r + w * referenceBinNumber[currentTimePoint]];
                                const double refLog = logHistoPtr[r + referenceOffset];
                                const double warLog = logHistoPtr[w + floatingOffset];
                                if (gradX == gradX) {
                                    refDeriv[0] += common * gradX * refLog;
                                    warDeriv[0] += common * gradX * warLog;
                                    jointDeriv[0] += common * gradX * jointLog;
                                }
                                if (gradY == gradY) {
                                    refDeriv[1] += common * gradY * refLog;
                                    warDeriv[1] += common * gradY * warLog;
                                    jointDeriv[1] += common * gradY * jointLog;
                                }
                                if (gradZ == gradZ) {
                                    refDeriv[2] += common * gradZ * refLog;
                                    warDeriv[2] += common * gradZ * warLog;
                                    jointDeriv[2] += common * gradZ * jointLog;
                                }
                            }
                        }
                    }
                }
                measureGradPtrX[i] += static_cast<DataType>(timePointWeight * (refDeriv[0] + warDeriv[0] -
                                                                               nmi * jointDeriv[0]) / (entropyPtr[2] * entropyPtr[3]));
                measureGradPtrY[i] += static_cast<DataType>(timePointWeight * (refDeriv[1] + warDeriv[1] -
                                                                               nmi * jointDeriv[1]) / (entropyPtr[2] * entropyPtr[3]));
                measureGradPtrZ[i] += static_cast<DataType>(timePointWeight * (refDeriv[2] + warDeriv[2] -
                                                                               nmi * jointDeriv[2]) / (entropyPtr[2] * entropyPtr[3]));
            }// Check that the values are defined
        } // mask
    } // loop over all voxel
}
/* *************************************************************** */
static void GetVoxelBasedSimilarityMeasureGradient(const nifti_image *referenceImage,
                                                   const nifti_image *warpedImage,
                                                   const unsigned short *referenceBinNumber,
                                                   const unsigned short *floatingBinNumber,
                                                   const double *const *jointHistogramLog,
                                                   const double *const *entropyValues,
                                                   const nifti_image *warpedGradient,
                                                   nifti_image *voxelBasedGradient,
                                                   const int *referenceMask,
                                                   const int currentTimePoint,
                                                   const double timePointWeight) {
    std::visit([&](auto&& refImgDataType) {
        using RefImgDataType = std::decay_t<decltype(refImgDataType)>;
        auto GetVoxelBasedNmiGradient = referenceImage->nz > 1 ? reg_getVoxelBasedNmiGradient3d<RefImgDataType> : reg_getVoxelBasedNmiGradient2d<RefImgDataType>;
        GetVoxelBasedNmiGradient(referenceImage,
                                 warpedImage,
                                 referenceBinNumber,
                                 floatingBinNumber,
                                 jointHistogramLog,
                                 entropyValues,
                                 warpedGradient,
                                 voxelBasedGradient,
                                 referenceMask,
                                 currentTimePoint,
                                 timePointWeight);
    }, NiftiImage::getFloatingDataType(referenceImage));
}
/* *************************************************************** */
void reg_nmi::GetVoxelBasedSimilarityMeasureGradientFw(int currentTimePoint) {
    // Call compute similarity measure to calculate joint histogram
    this->GetSimilarityMeasureValue();

    ::GetVoxelBasedSimilarityMeasureGradient(this->referenceImage,
                                             this->warpedImage,
                                             this->referenceBinNumber,
                                             this->floatingBinNumber,
                                             this->jointHistogramLog,
                                             this->entropyValues,
                                             this->warpedGradient,
                                             this->voxelBasedGradient,
                                             this->referenceMask,
                                             currentTimePoint,
                                             this->timePointWeights[currentTimePoint]);
}
/* *************************************************************** */
void reg_nmi::GetVoxelBasedSimilarityMeasureGradientBw(int currentTimePoint) {
    ::GetVoxelBasedSimilarityMeasureGradient(this->floatingImage,
                                             this->warpedImageBw,
                                             this->floatingBinNumber,
                                             this->referenceBinNumber,
                                             this->jointHistogramLogBw,
                                             this->entropyValuesBw,
                                             this->warpedGradientBw,
                                             this->voxelBasedGradientBw,
                                             this->floatingMask,
                                             currentTimePoint,
                                             this->timePointWeights[currentTimePoint]);
}
/* *************************************************************** */
