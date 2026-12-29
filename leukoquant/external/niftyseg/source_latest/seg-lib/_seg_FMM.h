#pragma once

#include "NiftySegWinExportHeader.h"
#include <map>
#include "_seg_common.h"

NIFTYSEG_WINEXPORT void FMM(bool *Seeds,
         segPrecisionTYPE *SpeedI,
         segPrecisionTYPE * GeoTime,
         segPrecisionTYPE Max,
         int * Long_2_Short_Indices,
         int * Short_2_Long_Indices,
         ImageSize * CurrSizes);

// [leukoquant] Limit: 0, or a small whole number to get the distances limited to -Limit ... Limit, which is much faster
// (only without speeds; see March in _seg_fast_marching.h).
NIFTYSEG_WINEXPORT float * DoubleEuclideanDistance_3D(bool *Lable, float * speedptr,
                                   ImageSize * CurrSizes, float Limit=0);

NIFTYSEG_WINEXPORT segPrecisionTYPE CalcGeoTime(int index,
                             segPrecisionTYPE *GeoTime,
                             segPrecisionTYPE * SpeedI,
                             int * neighbour,
                             int * Short_2_Long_Indices,
                             segPrecisionTYPE Max);

NIFTYSEG_WINEXPORT segPrecisionTYPE CalcGeoTime_long(long index,
                                  segPrecisionTYPE *GeoTime,
                                  segPrecisionTYPE SpeedI,
                                  int * neighbour,
                                  segPrecisionTYPE Max);

NIFTYSEG_WINEXPORT void TransformGeoTime(segPrecisionTYPE *GeoTime,
                      segPrecisionTYPE MaxGeoTime,
                      int * L2S,
                      int * S2L,
                      ImageSize * CurrSizes);
