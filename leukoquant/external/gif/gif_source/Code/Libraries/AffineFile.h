// [leukoquant] An affine matrix as text, four rows of four numbers, that reads back (reg_tool_ReadAffineFile) as the same
// 32-bit numbers. GIF used to write 7 decimals: a run that started from saved transformations then placed the group mask with
// a slightly different matrix from the run that had saved them, and a few voxels of its result differed.
#pragma once

#include "nifti1_io.h"

#include <cstdio>
#include <limits>

// False if the file could not be written completely.
inline bool WriteAffineText(const mat44& matrix, const char *fileName) {
    FILE *file = std::fopen(fileName, "w");
    if (!file) return false;
    const int digits = std::numeric_limits<float>::max_digits10;    // significant digits that identify every float
    bool good = true;
    for (int i = 0; i < 4; ++i)
        good = std::fprintf(file, "%.*g %.*g %.*g %.*g\n", digits, matrix.m[i][0], digits, matrix.m[i][1],
                            digits, matrix.m[i][2], digits, matrix.m[i][3]) > 0 && good;
    return std::fclose(file) == 0 && good;
}
