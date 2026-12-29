// [leukoquant] Loops over whole images for seg_maths, written so that the compiler can use vector instructions: the size and
// the addresses are read once, not once per voxel. Same results as the loops they replace.
#pragma once

#include <algorithm>
#include <vector>

namespace seg_image_loops
{

template <class Size>
inline long NumberOfValues(const Size * Image)
{
    return (long)(Image->xsize * Image->ysize * Image->zsize * Image->tsize * Image->usize);
}

// Current buffer -> Operation(value) in the other buffer, which becomes the current one.
template <class Value, class Size, class Function>
inline void Apply(Value ** Buffers, int & Current, const Size * Image, Function Operation)
{
    const long Number = NumberOfValues(Image);
    const Value * __restrict__ From = Buffers[Current];
    Value * __restrict__ To = Buffers[Current ? 0 : 1];
    for (long i = 0; i < Number; i++)
        To[i] = Operation(From[i]);
    Current = Current ? 0 : 1;
}

// The same with a second image: Operation(value, value of Other).
template <class Value, class Size, class Function>
inline void Apply(Value ** Buffers, int & Current, const Size * Image, const Value * Other, Function Operation)
{
    const long Number = NumberOfValues(Image);
    const Value * __restrict__ From = Buffers[Current];
    Value * __restrict__ To = Buffers[Current ? 0 : 1];
    for (long i = 0; i < Number; i++)
        To[i] = Operation(From[i], Other[i]);
    Current = Current ? 0 : 1;
}

inline void KeepLarger(float * __restrict__ Largest, const float * __restrict__ Values, long Number)
{
    for (long i = 0; i < Number; i++)
        Largest[i] = Values[i] > Largest[i] ? Values[i] : Largest[i];
}

// Dillate of _seg_tools: along x, then y, then z, every voxel gets the largest value at most Kernel voxels away. The
// values are compared in the same order, so equal ones (0 and -0) and NaN give the same result too.
template <class Size>
inline void Dilate(float * Image, int Kernel, const Size * ImageSize)
{
    const long Dim[3] = {(long)ImageSize->xsize, (long)ImageSize->ysize, (long)ImageSize->zsize};
    const long Volume = Dim[0] * Dim[1] * Dim[2], Reach = Kernel;
    std::vector<float> Buffer(Volume);
    for (long t = 0; t < (long)ImageSize->tsize; t++)
    {
        float * Values = Image + t * Volume;
        long Step = 1;                                   // from a voxel to the next one along the axis
        for (int Axis = 0; Axis < 3; Step *= Dim[Axis++])
        {
            std::fill(Buffer.begin(), Buffer.end(), (float)-1e32);
            const long Length = Dim[Axis];
            for (long Start = 0; Start < Volume; Start += Step * Length)
            {
                if (Axis == 0)                           // a row at a time
                {
                    for (long Shift = -Reach; Shift <= Reach; Shift++)
                    {
                        const long First = std::max(0L, -Shift), Last = std::min(Length, Length - Shift);
                        if (First < Last)
                            KeepLarger(&Buffer[Start + First], Values + Start + First + Shift, Last - First);
                    }
                    continue;
                }
                for (long p = 0; p < Length; p++)        // all voxels at position p of the axis at a time
                    for (long Shift = -std::min(Reach, p); Shift <= std::min(Reach, Length - 1 - p); Shift++)
                        KeepLarger(&Buffer[Start + p * Step], Values + Start + (p + Shift) * Step, Step);
            }
            std::copy(Buffer.begin(), Buffer.end(), Values);
        }
    }
}

}  // namespace seg_image_loops
