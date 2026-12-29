// Divisors of the six neighbour terms of the MRF sums (TreeEM::GetSumNeighboursNormResp_bis), shared by the loop
// and its test so that they cannot drift apart.
#ifndef _BAMOS_MRF_DISTANCE_H
#define _BAMOS_MRF_DISTANCE_H

#include <cstdlib>
#include <cstring>

namespace bamos {

// A neighbour's weight is divided by its distance, i.e. by the voxel size along the axis it lies on.
//
// The original program gets two of the three axes wrong. It stores the sizes twice per axis, {x,x,y,y,z,z}, but reads
// that array with the axis number (0,1,2) instead of the neighbour number (0..5), so it divides
//     x neighbours by the x size,  y neighbours by the x size (not y),  z neighbours by the y size (not z).
// With cubic voxels this makes no difference; with others it changes the segmentation.
//
// By default the true sizes are used. BAMOS_ORIGINAL_MRF_SPACING=1 brings the original's choice back, to reproduce
// results made with the original program.
inline bool original_mrf_spacing() {
    static const bool Original = [] {
        const char * e = std::getenv("BAMOS_ORIGINAL_MRF_SPACING");
        return e != NULL && std::strcmp(e, "1") == 0;
    }();
    return Original;
}

// Fills Div[2*d] (neighbour below along axis d) and Div[2*d+1] (neighbour above) from a NIfTI pixdim array
// (pixdim[1..3] = voxel size along x, y, z).
inline void mrf_distance_divisors(const float * pixdim, float Div[6], bool Original = original_mrf_spacing()) {
    const float Stored[6] = {pixdim[1], pixdim[1], pixdim[2], pixdim[2], pixdim[3], pixdim[3]};
    for (int d = 0; d < 3; d++) {
        const float Size = Original ? Stored[d] : Stored[2 * d];
        Div[2 * d] = Size;
        Div[2 * d + 1] = Size;
    }
}

}  // namespace bamos

#endif
