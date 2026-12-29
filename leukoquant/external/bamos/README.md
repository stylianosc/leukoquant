# BaMoS

BaMoS (Bayesian Model Selection) finds white matter hyperintensities in a T1 and a FLAIR scan. It models the intensities of both scans as
a mixture of Gaussian and uniform distributions, chooses the number of components from the data, and takes the lesions from the components
that do not fit healthy tissue.

- `source/` — the source of `Seg_BiASM` (the mixture model) and `Seg_Analysis` (the lesions). It is a version of NiftySeg 0.9.4 with these two
  programs, which NiftySeg itself does not have, and with the changes below.
- `bin/` — the two programs built from it. `SHA256SUMS` identifies them.
- `build_bamos.sh` — builds them and runs their tests.
- `scripts/` — `BaMoS_WMH_200826_local.sh`, which `bamos_workflow.smk` runs for each subject, and the corrections that follow it. The script also uses
  `seg_maths` (`../niftyseg`) and the registration programs of `../niftyreg`.
- `ICBM_Priors/` — the template and the tissue priors that the script registers to the T1.

## Changes to the original

All are marked `[leukoquant]` in the source.

- **Errors corrected**, results change:
  - The sums over neighbouring voxels in the Markov random field divided by the voxel size of the wrong axis for two of the three axes. This
    matters only for voxels that are not cubic. `BAMOS_ORIGINAL_MRF_SPACING=1` in the environment restores the original.
  - The k-means step that splits a uniform distribution could go round in circles. Only then it is repeated with sums in double precision.
  - The variances of the texture statistics in the lesion text file were added to memory that had not been set to 0.
- **Speed and memory**: the same calculations with less work, so the images stay the same bit for bit.
- **Threads**: `OMP_NUM_THREADS` threads share the loops over the voxels in `Seg_BiASM`. The result does not depend on their number.
- `-tempOutputs <prefix,...>` (both programs) does not write the images whose names start like this; `Seg_Analysis -keptOutputs <prefix,...>` compresses
  only the named ones. The script uses both for images that nothing reads.

The images are the same bit for bit only with the same mathematical library: the fast versions of `exp` and `log` give the results of glibc
2.36, the one in the container of LeukoQuant.

## Building

```
JOBS=4 ./build_bamos.sh <install_prefix>
```

It needs CMake 3.18, zlib and GCC 9 or later. The tests compare every changed function with the original one, bit for bit. `TESTS=all` also tries every
one of the 2^32 values of a 32-bit number in `exp` and `log` (about an hour). The programs in `bin/` were built with GCC 9.2 and run in
the container of LeukoQuant; on another system they need a libstdc++ of GCC 9 or later.

## Licence

See `NOTICE`.
