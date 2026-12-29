# NiftySeg

- `source_latest/` — the source: `KCL-BMEIS/NiftySeg`, commit `16cf563`, with the changes below.
- `bin/` — the programs built from it. `BaMoS_WMH_200826_local.sh` uses `seg_maths`. `SHA256SUMS` identifies them.
- `build_niftyseg.sh` — builds them.

## Changes to the original

All are marked `[leukoquant patch]` or `[leukoquant]` in the source. The output of the original commands stays the same bit for bit for images without missing values.

- The image headers are those of NiftyReg, so that GIF can link against both.
- The tissue segmentation (`seg_EM`) has a faster version, which GIF uses, and leaves out voxels without a value (NaN or infinite).
- `seg_maths` is faster, above all its distance maps, and has two additions: `-batch` runs many commands, one per line, in one program that keeps the images in
  memory; `-euclim <d>` calculates distances only up to `d`. The BaMoS script uses both.

## Building

```
JOBS=4 ./build_niftyseg.sh <install_prefix>
```

This builds the NiftyReg of `../niftyreg` first, because NiftySeg uses its image headers, then NiftySeg, and runs the test of the distance maps. It
needs CMake 3.18, zlib and GCC 9 or later. The programs in `bin/` were built with GCC 9.2 and run in the containers of LeukoQuant.

## Licence

`source_latest/LICENSE.txt` (3-clause BSD, University College London). The programs also contain NiftyReg (`../niftyreg/source/LICENSE.txt`), Eigen
(Mozilla Public License 2.0, source in `../niftyreg/source/third-party/Eigen`), libdeflate (`../bamos/source/libdeflate/COPYING`) and libpng
(`../niftyreg/source/reg-io/png/lpng/LICENSE`).
