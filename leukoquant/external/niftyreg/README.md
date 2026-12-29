# NiftyReg

- `source/` — the source: `KCL-BMEIS/niftyreg`, `master` branch, commit `ff64b664`, CPU part only, with the changes below.
- `cpu/bin/` — `reg_aladin` (rigid and affine registration), `reg_f3d` (non-rigid registration), `reg_resample` and
  `reg_transform` (inverts matrices, combines transformations, writes deformation fields) built from it.
- `build_niftyreg.sh` — builds all programs of `source/`. `../gif/build_gif.sh` calls it.

## Changes to the original

All are marked `[leukoquant patch]` or `[leukoquant]` in the source.

- **Speed**: the same calculations with less work, so the output stays the same bit for bit (`../gif/README.md` lists the main changes).
- **Errors corrected**: missing virtual destructors of `reg_aladin` and `InterfaceOptimiser`, and a null pointer when the first
  evaluation of a non-rigid registration finds a folded deformation.
- **Left out**: the CUDA and OpenCL code, and the inversion of a deformation field (`reg_transform -invNrr`, except for velocity fields). The
  inversion contains code of the GNU Scientific Library, whose licence, the GPL, cannot be combined with that of GIF. LeukoQuant
  does not use it.
- `reg_aladin`, `reg_f3d` and `reg_resample` accept `-platf 0` (the CPU); `-platf 1` prints a warning and runs on the CPU as well.
- `nifti1_io.h`, `nifti1.h` and `znzlib.h` can be included together with those of NiftySeg.

One core, median of 5 pairs of T1 (or FLAIR and T1) scans of about 1 mm; the output is identical in all of them:

| Program | Step | Original | This version |
|---|---|---|---|
| `reg_aladin -rigOnly` | FLAIR to T1 | 96 s | 11 s |
| `reg_aladin` | T1 to the T1 of another person | 116 s | 14 s |
| `reg_f3d` | the same, non-rigid | 256 s | 82 s |
| `reg_resample` | applying that transformation | 3.2 s | 2.3 s |

## Building

```
JOBS=4 ./build_niftyreg.sh <install_prefix>
```

It needs CMake 3.18 and GCC 9 or later. The programs in `cpu/bin/` were built with GCC 9.2 and run in the containers of LeukoQuant; on another
system they need a libstdc++ of GCC 9 or later.

## Licence

`source/LICENSE.txt` (3-clause BSD, University College London and the NiftyReg developers) applies to `source/` and `cpu/bin/`. The programs
also contain Eigen (Mozilla Public License 2.0, source in `source/third-party/Eigen`), libdeflate (`source/reg-io/libdeflate/COPYING`) and libpng
(`source/reg-io/png/lpng/LICENSE`).
