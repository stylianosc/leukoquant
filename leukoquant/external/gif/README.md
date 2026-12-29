# GIF

GIF (Geodesic Information Flows) divides a T1-weighted brain scan into regions. It registers a set of labelled atlases to the scan,
combines their labels according to the local similarity, and refines the result with a tissue segmentation.

- `gif_source/` — the source: King's College London's GIF (`KCL-BMEIS/gif`, `main` branch, commit `9e194b52`) with the changes below.
- `bin_cpu/seg_GIF` — the program, for one or more CPU cores.
- `build_gif.sh` — builds it.
- `GIF_200826.sh` — the script that `gif_workflow.smk` runs.

## Changes to the original

All are marked `[leukoquant patch]` or `[leukoquant]` in the source.

- **Tissue segmentation**: it covers every tissue of the atlas. `-segmask 0` gives the original rule, the tissue classes above 4.
- **Masks TIV and Brain**: written with every result. Their labels follow from the names in the `labels.xml` of the atlas: TIV is everything
  inside the skull, Brain the same without the fluid around the brain.
- **Speed**: the same calculations with less work, see below.
- **Errors corrected**: a missing return value in `postprocessXML()`, which could stop the program, and a missing virtual destructor in
  NiftyReg, which damaged the memory.
- **Voxels without a value** (NaN or infinite) in the scan are left out of the registration, the similarity and the segmentation, and are background in
  the parcellation. In the original, one such voxel in the brain switched off the correction of the bias field in the whole image. Scans
  without them give the same result.
- **Options for values that were fixed**: `-segPT`.

With `-segmask 0` the parcellation and the segmentation are the same as those of the unmodified program, voxel for voxel (six whole
scans, with five atlas sets).

## Settings

Without options the program runs with King's own settings. Those that change the result:

| Option | Default | Meaning |
|---|---|---|
| `-regNMI` | off | Registration compares the images with NMI instead of LNCC |
| `-regBE` | 0.005 | Weight of the bending energy in the registration |
| `-regJL` | 0.0001 | Weight of the penalty on volume change (Jacobian) in the registration |
| `-temper` | 0.15 | Temperature of the label fusion: lower gives the most similar atlases more weight |
| `-lncc_ker` | -2.5 | Kernel of the local similarity in the label fusion; negative in mm, positive in voxels |
| `-segPT` | 0.2 | A voxel is segmented if the atlases give the tissues more than this probability |
| `-segmask` | 1 | 1: the tissue segmentation covers every tissue of the atlas; 0: the original rule |
| `-tivmask` | 1 | 1: TIV and Brain from the names of the labels; 0: from label 1 and from label 2 |

These only change the time, not the result; 0 selects the original code: `-regoptim`, `-regreuse`, `-segoptim`, `-readahead` (all 1).

## Speed

Every sum keeps its order and no operation is replaced by a merely similar one (no fused multiply-add, no approximations), so the output
stays the same bit for bit. The main changes:

- several voxels or nodes at a time (SIMD) in block matching, warping, composition of deformations, the similarity and its
  gradient, and the penalty terms, with versions for AVX2, AVX and older processors in one program, which picks one when it starts;
- the smoothed and halved copies of the scan and of each atlas are made once, not for every registration;
- a step of the optimiser stops as soon as it cannot improve the registration any more;
- label propagation calculates only the voxels that can get a label;
- the tissue segmentation passes over the memory fewer times;
- a second thread reads the next atlas and writes the results. Compressed files are read with libdeflate, and written with less
  compression: the same images in slightly larger files.

Whole scans with 101 atlases, one core of an Intel Xeon E3-1240 v3:

| | Original | This version |
|---|---|---|
| Time, median of 6 scans | 5 h 49 min | 35 min |
| Memory | 1.8 to 2.3 GB | 2.7 to 3.3 GB |

`GIF_PROFILE=1` in the environment prints at the end how long each stage took.

## Building

```
JOBS=4 ./build_gif.sh <install_prefix>
```

This builds the NiftyReg in `../niftyreg/source`, the NiftySeg in `../niftyseg/source_latest` and GIF, and runs the tests, which compare every changed
function with the original one, bit for bit. It needs CMake 3.18, zlib and GCC 9 or later. `bin_cpu/seg_GIF` was built with GCC 9.2 and runs in
the containers of LeukoQuant; on another system it needs a libstdc++ of GCC 9 or later.

`bin_cpu/SHA256SUMS` and `../niftyreg/cpu/bin/SHA256SUMS` identify the programs of this repository. A new build gives programs with the same
output, not the same bytes: the compiler draws a random number for every file.

## Licence

GIF is not covered by the licence of LeukoQuant. `gif_source/LICENSE` applies to `gif_source/` and to `bin_cpu/seg_GIF`: the Apache License 2.0 with
the Commons Clause, licensor King's College London. It does not allow the program, or a service that consists of it, to be sold.

The program also contains NiftyReg (`../niftyreg/source/LICENSE.txt`), NiftySeg (`../niftyseg/source_latest/LICENSE.txt`), RapidXml
(`gif_source/Utilities/rapidxml/rapidxml_license.txt`), Eigen (Mozilla Public License 2.0, source in `../niftyreg/source/third-party/Eigen`), libdeflate
(`../niftyreg/source/reg-io/libdeflate/COPYING`) and libpng (`../niftyreg/source/reg-io/png/lpng/LICENSE`).
