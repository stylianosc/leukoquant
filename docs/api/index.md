---
title: API reference
description: Parameter reference for all LeukoQuant command-line tools, covering lesion segmentation, DTI, NODDI, TRACULA tractography, tract metrics and z-scores.
---

# API Reference

Complete parameter reference for all LeukoQuant CLI commands.

Each command wraps a Snakemake workflow that runs inside a Singularity/Apptainer container.
Commands can be executed locally or dispatched to an SGE cluster via `--scheduler sge`.

---

## Command index

Commands are listed in typical pipeline order.  Most can also be run as
standalone tools independent of the rest of the pipeline.

### Preprocessing

| Command | Description |
|---------|-------------|
| [`process-gif`](process_gif.md) | GIF brain segmentation and multi-label parcellation |
| [`process-recon`](process_recon.md) | FreeSurfer recon-all cortical reconstruction |
| [`process-bamos`](process_bamos.md) | BaMoS white matter hyperintensity (WMH) segmentation |
| [`process-dti`](process_dti.md) | DTI model fitting - FA, MD, RD, AD maps |
| [`process-noddi`](process_noddi.md) | NODDI model fitting - ODI, ICVF, ISOVF maps |
| [`process-atlas-conversion`](process_atlas_conversion.md) | Convert GIF parcellation labels to FreeSurfer label space |

### Tractography

| Command | Description |
|---------|-------------|
| [`process-tracula`](process_tracula.md) | TRACULA probabilistic tractography (freesurfer and/or gif parcellation) |

### Metrics & QC

| Command | Description |
|---------|-------------|
| [`process-metrics`](process_metrics.md) | Extract lesion-informed metrics along white matter tracts |
| [`process-tract-qc`](process_tract_qc.md) | Tractography quality control report |
| [`process-zscore`](process_zscore.md) | Voxel-wise Z-score maps relative to a healthy cohort |

### Full pipeline

| Command | Description |
|---------|-------------|
| [`process-all`](process_all.md) | Run all pipeline stages in the correct order |

---

## Common conventions

### Subject input

Every command accepts `--subject` as either:

- A single subject ID string (e.g. `sub-001`)
- A path to a plain-text file with one subject ID per line

### Path patterns

File path arguments support the `{subject}` placeholder, which is substituted
per-subject at runtime:

```
./data/{subject}/T1/I*.nii.gz   →   ./data/sub-001/T1/I001.nii.gz
                                     ./data/sub-002/T1/I002.nii.gz
                                     ...
```

Glob wildcards (`*`, `?`) are resolved on the host filesystem before the
pattern is passed to the container.

### Check of the scan headers

Before a command submits its jobs, it reads the header of every NIfTI scan that
it will use (T1, T2-FLAIR and DWI). A session is left out if one of its scans has
one of these problems:

| Problem | Meaning |
|---------|---------|
| The voxel size field (`pixdim`) and the position matrix give different voxel sizes | Some programs read one and some the other, so they work on images of different size or place |
| The position matrix cannot be used: neither `sform` nor `qform` is marked as valid, or its numbers are impossible | The position of the image, and its left and right side, are unknown |
| The DWI is not a 4D series of volumes | Some exports stack the slices of all volumes in one 3D image, for example 112 x 112 x 2999 |
| The file is missing or is not a readable NIfTI image | |

What happens then:

- The command prints the sessions, the files and the reasons. The other sessions
  run. If no session is left, the command stops with an error.
- If the scan belongs to a **healthy session** of the z-scores, the whole run
  stops (`process-zscore`, and `process-all` with z-scores). Without that session,
  the z-scores of all others would be calculated against another group.
- No file is changed, and no voxel size is corrected: the header alone does not
  say which of two values is right.

What to do: compare the voxel size with the DICOM files or with the protocol of
the study, and convert the scan again from the DICOM files. To run a session with
a stacked DWI without its diffusion steps, use the commands that read only the T1
and T2-FLAIR, such as `process-gif` and `process-bamos`.

Good to know:

- The position matrix is the `sform` if it is marked as valid, and the `qform`
  otherwise.
- A `qform` that differs from a valid `sform` only gives a **warning**, and the
  session runs. NIfTI allows it: the `qform` can hold the position in the
  scanner, and the `sform` the position in another space.
- With `--topup auto`, a separate file with a single b0 volume is accepted next to
  the DWI.
- DICOM archives (`.zip`) and `.mgz` files are not checked.

### Composite path format

Commands that take tractography or metric maps use a three-part colon-separated
spec:

```
base_dir:relative_glob:space
```

| Part | Description |
|------|-------------|
| `base_dir` | Root directory (may contain `{subject}`) |
| `relative_glob` | Glob relative to `base_dir` (or `base_dir/{subject}`) |
| `space` | Coordinate space: `t1`, `dwi`, or `atlas` |

Example: `./tracula_out/{subject}/tracula-freesurfer/outputs:dpath/*/path.pd.nii.gz:dwi`

### Config file (`--config-yaml`)

Every command accepts an optional `--config-yaml <path>` pointing to a YAML
file that supplies default values for its arguments. This is convenient for
complex, multi-flag invocations you want to save and re-run, or for
CI/scripted usage where writing a file is cleaner than a long command line.

**Precedence: CLI flags always win.** A `--config-yaml` value is only used
for an argument that was *not* also given on the command line - it never
overrides an explicit CLI flag. This lets you keep a shared config file for a
dataset and override just one or two values per invocation:

```bash
leukoquant process-metrics --config-yaml my_config.yaml --output-dir ./run2
```

YAML keys generally match the long-form flag name with dashes replaced by
underscores (e.g. `--tractography-path` → `tractography_path`). Most
commands also accept a shorter alias matching the flag itself (e.g. `t1` as
well as `t1_pattern`) - each command's page lists its exact recognized keys
under its own "Config file" section.

A `--config-yaml` path that doesn't exist raises an error immediately; a
command is never silently run with an unintended file.

### Returns

All commands return a Python `dict` with at minimum:

| Key | Type | Description |
|-----|------|-------------|
| `success` | `bool` | `True` if the workflow completed without error |
| `results_dir` | `str` | Absolute path to the output directory |
| `error` | `str` | Error message (only present when `success` is `False`) |
