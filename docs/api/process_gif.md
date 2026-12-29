---
description: Run GIF (Geodesic Information Flows) brain segmentation and multi-label parcellation.
---

# leukoquant process-gif

Run GIF (Geodesic Information Flows) brain segmentation and multi-label parcellation.

## Synopsis

```
leukoquant process-gif [OPTIONS]
```

## Description

`process-gif` applies the GIF segmentation algorithm to structural MRI data,
producing a multi-label parcellation of the brain.  The output parcellation
NIfTI (`*_NeuroMorph_Parcellation.nii.gz`) is consumed downstream by
`process-bamos` (lesion segmentation) and `process-tracula` when
`--parcellation gif` is requested.

At least one of `--t1` or `--flair` must be provided.  When both are given,
GIF uses the T1 image as its primary input and the FLAIR is used for internal
co-registration; the parcellation is in T1 space.

Outputs are written to `{output_dir}/{subject}/gif/outputs/`.

## Parameters

| Flag | Short | Type | Default | Required | Description |
|------|-------|------|---------|----------|-------------|
| `--subject` | `-i` | `str` | - | **Yes**\*\* | Subject ID, or path to a `.txt` file listing one subject ID per line |
| `--t1` | `-t` | `str` | `None` | No* | T1 NIfTI file or `{subject}` glob pattern |
| `--flair` | `-f` | `str` | `None` | No* | FLAIR NIfTI file or `{subject}` glob pattern |
| `--mask-file` | - | `str` | `None` | No | Brain mask NIfTI or `{subject}` pattern for GIF segmentation |
| `--output-dir` | `-o` | `path` | - | **Yes**\*\* | Root output directory |
| `--scheduler` | `-s` | `choice` | `local` | No | Execution scheduler: `local` or `sge` |
| `--cores` | `-c` | `int` | `1` | No | Number of Snakemake cores |
| `--gif-...` | - | - | - | No | Settings of GIF that change its result, see [GIF settings](#gif-settings) |
| `--config-yaml` | - | `path` | `None` | No | YAML file supplying defaults for any of the above - see [Config file](#config-file-config-yaml) below |
| `--force` | - | flag | `False` | No | Force-rerun GIF segmentation even if outputs already exist |
| `--verbose` | `-v` | flag | `False` | No | Print Snakemake stdout to the console |

\* At least one of `--t1` or `--flair` is required.
\*\* Required overall, but may be supplied via `--config-yaml` instead of the CLI flag - see below.

### Scheduler options

| Value | Description |
|-------|-------------|
| `local` | Run all jobs on the current machine |
| `sge` | Submit jobs to an SGE cluster via the `snakemake-executor-plugin-sge` executor |

## GIF settings

These options change the result. `process-all` and `process-bamos` have them too, for the GIF run that they start. The defaults are those of the
GIF of King's College London, with the corrected segmentation mask.

| Flag | Default | Description | Option of `seg_GIF` |
|------|---------|-------------|---------------------|
| `--gif-similarity` | `lncc` | Similarity of the non-linear registration: `lncc` (local correlation) or `nmi` | `-regNMI` for `nmi` |
| `--gif-regbe` | `0.005` | Weight of the bending energy, from 0 to below 1 | `-regBE` |
| `--gif-regjl` | `0.0001` | Weight of the log of the Jacobian, from 0 to below 1 | `-regJL` |
| `--gif-temper` | `0.15` | Temperature of the label fusion, above 0; a smaller value favours the most similar atlases more | `-temper` |
| `--gif-lncc-ker` | `-2.5` | Standard deviation of the kernel for the similarity of the atlases in the label fusion, in voxels, or in mm if negative | `-lncc_ker` |
| `--gif-segpt` | `0.2` | A voxel is part of the tissue segmentation if the atlases give it more than this probability of tissue. Only this mask depends on it; the tissue priors have a limit of their own, which stays at 0.01 | `-segPT` |
| `--gif-segmask` | `1` | Tissues that count for that mask: `1` every tissue of the atlas, `0` only the classes above 4, as in the original program | `-segmask` |

Each run writes its settings to `gif/logs/gif.log` and to `gif/outputs/gif_settings.json`. If an output directory holds GIF results that were made
with other settings than a run asks for, the run stops before anything is submitted. Use another output directory, give the same settings, or
replace the results with `--force` (`process-all --force gif`). Results from before the settings were recorded are used, with a warning, by runs
with the default settings only.

## Config file (`--config-yaml`)

Instead of (or alongside) CLI flags, `--subject`, `--t1`/`--flair`, and
`--output-dir` may be supplied by a YAML file. **CLI flags always take
priority** over the equivalent YAML key when both are given - the YAML file
only fills in whatever the CLI left unset.

Recognized keys:

| YAML key | Equivalent flag |
|----------|------------------|
| `subject` (or `subject_input`) | `--subject` |
| `t1` (or `t1_pattern`) | `--t1` |
| `flair` (or `flair_pattern`) | `--flair` |
| `mask_pattern` | `--mask-file` |
| `output_dir` | `--output-dir` |
| `scheduler` | `--scheduler` |
| `cores` | `--cores` |
| `gif_similarity`, `gif_regbe`, `gif_regjl`, `gif_temper`, `gif_lncc_ker`, `gif_segpt`, `gif_segmask` | the `--gif-...` option of the same name |
| `flair_db` | *(no CLI equivalent - YAML-only)* |
| `keep_intermediate` | *(no CLI equivalent - YAML-only)* |

```yaml
# gif_config.yaml
subject: ./subjects.txt
t1: "./data/{subject}/T1/I*.nii.gz"
output_dir: ./outputs
scheduler: sge
cores: 4
```

```bash
leukoquant process-gif --config-yaml gif_config.yaml

# override the scheduler for this run only; subject/t1/output-dir still come from the YAML
leukoquant process-gif --config-yaml gif_config.yaml --scheduler local
```

## Returns

`dict` with keys:

| Key | Type | Description |
|-----|------|-------------|
| `success` | `bool` | `True` if the workflow completed without error |
| `results_dir` | `str` | Absolute path to the output directory |
| `error` | `str` | Error message (only present when `success` is `False`) |

## Notes

- The headers of the input scans are checked before any job is submitted, and
  sessions with a contradictory header are left out: see
  [Check of the scan headers](index.md#check-of-the-scan-headers).
- Path patterns support `{subject}` as a per-subject placeholder: e.g.
  `./data/{subject}/T1/I*.nii.gz` is resolved independently for each subject.
- The parcellation filename stem matches the T1 image filename stem used as
  GIF's primary input.  Downstream commands that auto-resolve the GIF output
  use the glob `*_NeuroMorph_Parcellation.nii.gz`.
- When `--scheduler sge` is used, `leukoquant` blocks until all submitted SGE
  jobs complete before returning.

## Output structure

```
{output_dir}/
└── {subject}/
    └── gif/
        └── outputs/
            ├── {stem}_NeuroMorph_Parcellation.nii.gz
            ├── {stem}_NeuroMorph_Segmentation.nii.gz
            ├── {stem}_NeuroMorph_Brain.nii.gz
            ├── {stem}_NeuroMorph_TIV.nii.gz
            ├── gif_settings.json
            └── ...
```

## Examples

```bash
# Single subject, T1 only
leukoquant process-gif \
  --subject sub-001 \
  --t1 ./data/sub-001/T1/scan.nii.gz \
  --output-dir ./outputs

# Multiple subjects, FLAIR only, SGE cluster
leukoquant process-gif \
  --subject ./subjects.txt \
  --flair ./data/{subject}/FLAIR/I*.nii.gz \
  --output-dir ./outputs \
  --scheduler sge

# Multiple subjects, T1 + FLAIR (T1 is primary input), SGE cluster
leukoquant process-gif \
  --subject ./subjects.txt \
  --t1    ./data/{subject}/T1/I*.nii.gz \
  --flair ./data/{subject}/FLAIR/I*.nii.gz \
  --output-dir ./outputs \
  --scheduler sge
```

## See also

- [`process-bamos`](process_bamos.md) - WMH segmentation that consumes GIF output
- [`process-tracula`](process_tracula.md) - tractography with optional GIF parcellation
- [`process-atlas-conversion`](process_atlas_conversion.md) - convert GIF labels to FreeSurfer space
- [`process-all`](process_all.md) - runs GIF as part of the full pipeline

## Source

[`leukoquant/cli/main.py`](https://github.com/stylianosc/leukoquant/blob/main/leukoquant/cli/main.py) · [`leukoquant/core/gif_processor.py`](https://github.com/stylianosc/leukoquant/blob/main/leukoquant/core/gif_processor.py)
