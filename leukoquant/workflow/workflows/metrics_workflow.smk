"""
Snakemake workflow for computing metrics along tracts, lesions, and WMH regions.

This workflow:
1. Reads subject IDs (single or batch)
2. Locates tractography outputs for each subject
3. Processes metrics (DTI, NODDI, etc.) along tracts and in ROIs
4. Generates CSV outputs with metric statistics

Output structure: {output_dir}/{subject}/metrics-{parcellation}/outputs/metrics/whole_brain_metrics.csv
                  {output_dir}/{subject}/metrics-{parcellation}/logs/

The parcellation suffix is always applied (defaults to 'freesurfer' when not specified).
Uses Singularity containers for isolated execution with bind-mounted paths.
Python helpers (path translation) live in leukoquant/utils/z_score_utils.py.
"""

import os
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional

# ============================================================================
# Configuration & Setup
# ============================================================================

LEUKOQUANT_PARENT_DIR = config.get("leukoquant_parent_dir")

if not LEUKOQUANT_PARENT_DIR:
    raise ValueError("leukoquant_parent_dir not provided in config")

sys.path.insert(0, LEUKOQUANT_PARENT_DIR)

from leukoquant.utils.z_score_utils import translate_path
from leukoquant.utils.metrics_utils import apply_metrics_mem_override, compute_metrics_mem_mb, resolve_t1_candidates
from leukoquant.utils.session_inputs import session_spec
from leukoquant.utils.container_utils import ensure_container

# Standalone `process-metrics` invokes Snakemake with --configfile=<...>/metrics_config.yaml,
# which Snakemake's own CLI already merges into `config` before this file runs -- so `config`
# already carries every key that used to be re-read from disk here. Re-parsing a same-named
# file from the working directory on top of that was redundant for that path, and actively
# dangerous for process_all's module-based invocation: process_all's workdir is the dataset's
# shared, persistent output_dir, so any metrics_config.yaml ever left behind by an unrelated
# standalone `process-metrics` run permanently and silently hijacked every later process_all
# run sharing that directory, collapsing SUBJECTS to whatever that old run had targeted.
cfg = config

# Extract configuration
SUBJECTS          = cfg.get("subjects", [])
TRACTOGRAPHY_PATH = cfg.get("tractography_path", "")
LESION_PATH       = cfg.get("lesion_path", None)
T1_PATH           = cfg.get("t1_path", None)
DWI_PATH          = cfg.get("dwi_path", None)
METRICS           = cfg.get("metrics", {})
OUTPUT_DIR        = cfg.get("output_dir", "./metrics_output")
# Root of the metrics step's own folders ({root}/{subject}/metrics-{parcellation}/...). Defaults to OUTPUT_DIR; set it to write the
# metrics somewhere else without touching existing ones. Inputs (the QC report, maps, tracts, ...) are still read from OUTPUT_DIR.
METRICS_OUTPUT_DIR = cfg.get("metrics_output_dir") or OUTPUT_DIR
SINGULARITY_BINDS = cfg.get("singularity_binds", {})
VERBOSE           = cfg.get("verbose", False)
# Accept list (new) or single string (legacy) for backwards compat.
PARCELLATIONS     = cfg.get("parcellations", [cfg.get("parcellation", "freesurfer")])
if isinstance(PARCELLATIONS, str):
    PARCELLATIONS = [p.strip() for p in PARCELLATIONS.split(",") if p.strip()]

# Tract-mask source, forwarded to metrics_calc.sh's --tract-mode:
#   tractography        - the subject's own TRACULA streamline-density map only
#   atlas               - the population HCP tract atlas warped to the subject's
#                         FA (no per-subject tractography needed)
#   tractography-atlas  - (default) subject tractography, per-tract atlas
#                         fallback when a tract fails QC
# metrics_calc.sh already parses --tract-mode and self-generates the warped
# atlas tracts on every run; this value was previously never passed through, so
# every run silently used the default regardless of --tract-mode.
TRACT_MODE = cfg.get("tract_mode") or "tractography-atlas"
# A non-default mode writes to a parallel metrics-{parc}-{mode}/ tree so a
# comparison run never overwrites the standard tractography-atlas results.
# Default mode keeps the historical metrics-{parc}/ path unchanged.
_MODE_TAG = "" if TRACT_MODE == "tractography-atlas" else "-" + TRACT_MODE

# When True, metric base paths already point to the exact directory containing
# the files (no per-subject subfolder), so the subject ID is not appended.
# This is used when process_all passes fully-qualified per-subject metric paths.
SKIP_SUBJECT_DIR_METRICS = cfg.get("skip_subject_dir_metrics", False)

if not SUBJECTS:
    raise ValueError("No subjects provided in config")

if not TRACTOGRAPHY_PATH:
    raise ValueError("tractography_path not provided in config")

# Container setup
CONTAINER_SIF = os.path.join(
    LEUKOQUANT_PARENT_DIR,
    "leukoquant/workflow/containers/",
    cfg.get("container_name", "freesurfer_unified_container") + ".sif"
)
ensure_container(CONTAINER_SIF)

BIND_MAP = cfg.get("singularity_binds", {})
METRICS_SCRIPT_SIF = "/leukoquant/leukoquant/utils/metrics_calc.sh"


def _get_lesion_names():
    """Parse LESION_PATH to extract lesion set names (the key before '=' in each CSV token).

    Lesion names are subject-independent - they come from the config key, not the path.
    E.g. "wmh=/path/{subject}/wmh.nii.gz,pvs=/path/{subject}/pvs.nii.gz" → ["wmh", "pvs"]
    """
    if not LESION_PATH:
        return []
    names = []
    for token in [t.strip() for t in LESION_PATH.split(",") if t.strip()]:
        name = token.split("=", 1)[0].strip() if "=" in token else "lesion"
        names.append(name)
    return names

LESION_NAMES = _get_lesion_names()


# ============================================================================
# Per-subject metrics extraction
# ============================================================================

T1_MAP  = cfg.get("t1_map",  {})
DWI_MAP = cfg.get("dwi_map", {})

# One memory request for every metrics job of this run (= this dataset), sized for the dataset's largest T1: the
# skull strip's memory grows with the T1's physical size and 12 GB was too little for the largest EPAD / ADNI-3 images
# (see leukoquant/utils/metrics_utils.py). Only NIfTI headers are read.
# process-all passes container paths in t1_map and the host paths of the same images in t1_host_map; standalone
# process-metrics has host paths in t1_map already.
_T1_HOST_MAP = cfg.get("t1_host_map") or T1_MAP
_metrics_t1_files = [
    _f for _s in SUBJECTS
    for _f in resolve_t1_candidates((_T1_HOST_MAP.get(_s, T1_PATH) if _T1_HOST_MAP else T1_PATH), _s)
]
METRICS_MEM_MB = compute_metrics_mem_mb(_metrics_t1_files)
print(f"[metrics memory] {METRICS_MEM_MB // 1024} GB per job, from {len(_metrics_t1_files)} T1 header(s)", flush=True)
# Optional LEUKOQUANT_METRICS_MEM_GB: use that many GB instead of the computed value (see metrics_utils).
METRICS_MEM_MB = apply_metrics_mem_override(METRICS_MEM_MB)

def _sif_spec(spec):
    """``base[:pattern[:space]]`` with the host folder ``base`` replaced by its folder in the container."""
    base, _, rest = spec.partition(":")
    sif_base = translate_path(str(Path(base).resolve()), BIND_MAP)
    return f"{sif_base}:{rest}" if rest else sif_base

# metrics_calc.sh searches the whole base folder of every input, so each path below must be the folder of this one
# session: session_spec() replaces {subject}, or adds the session's folder when the path has none.

def _sif_tractography_path(subject, parcellation=None):
    spec = TRACTOGRAPHY_PATH.replace("{parcellation}", parcellation) if parcellation else TRACTOGRAPHY_PATH
    return _sif_spec(session_spec(spec, subject))

def _sif_output_dir(subject, parcellation=None):
    _parc = parcellation or PARCELLATIONS[0]
    folder = f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{_parc}{_MODE_TAG}/outputs"
    return translate_path(str(Path(folder).resolve()), BIND_MAP)

def _sif_logs_dir(subject, parcellation=None):
    _parc = parcellation or PARCELLATIONS[0]
    folder = f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{_parc}{_MODE_TAG}/logs"
    return translate_path(str(Path(folder).resolve()), BIND_MAP)

def _sif_qc_report(subject, parcellation=None):
    """Return the container path for the tract_qc report for this subject."""
    _parc = parcellation or PARCELLATIONS[0]
    qc_folder = f"tract_qc-{_parc}"
    qc_report_host = str(Path(f"{OUTPUT_DIR}/{subject}/{qc_folder}/outputs/qc_report.csv").resolve())
    return translate_path(qc_report_host, BIND_MAP)

def _sif_image_path(subject, per_session, spec):
    """T1 or DWI: the entry of *per_session* (process-all: {subject: path of the image}), else the general *spec*."""
    path = per_session.get(subject) or (session_spec(spec, subject) if spec else None)
    return _sif_spec(path) if path else None

def _sif_t1_path(subject):
    return _sif_image_path(subject, T1_MAP, T1_PATH)

def _sif_dwi_path(subject):
    return _sif_image_path(subject, DWI_MAP, DWI_PATH)

def _sif_lesion_path(subject):
    if not LESION_PATH:
        return None
    entries = []
    for token in [t.strip() for t in LESION_PATH.split(",") if t.strip()]:
        name, equals, spec = token.partition("=")
        if not equals:
            name, spec = "lesion", token
        base, pattern, space = (session_spec(spec, subject).split(":") + ["", ""])[:3]
        entries.append(f"{name.strip()}={_sif_spec(f'{base}:{pattern}' if pattern else base)}:{space or 't1'}")
    return ",".join(entries) or None

def _metrics_spec_str(subject):
    sif_metrics = {
        name: _sif_spec(spec.replace("{subject}", subject) if SKIP_SUBJECT_DIR_METRICS else session_spec(spec, subject))
        for name, spec in (METRICS or {}).items()
    }
    # z-score maps (populated by process_all via cfg["z_score_map"], see
    # z_score_outputs() in process_all_workflow.smk) -- added as extra named
    # metrics ("dti_fa_z_score" etc, derived from each file's own basename)
    # so the metrics script summarizes them into skeleton_metrics.csv /
    # tract_level_metrics.csv alongside the raw dti/noddi maps, instead of
    # them existing only as an (until now unused) DAG dependency edge.
    # metrics_calc.sh's --metrics parser requires "base:glob:space" per entry
    # (see parse_spec in metrics_calc.sh) -- a bare file path has no glob, so
    # it was silently dropped with a "no glob pattern" warning. Since 2.2.0 the
    # z-score maps are written in DWI space (z-score output_space default), so
    # they carry the "dwi" tag and metrics_calc.sh projects them to T1 with the
    # same DWI->T1 transform as the raw dti/noddi maps. Maps from earlier
    # releases are on the T1 grid; metrics_calc.sh detects that and copies them.
    # cfg["z_score_space"] follows the z-score output_space ("dwi" or "t1").
    for z_path in (_z_score_map.get(subject) or []):
        map_name = Path(z_path).name
        for ext in (".nii.gz", ".nii"):
            if map_name.endswith(ext):
                map_name = map_name[: -len(ext)]
                break
        z_resolved = Path(z_path).resolve()
        sif_z_dir = translate_path(str(z_resolved.parent), BIND_MAP)
        sif_metrics[map_name] = f"{sif_z_dir}:{z_resolved.name}:{_z_score_space}"
    return ",".join([f"{k}={v}" for k, v in sif_metrics.items()])

# ============================================================================
# Rules - always use metrics-{parcellation}/ for consistent output paths
# across both standalone and process-all invocations.
# One rule per parcellation so each SGE array has only {subject} as a wildcard.
# This ensures N-task arrays (one per subject) across all dependent rules,
# which is required for SGE's -hold_jid_ad task-aligned dependency mode.
# ============================================================================

# Cross-module dependency maps (populated by process_all; empty dicts in standalone).
# These wire tracula/bamos/dti/noddi → metrics DAG edges without requiring
# use-rule overrides (which cannot be used inside a Python for loop).
_bamos_map     = cfg.get("bamos_correction_map", {})
_dti_fa_map    = cfg.get("dti_fa_map", {})
_dti_md_map    = cfg.get("dti_md_map", {})
_dti_ad_map    = cfg.get("dti_ad_map", {})
_dti_rd_map    = cfg.get("dti_rd_map", {})
_noddi_odi_map = cfg.get("noddi_odi_map", {})
_thalamic_map  = cfg.get("thalamic_nuclei_map", {})
# {parcellation: {subject: label image}} and {parcellation: ventricle labels}: for the periventricular / deep lesion volumes.
_parcellation_map = cfg.get("parcellation_map", {})
_ventricle_labels = cfg.get("ventricle_labels", {})
_tract_qc_map  = cfg.get("tract_qc_report_map", {})  # {subject: {parcellation: path}}
_z_score_map   = cfg.get("z_score_map", {})          # {subject: [paths]}
_z_score_space = cfg.get("z_score_space", "dwi")     # space the z-score maps are written in

wildcard_constraints:
    subject="|".join(re.escape(s) for s in SUBJECTS),

rule all:
    input:
        # Always-present per-subject outputs
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/whole_brain_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS] +
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/tract_level_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS] +
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/skeleton_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS] +
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/whole_brain_lesion_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS] +
        # Per-lesion outputs (empty list when no lesion path is configured)
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/{ln}_lesion_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS for ln in LESION_NAMES] +
        [f"{METRICS_OUTPUT_DIR}/{subject}/metrics-{parc}{_MODE_TAG}/outputs/metrics/{ln}_tract_aggregated_lesion_metrics.csv"
         for subject in SUBJECTS for parc in PARCELLATIONS for ln in LESION_NAMES]

for _parc in PARCELLATIONS:
    rule:
        name: f"extract_metrics_{_parc}{_MODE_TAG.replace(chr(45), chr(95))}"
        input:
            # Cross-module dependencies - empty lists in standalone context.
            # process_all populates these maps so Snakemake builds the full DAG.
            bamos_correction=lambda wc, m=_bamos_map: ([m[wc.subject]] if wc.subject in m else []),
            dti_fa=lambda wc, m=_dti_fa_map: ([m[wc.subject]] if wc.subject in m else []),
            dti_md=lambda wc, m=_dti_md_map: ([m[wc.subject]] if wc.subject in m else []),
            dti_ad=lambda wc, m=_dti_ad_map: ([m[wc.subject]] if wc.subject in m else []),
            dti_rd=lambda wc, m=_dti_rd_map: ([m[wc.subject]] if wc.subject in m else []),
            noddi_odi=lambda wc, m=_noddi_odi_map: ([m[wc.subject]] if wc.subject in m else []),
            thalamic_nuclei=lambda wc, m=_thalamic_map: ([m[wc.subject]] if wc.subject in m else []),
            parcellation=lambda wc, p=_parc, m=_parcellation_map: ([m[p][wc.subject]] if wc.subject in m.get(p, {}) else []),
            tract_qc_report=lambda wc, p=_parc, m=_tract_qc_map: (
                [m[wc.subject][p]] if wc.subject in m and p in m[wc.subject] else []
            ),
            z_scores=lambda wc, m=_z_score_map: (m.get(wc.subject) or []),
        output:
            # update() -- without it, Snakemake deletes all of these before
            # invoking the rule whenever it's scheduled to rerun, even for a
            # spurious/interrupted reason. Confirmed as real data loss
            # 2026-08-30: a metrics-gif rerun (triggered by the now-fixed
            # code-changed mass-rerun bug) got killed mid-write by an
            # unrelated `qdel -u`, and because these outputs weren't
            # update()-protected, the subject was left with nothing --
            # Snakemake had already deleted the prior good CSVs before the
            # interrupted recompute could replace them. update() means a
            # subject that already has valid output is never wiped just
            # because Snakemake schedules the rule to run again.
            csv=update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/whole_brain_metrics.csv"),
            tract_level_metrics=update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/tract_level_metrics.csv"),
            skeleton_metrics=update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/skeleton_metrics.csv"),
            # Added 2026-09-13 -- metrics_calc.py has written this file unconditionally
            # since af86fcfd, so every subject whose metrics rule has fired since then
            # already has it; declaring it here only newly schedules a rerun for
            # subjects who haven't had metrics_calc run since. See
            # leukoquant-experiments/future_plans/whole_brain_lesion_metrics.md.
            whole_brain_lesion_metrics=update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/whole_brain_lesion_metrics.csv"),
            lesion_metrics=[
                update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/{ln}_lesion_metrics.csv")
                for ln in LESION_NAMES
            ],
            lesion_tract_aggregated=[
                update(f"{METRICS_OUTPUT_DIR}/{{subject}}/metrics-{_parc}{_MODE_TAG}/outputs/metrics/{ln}_tract_aggregated_lesion_metrics.csv")
                for ln in LESION_NAMES
            ],
        container:
            CONTAINER_SIF,
        params:
            tractography_path_sif=lambda wildcards, p=_parc: _sif_tractography_path(wildcards.subject, p),
            lesion_path_sif=lambda wildcards: _sif_lesion_path(wildcards.subject),
            t1_path_sif=lambda wildcards: _sif_t1_path(wildcards.subject),
            dwi_path_sif=lambda wildcards: _sif_dwi_path(wildcards.subject),
            metrics_sif_spec=lambda wildcards: _metrics_spec_str(wildcards.subject),
            output_dir_sif=lambda wildcards, p=_parc: _sif_output_dir(wildcards.subject, p),
            verbose=VERBOSE,
            metrics_script_sif=METRICS_SCRIPT_SIF,
            tract_mode=TRACT_MODE,
            qc_report_sif=lambda wildcards, p=_parc: _sif_qc_report(wildcards.subject, p),
            parcellation_sif=lambda wildcards, p=_parc: (
                translate_path(str(Path(_parcellation_map[p][wildcards.subject]).resolve()), BIND_MAP)
                if wildcards.subject in _parcellation_map.get(p, {}) else ""),
            ventricle_labels=lambda wildcards, p=_parc: _ventricle_labels.get(p, ""),
            log_file=lambda wildcards, p=_parc: f"{_sif_logs_dir(wildcards.subject, p)}/metrics_log.txt",
            error_file=lambda wildcards, p=_parc: f"{_sif_logs_dir(wildcards.subject, p)}/metrics_error.txt",
        resources:
            # Sized per dataset from the largest T1 (METRICS_MEM_MB above,
            # leukoquant/utils/metrics_utils.py). This replaces the flat
            # 16 GB: mri_synthstrip's address space grows with the T1's
            # physical size, 12 GB was too little for the largest EPAD and
            # ADNI-3 images and a flat 16 GB too little for the biggest ones
            # (measured peak RSS of the whole step: 6.7-9.7 GB).
            mem_mb=METRICS_MEM_MB,
            # Bumped from 2GB (2026-08-22): metrics_calc.sh's own
            # materialize_to_scratch() (added the same day as
            # z_score_calc.sh's, to cut SAN load) adds a modest amount of
            # local scratch usage on top of this rule's existing needs --
            # single-subject scale (T1, FA skeleton, a few manifest files).
            # Real data confirms metrics-gif/metrics-fs are a small minority
            # of disk-full failures (~11 of 480+ across all 4 datasets,
            # stage_census.py --detailed, 2026-08-22) -- unlike z-score,
            # which scales with num_healthy and needed an actual dynamic
            # formula above -- so a small flat bump is enough headroom here.
            disk_mb=3 * 1024,
            time="24:00:00",
            name=f"metrics_{_parc}",
            workdir=lambda wildcards, p=_parc: f"{METRICS_OUTPUT_DIR}/{wildcards.subject}/metrics-{p}{_MODE_TAG}",
        shell:
            """
            source /leukoquant/leukoquant/utils/bash_utils.sh
            mkdir -p "$(dirname "{params.log_file}")"
            exec > "{params.log_file}"
            exec 2> "{params.error_file}"

            echo "Date: $(date)"
            echo "Date: $(date)" >&2

            enable_line_buffering

            export FS_LICENSE=/license/license.txt
            [ -f /usr/local/fsl/etc/fslconf/fsl.sh ] && . /usr/local/fsl/etc/fslconf/fsl.sh

            mkdir -p {params.output_dir_sif}

            VERBOSE_FLAG=""
            if [ "{params.verbose}" = "True" ]; then
                VERBOSE_FLAG="--verbose"
            fi

            # Every optional param below is single-quoted, not double-quoted: under
            # this project's SGE executor, Snakemake's param substitution silently
            # STRIPS surrounding double-quote characters (a double-quoted empty
            # value renders as literally nothing, shifting every later flag/value
            # pair left by one position), while single-quoted references survive
            # substitution intact, including as a real empty '' token when the
            # value is genuinely empty -- see z_score_workflow.smk's CMD block for
            # the confirmed production incident this exact pattern caused there.
            run_with_peak_mem "metrics" bash {params.metrics_script_sif} \
                --subject {wildcards.subject} \
                --tractography-path {params.tractography_path_sif} \
                --tract-mode '{params.tract_mode}' \
                --output-dir {params.output_dir_sif} \
                --lesion-path '{params.lesion_path_sif}' \
                --t1-path '{params.t1_path_sif}' \
                --dwi '{params.dwi_path_sif}' \
                --metrics '{params.metrics_sif_spec}' \
                --qc-report '{params.qc_report_sif}' \
                --parcellation-path '{params.parcellation_sif}' \
                --ventricle-labels '{params.ventricle_labels}' \
                $VERBOSE_FLAG \
                --output-csv {params.output_dir_sif}
            """

