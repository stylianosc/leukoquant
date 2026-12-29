"""Utilities for the Z-score computation workflow.

Provides path-resolution helpers used by ``z_score_workflow.smk`` and a
design-matrix generator invoked via its CLI by ``z_score_calc.sh``.
"""

import glob
import sys
import logging
import numpy as np
import pandas as pd
import argparse

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Path helpers (used at Snakemake workflow parse time)
# ---------------------------------------------------------------------------

def resolve_single_match(pattern: str, label: str) -> str:
    """Return the single file matched by *pattern*, raising if 0 or >1 found."""
    matches = sorted(glob.glob(pattern))
    if not matches:
        raise ValueError(f"No {label} file found for pattern: {pattern}")
    if len(matches) > 1:
        raise ValueError(
            f"Multiple {label} files found for pattern: {pattern}. Matches: {matches}"
        )
    return matches[0]


def get_t1_path(subject: str, config: dict) -> str:
    """Resolve and return the T1 image path for *subject*.

    Supports two config layouts:
    - ``t1_pattern``: a glob string with ``{subject}`` placeholder (standalone workflow).
    - ``t1_map``: a dict mapping subject ID → absolute path (process-all workflow,
      where each subject's T1 is already resolved to a concrete path).
    """
    if "t1_map" in config:
        path = config["t1_map"].get(subject)
        if not path:
            raise ValueError(f"Subject '{subject}' not found in config t1_map")
        return path
    pattern = config["t1_pattern"].format(subject=subject)
    return resolve_single_match(pattern, "T1")


def get_metric_path(subject: str, metric: str, config: dict) -> str:
    """Resolve and return the metric image path for *subject* and *metric*.

    Metric values support two formats:
    - Plain glob: ``/base/{subject}/fa.nii.gz`` - used by the standalone workflow,
      resolved via filesystem glob (file must exist at DAG-build time).
    - Colon-separated: ``/base/{subject}/dti/outputs:fa.nii.gz:space`` - used by
      process-all, where the path is fully deterministic so no glob is performed
      (the file will be produced by an upstream rule before z-score runs).
    """
    raw = config["metrics"][metric].format(subject=subject)
    parts = raw.split(":")
    if len(parts) >= 2:
        # Deterministic path from process-all: skip glob, just join base + filename.
        base = parts[0].rstrip("/")
        filename = parts[1].lstrip("/")
        return f"{base}/{filename}"
    return resolve_single_match(raw, f"metric '{metric}'")


def get_dwi_path(subject: str, config: dict) -> str:
    """Resolve and return the DWI image path for *subject*.

    Supports two config layouts, mirroring get_t1_path():
    - ``dwi_map``: a dict mapping subject ID -> absolute path (process-all workflow).
    - ``dwi_pattern``: a glob string with ``{subject}`` placeholder (standalone workflow).
    """
    if "dwi_map" in config:
        path = config["dwi_map"].get(subject)
        if not path:
            raise ValueError(f"Subject '{subject}' not found in config dwi_map")
        return path
    if "dwi_pattern" not in config:
        raise ValueError("dwi_pattern not found in config")
    pattern = config["dwi_pattern"].format(subject=subject)
    return resolve_single_match(pattern, "DWI")


def get_bval_path(subject: str, config: dict) -> str:
    """Resolve and return the bval file path for *subject*.

    Supports two config layouts, mirroring get_t1_path()/get_dwi_path():
    - ``bval_map``: a dict mapping subject ID -> absolute path (process-all workflow).
    - ``bval_pattern``: a glob string with ``{subject}`` placeholder (standalone workflow).
    """
    if "bval_map" in config:
        path = config["bval_map"].get(subject)
        if not path:
            raise ValueError(f"Subject '{subject}' not found in config bval_map")
        return path
    if "bval_pattern" not in config:
        raise ValueError("bval_pattern not found in config")
    pattern = config["bval_pattern"].format(subject=subject)
    return resolve_single_match(pattern, "bval")


def translate_path(path: str, bind_map: dict) -> str:
    """Translate an absolute host path to its container-mounted equivalent.

    Uses longest-prefix match so nested directories resolve correctly.
    Returns the original path unchanged if no bind entry covers it.
    """
    for host_dir, container_dir in sorted(bind_map.items(), key=lambda x: -len(x[0])):
        if path == host_dir:
            return container_dir
        if path.startswith(host_dir + "/"):
            return container_dir + path[len(host_dir):]
    return path


# ---------------------------------------------------------------------------
# Per-job memory sizing (used at Snakemake workflow parse time)
# ---------------------------------------------------------------------------

# The GLM merges every healthy subject's registered volume into one 4D
# array before regressing, so its real memory need scales with
# num_healthy * (voxels per registered volume) for any dataset, not a fixed
# per-dataset constant. Applied uniformly, calibrated or not, so there is
# one formula rather than a per-dataset special case.
# Measured GLM peaks run ~1.13x the raw estimate below, and a scheduler's
# virtual-memory limit (e.g. SGE h_vmem) also counts address space beyond the
# resident peak, so the margin over the raw estimate has to cover both; 1.15
# left jobs at up to 95% of their limit and failed on the largest images.
ZSCORE_MEM_HEADROOM = 1.25
_ZSCORE_MEM_BYTES_PER_VOXEL = 4      # float32
_ZSCORE_MEM_WORKING_COPIES = 4       # input array, design matrix, residuals, beta/output
_ZSCORE_MEM_BASE_OVERHEAD_MB = 2048  # container + interpreter + non-GLM steps

# Flat floor for the steps that do not depend on the healthy-cohort size
# (SynthStrip skull-stripping of the registered volumes needs a ~3.75 GiB
# tensor on top of the container, and the whole job runs in one request). With
# a small reference group the GLM term alone falls below this and the job runs
# out of memory at SynthStrip (seen with a 30-subject reference). Measured
# peak virtual memory (SGE maxvmem) of two successful full-reference jobs:
# 9.34 GB (57 healthy subjects) and 9.40 GB (72 healthy subjects), i.e. the
# non-GLM steps set the peak and it is nearly independent of cohort size.
# 12 GB is that peak times the same 1.25 headroom used for the GLM term, rounded
# up to the 2 GB step.
_ZSCORE_MEM_FLOOR_MB = 12 * 1024


def compute_zscore_mem_mb(num_healthy: int, target_t1_paths=None) -> int:
    """Return the per-job memory budget (MB) for the z-score rule.

    A first-principles physical estimate from *num_healthy* and the voxel
    count of the target T1 grid (the space every healthy volume gets
    resampled into before merging) -- float32 array size times a handful of
    working copies (input array, design matrix, residuals, beta/output) --
    not a per-dataset guess or anything read from prior run logs.

    All z-score jobs of one run share one memory request, so it is sized for
    the LARGEST grid among *target_t1_paths* (a path or a list of paths):
    grids differ within a dataset, and one sized from a typical image runs
    the largest out of memory. Only NIfTI headers are read, never image data.
    The request is never below ``_ZSCORE_MEM_FLOOR_MB``, the need of the steps
    that do not scale with the cohort. Rounds up to the nearest 2G; never
    crashes DAG construction on a missing/unreadable path.
    """
    import math
    import os

    if isinstance(target_t1_paths, str):
        target_t1_paths = [target_t1_paths]
    n_voxels = None
    for path in target_t1_paths or []:
        if not (path and os.path.isfile(path)):
            continue
        try:
            import nibabel as nib
            shape = nib.load(path).header.get_data_shape()[:3]
            n_voxels = max(n_voxels or 0, shape[0] * shape[1] * shape[2])
        except Exception:
            continue
    if not n_voxels:
        n_voxels = 256 * 256 * 256  # generic fallback grid if no sample image is resolvable

    raw_bytes = (
        _ZSCORE_MEM_BASE_OVERHEAD_MB * 1024 * 1024
        + (num_healthy + 1) * n_voxels * _ZSCORE_MEM_BYTES_PER_VOXEL
          * _ZSCORE_MEM_WORKING_COPIES
    )
    raw_mb = (raw_bytes / (1024 * 1024)) * ZSCORE_MEM_HEADROOM

    mem_mb = math.ceil(max(raw_mb, _ZSCORE_MEM_FLOOR_MB) / 2048) * 2048  # round UP to the nearest 2G
    return min(mem_mb, 32 * 1024)


# ---------------------------------------------------------------------------
# Design-matrix builder (heavy deps imported lazily)
# ---------------------------------------------------------------------------

def _process_continuous_term(vals, t_val, power=1):
    """Process a continuous covariate with optional polynomial expansion.
    
    Applies centering, then raises to the given power.
    
    Args:
        vals: Series of healthy values (numeric)
        t_val: Target value (numeric)
        power: Exponent (1 for linear, 2 for quadratic, etc.)
    
    Returns:
        Tuple of (processed_healthy_values, processed_target_value)
    """
    mean_val = vals.mean()
    centered = vals - mean_val
    t_centered = t_val - mean_val
    
    if power == 1:
        return centered, t_centered
    else:
        # Center first, then raise to power: (x - mean)^power
        powered = centered ** power
        t_powered = t_centered ** power
        return powered, t_powered


def demographics_rows_for_subject(df, subject_id, id_col="subject"):
    """Rows of a demographics table belonging to one pipeline subject ID.

    The pipeline identifies a subject-session by its output-directory path, so
    for multi-session cohorts the ID is composite -- "sub-OAS39002/ses-d1274"
    (OASIS-3) or "sub-999EPAD00001/sub-999EPAD00001_ses-01" (EPAD) -- while a
    single-session cohort like ADNI-3 uses a plain "subj-999-s-0014". The
    harmonised clinical_data_nn.csv schema stores these split across `subject`,
    `session` and `subject_session` columns, so matching a composite ID against
    `subject` alone never succeeds.

    That is exactly what blocked covariate-adjusted z-scores for OASIS-3 and
    EPAD: their healthy-reference lists use composite IDs, the lookup compared
    them against `subject`, every healthy subject appeared to be missing its
    covariates, and the run aborted. ADNI-3 was unaffected only because its IDs
    happen to be subject-only, which masked the bug.

    Matching rule:
      * no "/" in the ID -- match `subject` exactly (unchanged behaviour);
      * otherwise split on the first "/" and require `subject` to equal the
        head, and the tail to equal either `session` or `subject_session`.
        OASIS-3 matches on `session`, EPAD on `subject_session`.

    Returns the matching rows as a DataFrame (empty if there are none).
    """
    sid = str(subject_id).strip()
    if id_col not in df.columns:
        return df.iloc[0:0]

    if "/" not in sid:
        return df[df[id_col].astype(str) == sid]

    head, tail = sid.split("/", 1)
    candidates = df[df[id_col].astype(str) == head]
    if candidates.empty:
        return candidates

    mask = None
    for col in ("session", "subject_session"):
        if col in candidates.columns:
            hit = candidates[col].astype(str) == tail
            mask = hit if mask is None else (mask | hit)
    if mask is None:
        # No session column to disambiguate on: the subject match is all the
        # table can offer, so accept it rather than failing on a schema that
        # simply does not carry sessions.
        return candidates
    return candidates[mask]


def generate_design_matrix(
    demo_path: str,
    target_id: str,
    healthy_ids_path: str,
    covariates_str: str,
    poly_str: str,
    design_mat_path: str,
    target_vals_path: str,
    verbose: bool = False,
) -> None:
    """Build an FSL GLM design matrix from demographics and write to disk.

    Parameters
    ----------
    demo_path:
        Path to the demographics CSV.  First column must be the subject ID.
    target_id:
        Subject ID of the target (patient) subject.
    healthy_ids_path:
        Path to a plain-text file listing healthy subject IDs (one per line).
    covariates_str:
        Comma-separated covariate column names, e.g. ``"Age,Sex"``.
        Pass an empty string for no covariates.
    poly_str:
        Comma-separated polynomial terms in format ``covariate^power``,
        e.g. ``"Age^2,Age^3,BMI^2"``. For backward compatibility, plain
        covariate names (e.g. ``"Age"``) default to power=2. Pass empty string for none.
    design_mat_path:
        Output path for the FSL-format design matrix (space-separated, no header).
    target_vals_path:
        Output path for a space-separated file of target regressor values.
    verbose:
        If True, log detailed debug information about the design matrix construction.
    """


    covariates = [c.strip().lower() for c in covariates_str.split(",") if c.strip()] if covariates_str else []
    
    # Parse polynomial terms: format is "covariate_power" (e.g., "age_2", "age_3")
    # This comes pre-formatted from the processor
    poly_terms = []
    if poly_str:
        for p in poly_str.split(","):
            p = p.strip()
            if not p:
                continue
            # Format: covariate_power (e.g., "Age_2") - already formatted by processor
            parts = p.rsplit("_", 1)  # Split from right to handle names with underscores
            if len(parts) != 2:
                raise ValueError(f"Invalid polynomial term format '{p}'. Expected 'covariate_power' format (e.g., 'Age_2')")
            cov_name = parts[0].strip().lower()
            try:
                power = int(parts[1].strip())
                if power < 1:
                    raise ValueError(f"Polynomial power must be >= 1, got {power} for term '{p}'")
            except ValueError as e:
                if "invalid literal" in str(e):
                    raise ValueError(f"Invalid polynomial power in term '{p}': must be an integer")
                raise
            poly_terms.append((cov_name, power))

    df = pd.read_csv(demo_path)
    df.columns = df.columns.str.strip().str.lower()

    # Prefer an explicit "subject" column (leukoquant's harmonized
    # clinical_data_nn.csv schema puts "session" first, "subject" second) --
    # only fall back to the first column for demographics files that don't
    # follow that schema.
    id_col = "subject" if "subject" in df.columns else df.columns[0]
    df[id_col] = df[id_col].astype(str)

    with open(healthy_ids_path, "r") as fh:
        healthy_ids = [line.strip() for line in fh if line.strip()]

    # Resolve each healthy ID to its demographics row(s). Composite
    # "subject/session" IDs are matched on subject plus session (see
    # demographics_rows_for_subject); a plain subject ID matches as before.
    # The previous fallback here was a substring test that asked whether the
    # demographics value contained the full ID, which is backwards for a
    # composite ID and could never match one.
    healthy_rows = []
    for hid in healthy_ids:
        rows = demographics_rows_for_subject(df, hid, id_col)
        if rows.empty:
            raise ValueError(
                f"Healthy subject '{hid}' not found in demographics. Composite "
                f"IDs are matched on '{id_col}' plus 'session'/'subject_session'; "
                f"check those columns exist and cover this subject.")
        healthy_rows.append(rows.iloc[[0]])

    healthy_df = pd.concat(healthy_rows, ignore_index=True)

    if len(healthy_df) != len(healthy_ids):
        raise ValueError(
            f"Resolved {len(healthy_df)} demographics rows for "
            f"{len(healthy_ids)} healthy subjects")

    # Same composite-ID resolution as the healthy cohort above -- the target is
    # identified by the same kind of path-style ID, so matching it on `subject`
    # alone failed for every OASIS-3 and EPAD subject.
    target_row = demographics_rows_for_subject(df, target_id, id_col)
    if target_row.empty:
        available_ids = df[id_col].tolist()[:10]  # Show first 10 for debugging
        raise ValueError(
            f"Target subject '{target_id}' not found in {demo_path}. Composite "
            f"'subject/session' IDs are matched on '{id_col}' plus "
            f"'session'/'subject_session'. Available IDs (first 10): {available_ids}"
        )

    if verbose:
        logger.info(f"\nTarget subject '{target_id}' demographics:")
        logger.info(f"  {target_row.to_dict('records')[0]}")
        logger.info(f"\nHealthy subjects count: {len(healthy_df)}")
        #logger.info(f"Healthy subject IDs: {healthy_df[id_col].tolist()}")

    # Build design matrix for HEALTHY subjects only (target is NOT included).
    # The GLM fits a model to healthy data, then we use target_regressors
    # to predict what the target SHOULD look like, and compare to actual.
    design_matrix = pd.DataFrame()
    target_regressors = []  # Will hold target's covariate values (processed identically)
    column_headers = []    # Track column names for commenting
    
    # Track continuous variables for polynomial expansion
    continuous_vars = {}  # Store (vals, t_val, is_categorical) for each covariate

    if verbose:
        logger.info(f"\nBuilding design matrix with covariates: {covariates}")
        logger.info(f"Polynomial terms: {poly_terms}")

    for cov in covariates:
        if cov not in df.columns:
            raise ValueError(f"Covariate '{cov}' not found in demographics columns: {df.columns.tolist()}")
        
        col_healthy = healthy_df[cov]
        target_val_raw = target_row[cov].values[0]
        
        # Check for missing values in healthy cohort
        if col_healthy.isna().any():
            missing_ids = healthy_df[col_healthy.isna()][id_col].tolist()
            raise ValueError(f"Healthy subjects {missing_ids} have missing values for covariate '{cov}'")
        
        # Check for missing target value
        if pd.isna(target_val_raw):
            raise ValueError(f"Target subject '{target_id}' has missing value for covariate '{cov}'")

        is_string = col_healthy.dtype == object or not pd.api.types.is_numeric_dtype(col_healthy)
        is_categorical = False  # Will be set to True if variable is categorical

        if verbose:
            logger.info(f"\n  Covariate '{cov}':")
            logger.info(f"    Raw target value: {target_val_raw}")

        if is_string:
            # String/object categorical: sort unique values across both cohort and
            # target, then map to 0, 1, 2, ...
            all_unique = sorted(
                set(str(v) for v in col_healthy.tolist()) | {str(target_val_raw)}
            )
            mapping = {str(val): float(i) for i, val in enumerate(all_unique)}
            vals  = col_healthy.astype(str).map(mapping).astype(float)
            t_val = float(mapping[str(target_val_raw)])
            is_categorical = True
            if verbose:
                logger.info(f"    Categorical mapping: {mapping}")
        else:
            vals  = col_healthy.astype(float)
            t_val = float(target_val_raw)
            # Remap numeric binary columns that are not already 0/1
            # (e.g. Sex encoded as 1/2)
            numeric_unique = sorted(set(vals.tolist()) | {t_val})
            if len(numeric_unique) == 2 and set(numeric_unique) != {0.0, 1.0}:
                bin_map = {v: float(i) for i, v in enumerate(numeric_unique)}
                vals  = vals.map(bin_map)
                t_val = bin_map[t_val]
                is_categorical = True  # Binary variables are treated as categorical
                if verbose:
                    logger.info(f"    Binary remapping: {bin_map}")

        if verbose:
            logger.info(f"    Mapped target value: {t_val}")
            logger.info(f"    Is categorical: {is_categorical}")

        # Store for potential polynomial expansion later
        continuous_vars[cov] = (vals, t_val, is_categorical)

        # Only demean continuous variables, NOT categorical ones (like Sex)
        if is_categorical:
            # For categorical variables, use raw coded values (no demeaning)
            col_vals = vals
            t_col_val = t_val
            col_name = cov
            if verbose:
                logger.info(f"    Categorical - using raw coded values (no demeaning)")
                #logger.info(f"    Healthy values: {col_vals.tolist()}")
                logger.info(f"    Target value: {t_col_val}")
        else:
            # For continuous variables, demean using the helper function
            col_vals, t_col_val = _process_continuous_term(vals, t_val, power=1)
            col_name = f"{cov}_demeaned"
            if verbose:
                logger.info(f"    Continuous - demeaning")
                logger.info(f"    Mean (healthy): {vals.mean()}")
                logger.info(f"    Demeaned target value: {t_col_val}")

        design_matrix[col_name] = col_vals
        target_regressors.append(t_col_val)
        column_headers.append(col_name)

    # Now add polynomial terms (each entry is (covariate, power) tuple)
    for cov, power in poly_terms:
        if cov not in continuous_vars:
            raise ValueError(f"Polynomial term '{cov}^{power}' not found in covariates")
        
        vals, t_val, is_categorical = continuous_vars[cov]
        
        if is_categorical:
            raise ValueError(f"Cannot add polynomial term for categorical covariate '{cov}'. Polynomial terms only apply to continuous variables.")
        
        # Use helper function to apply polynomial transform: (x - mean)^power
        powered, t_powered = _process_continuous_term(vals, t_val, power=power)
        
        # Generate column name: Age^2, Age^3, etc.
        col_name = f"{cov}^{power}"
        
        if verbose:
            logger.info(f"  Polynomial term '{col_name}':")
            logger.info(f"    Powered centered target value: {t_powered}")
        
        design_matrix[col_name] = powered
        target_regressors.append(t_powered)
        column_headers.append(col_name)

    # Add intercept LAST (FSL convention)
    design_matrix["intercept"] = np.ones(len(healthy_df))
    target_regressors.append(1.0)
    column_headers.append("intercept")

    
    if verbose:
        logger.info(f"\nFinal design matrix shape: {design_matrix.shape}")
        logger.info(f"Design matrix columns: {design_matrix.columns.tolist()}")


    # Write design matrix in FSL format with column header comments
    num_waves = design_matrix.shape[1]
    num_points = design_matrix.shape[0]
    with open(design_mat_path, "w") as fh:
        fh.write(f"/NumWaves\t{num_waves}\n")
        fh.write(f"/NumPoints\t{num_points}\n")
        fh.write(f"# Columns: {' | '.join(column_headers)}\n")
        fh.write("/Matrix\n")
        for _, row in design_matrix.iterrows():
            fh.write(" ".join(map(str, row.values)) + "\n")

    # Write target regressors with column header comments
    with open(target_vals_path, "w") as fh:
        fh.write(f"# Columns: {' | '.join(column_headers)}\n")
        fh.write(" ".join(map(str, target_regressors)) + "\n")


# ---------------------------------------------------------------------------
# CLI entry point (called from z_score_calc.sh)
# ---------------------------------------------------------------------------

def _cli_generate_design_matrix(args) -> None:
    # Configure logging based on verbose flag
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format='%(message)s',
        stream=sys.stdout
    )
    
    generate_design_matrix(
        demo_path=args.demo,
        target_id=args.target_id,
        healthy_ids_path=args.healthy_ids,
        covariates_str=args.covariates,
        poly_str=args.poly_terms,
        design_mat_path=args.design_mat,
        target_vals_path=args.target_vals,
        verbose=args.verbose,
    )


def main() -> None:

    parser = argparse.ArgumentParser(description="Z-score utility CLI")
    subparsers = parser.add_subparsers(dest="command", required=True)

    dm = subparsers.add_parser(
        "generate-design-matrix",
        help="Build an FSL GLM design matrix from a demographics CSV.",
    )
    dm.add_argument("--demo", required=True, help="Path to demographics CSV.")
    dm.add_argument("--target-id", required=True, dest="target_id", help="Target subject ID.")
    dm.add_argument("--healthy-ids", required=True, dest="healthy_ids", help="File listing healthy subject IDs.")
    dm.add_argument("--covariates", default="", help="Comma-separated covariate column names.")
    dm.add_argument("--poly-terms", default="", dest="poly_terms", help="Comma-separated polynomial terms formatted as 'covariate_power' (e.g., 'age_2,bmi_3'). Pre-formatted by the processor.")
    dm.add_argument("--design-mat", required=True, dest="design_mat", help="Output path for the design matrix.")
    dm.add_argument("--target-vals", required=True, dest="target_vals", help="Output path for the target regressor values.")
    dm.add_argument("--verbose", action="store_true", help="Enable verbose debug output.")

    args = parser.parse_args()
    if args.command == "generate-design-matrix":
        _cli_generate_design_matrix(args)


if __name__ == "__main__":
    main()
