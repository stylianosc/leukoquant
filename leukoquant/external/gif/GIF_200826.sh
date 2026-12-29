#!/bin/bash
# Modified by Stylianos Charalampous on 20/08/2026

# Exit on error
set -euo pipefail

# Default values
filename=""
mask=""
output_folder=""
verbose=0
threads=1
db_path="/GIF/db_mri_reface/db.xml"
# The settings that change the result, with the defaults of leukoquant/utils/gif_settings.py, which explains them. LeukoQuant always gives
# all of them.
similarity=lncc
regbe=0.005
regjl=0.0001
temper=0.15
lncc_ker=-2.5
segpt=0.2
segmask=1
# Built from external/gif/gif_source; external/gif/README.md explains its settings
gif_bin_path="/leukoquant/leukoquant/external/gif/bin_cpu"

# need_number <option> <value>: stops unless the value is a number, written as JSON allows it. Its limits are checked by gif_settings.py.
need_number() {
    [[ "$2" =~ ^-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][-+]?[0-9]+)?$ ]] || { echo "Error: $1 needs a number, not '$2'" >&2; exit 1; }
}

# Parse command line arguments
while [ $# -gt 0 ]; do
    case $1 in
        -f | --filename) 
            filename="$2"
            shift 2
            ;;
        -m | --mask)
            mask="$2"
            shift 2
            ;;
        -o | --output-folder)
            output_folder="$2"
            shift 2
            ;;
        -d | --db)
            db_path="$2"
            shift 2
            ;;
        -v | --verbose)
            verbose=1
            shift
            ;;
        -t | --threads)
            threads="$2"
            shift 2
            ;;
        --gif-similarity)
            case "$2" in lncc|nmi) similarity="$2" ;; *) echo "Error: $1 must be lncc or nmi, not '$2'" >&2; exit 1 ;; esac
            shift 2
            ;;
        --gif-regbe) need_number "$1" "$2"; regbe="$2"; shift 2 ;;
        --gif-regjl) need_number "$1" "$2"; regjl="$2"; shift 2 ;;
        --gif-temper) need_number "$1" "$2"; temper="$2"; shift 2 ;;
        --gif-lncc-ker) need_number "$1" "$2"; lncc_ker="$2"; shift 2 ;;
        --gif-segpt) need_number "$1" "$2"; segpt="$2"; shift 2 ;;
        --gif-segmask)
            case "$2" in 0|1) segmask="$2" ;; *) echo "Error: $1 must be 0 or 1, not '$2'" >&2; exit 1 ;; esac
            shift 2
            ;;
        *)
            echo "Unknown parameter: $1" >&2
            exit 1
            ;;
    esac
done

# Validate required parameters
if [ -z "$filename" ] || [ -z "$output_folder" ]; then
    echo "Usage: $0 -f|--filename <input_nifti> -o|--output-folder <output_dir> [options]" >&2
    echo "Options:" >&2
    echo "  -m, --mask <mask_file>      Brain mask file" >&2
    echo "  -d, --db <db_file>          GIF database file (default: /GIF/GIF/db_mri_reface/db.xml)" >&2
    echo "  -v, --verbose              Enable verbose output" >&2
    echo "  -t, --threads <num_threads> Number of threads" >&2
    echo "  --gif-similarity, --gif-regbe, --gif-regjl, --gif-temper, --gif-lncc-ker, --gif-segpt, --gif-segmask" >&2
    echo "                             Settings of GIF, see 'leukoquant process-gif --help'" >&2
    exit 1
fi

log() {
    echo "[$(date +'%Y-%m-%d %H:%M:%S')] $1"
}

# Check if input file exists
if [ ! -f "$filename" ]; then
    log "Error: Input file not found: $filename" >&2
    exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$output_folder"

# Prepare mask parameter
mask_param=""
if [ -n "$mask" ]; then
    if [ ! -f "$mask" ]; then
        log "Warning: Mask file not found: $mask" >&2
    else
        mask_param="-mask $mask"
    fi
fi

log "Starting GIF processing for $filename"
log "Output directory: $output_folder"
[ -n "$mask" ] && log "Using mask: $mask"

# The settings, in the log and next to the results: LeukoQuant compares the record before it takes a result for a finished one.
log "GIF settings: similarity $similarity, regbe $regbe, regjl $regjl, temper $temper, lncc_ker $lncc_ker, segpt $segpt, segmask $segmask"
program_sha256=$(python3 -c 'import hashlib, sys; print(hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest())' "$gif_bin_path/seg_GIF")
cat > "$output_folder/gif_settings.json" <<RECORD
{"similarity": "$similarity", "regbe": $regbe, "regjl": $regjl, "temper": $temper, "lncc_ker": $lncc_ker, "segpt": $segpt, "segmask": $segmask,
 "program_sha256": "$program_sha256"}
RECORD
similarity_option=()
[ "$similarity" = lncc ] || similarity_option=(-regNMI)

log "========== DIAGNOSTICS BEFORE RUN =========="
log "System Memory:"
free -h || echo "(free command unavailable)"
log "System Limits:"
ulimit -a || true
log "OMP/Threading Environment:"
env | grep -i "omp\|thread" || true
log "Input NIfTI Details:"
ls -lh "$filename" || true
log "Checking GIF DB & Binaries:"
ls -lh "$db_path" || true
ls -lh "$gif_bin_path/seg_GIF" || true
# Removing file command as it's not available in the container
log "============================================"

# Ensure the program is executable (git checkouts may strip the bit)
chmod +x "$gif_bin_path/seg_GIF" 2>/dev/null || true

# Run GIF segmentation.
# GNU time's -o flag opens the target path as a fresh file descriptor, which
# on NFS causes it to write the timing block at a different byte offset than
# the main stdout stream, leaving null-byte gaps in the log file.  Writing
# the timing summary to a local temp file and cat-ing it afterwards guarantees
# all output flows through the same fd 1 sequentially and eliminates the nulls.
_time_out=$(mktemp /tmp/gif_time_XXXXXX)
set +e
/usr/bin/time -v -o "$_time_out" \
"$gif_bin_path/seg_GIF" \
    -in "$filename" \
    -db "$db_path" \
    -v 1 \
    -out "$output_folder/" \
    ${similarity_option[@]+"${similarity_option[@]}"} \
    -temper "$temper" \
    $mask_param \
    -omp "$threads" \
    -lncc_ker "$lncc_ker" \
    -regBE "$regbe" \
    -regJL "$regjl" \
    -segPT "$segpt" \
    -segmask "$segmask"

exit_code=$?
set -e
cat "$_time_out"
rm -f "$_time_out"

if [ $exit_code -ne 0 ]; then
    log "Error: GIF processing failed with exit code $exit_code" >&2
    if [ $exit_code -eq 139 ]; then
        log "CRITICAL ERROR: Exit Code 139 indicates a SIGSEGV (Signal 11 / Segmentation Fault)." >&2
        log "This means seg_GIF accessed invalid memory. Possible causes:" >&2
        log "  1. Thread stack limit exceeded (try increasing OMP_STACKSIZE further or setting ulimit -s unlimited)." >&2
        log "  2. Corrupt, Float64, or incompatible input NIfTI file ($filename)." >&2
        log "  3. Incomplete, corrupted, or unreadable GIF database at $db_path." >&2
        log "  4. Singularity/OS library incompatibilities (glibc mismatch)." >&2
        log "Attempting to retrieve kernel termination logs:" >&2
        dmesg -T | grep -i "seg_gif\|segfault\|error 4" | tail -n 10 || echo "(dmesg logs unavailable; typically requires root)" >&2
    fi
    exit $exit_code
fi

log "GIF processing completed successfully"
log "Results saved to: $output_folder"

exit 0

