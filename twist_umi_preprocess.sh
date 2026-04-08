#!/usr/bin/env bash
# ==============================================================================
# twist_umi_consensus_preprocess.sh                                    v1.5.1
#
# FASTQ (demultiplexed, PE150) -> duplex-consensus BAM preprocessing pipeline
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
#
# SPEED IMPROVEMENTS IN v1.5.1:
#   1. --parallel-samples N  : run N samples concurrently; each subshell gets
#                              THREADS/N CPUs. Independent module environments,
#                              per-sample log files, safe checkpoint isolation.
#   2. Module caching        : _LAST_TOOLSET tracks the active module set per
#                              process; module purge+load is skipped when the
#                              same toolset is already active. Saves ~15-30s/sample.
#   3. Remove useless index  : samtools index on ALIGNED_BAM (step 08) and
#                              CONS_ALIGNED (step 16) are removed. Neither index
#                              is ever read by downstream tools. MergeBamAlignment
#                              does not require an index on its ALIGNED input and
#                              creates the index on its OUTPUT via CREATE_INDEX=true.
#                              Saves 30-90s per sample on large BAMs.
#   4. fgbio --threads       : CallDuplexConsensusReads is the most CPU-intensive
#                              single-threaded step; now uses min(8,EFF_THREADS).
#   5. --bg-qc               : background QC within a sample. Two safe overlaps:
#                              (a) FastQC raw runs in background while cutadapt
#                                  runs in foreground (both read MERGED_R1/R2,
#                                  write to separate output files).
#                              (b) CollectHsMetrics + CollectAlignmentSummary +
#                                  CollectInsertSizeMetrics run in background while
#                                  GroupReadsByUmi runs in foreground (all read
#                                  PRE_CONS_BAM, write to separate output files).
#                              Background job failures are warnings, not fatal.
#                              Cleanup-intermediate interactions are guarded:
#                              background jobs are waited on before any file they
#                              read is deleted.
#
# ALL PREVIOUS FIXES PRESERVED:
#   - bwa -Y (soft-clip supplementary)
#   - bwa -K 100000000 (prevent aux-parse truncation bug in bwa 0.7.17)
#   - READ_GROUP_NAME="${SAMPLE}" in FastqToSam (prevent READ_GROUP_NOT_FOUND)
#   - Non-interleaved SamToFastq (prevent bwa -p zero-CIGAR edge case)
#   - picard SortSam SO=queryname on consensus unaligned BAM before step 17
#     (prevent MergeBamAlignment "behind unmapped reads" crash with numeric names)
#   - IFS-safe MIN_READS array for fgbio --min-reads
#   - Empty consensus guard (0 reads ? skip steps 15-20, warn, no failure)
#   - LMOD resets set -e/pipefail: always call 'set -euo pipefail' after modules
#   - multiqc (lowercase) module name
#   - VALIDATION_STRINGENCY=LENIENT for CollectAlignmentSummaryMetrics
#   - ckpt_clear before each re-run step (prevent stale checkpoints)
#
# USAGE:
#   bash   twist_umi_consensus_preprocess.sh [OPTIONS]
#   sbatch twist_umi_consensus_preprocess.sh [OPTIONS]
#
# EXAMPLE (parallel, 3 samples × 8 threads each on a 24-core node):
#   sbatch --cpus-per-task=24 twist_umi_consensus_preprocess.sh \
#     --input-dir /path/to/fastqs --output-dir ./out \
#     --sample-sheet samples.txt --reference hg38.fasta \
#     --target-bed panel.bed --parallel-samples 3 --bg-qc
# ==============================================================================
# SBATCH directives:
#SBATCH --job-name=twist_umi_preprocess
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --time=48:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

# -- Script identity ------------------------------------------------------------
readonly SCRIPT_VERSION="1.5.1"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"

# -- Compute defaults -----------------------------------------------------------
THREADS="${SLURM_CPUS_PER_TASK:-8}"
SORT_THREADS=4
JAVA_MEM="8g"

# bwa -K: 100 Mbp chunks prevent the bwa 0.7.17 aux-field truncation bug
# (GATK best-practice workaround for [E::aux_parse] errors).
BWA_CHUNK=100000000

# -- Module versions ------------------------------------------------------------
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"   # NOTE: lowercase 'multiqc'
MOD_R="R/4.4.2-foss-2022a-bare"                # optional; for InsertSizeMetrics PDF
BASE_MODULES=""

# -- Adapter sequences ----------------------------------------------------------
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# -- Twist-recommended pipeline parameters -------------------------------------
# MIN_READS split via explicit IFS=' ' in step 14 to bypass global IFS=$'\n\t'.
MIN_READS="2 1 1"
ERROR_RATE_PRE_UMI=45
ERROR_RATE_POST_UMI=30
MIN_BASE_QUALITY=30
GROUP_MIN_MAPQ=10
GROUP_EDITS=1

# -- Cutadapt defaults ----------------------------------------------------------
CUTADAPT_MIN_LENGTH=36
CUTADAPT_QUALITY=20

# -- Feature flags --------------------------------------------------------------
DO_BQSR=false
DO_CLEANUP=false
DO_INTERMEDIATE_CLEANUP=false
DO_BG_QC=false         # background QC within a sample (--bg-qc)
PARALLEL_SAMPLES=1     # number of samples to run concurrently (--parallel-samples N)
FORCE=false

# -- Required arguments ---------------------------------------------------------
INPUT_DIR=""
OUTPUT_DIR=""
SAMPLE_SHEET=""
REFERENCE=""
TARGET_BED=""
BAIT_BED=""
KNOWN_SITES_LIST=()
REFERENCE_DICT=""
TARGET_INTERVAL_LIST=""
BAIT_INTERVAL_LIST=""
LOGFILE=""
CHECKPOINT_BASE=""

# -- Module caching -------------------------------------------------------------
# Tracks the last-loaded toolset in the current process to skip redundant
# module purge+load cycles. Reset to "" at the start of each process_sample
# call so subshells don't inherit stale state from the parent.
_LAST_TOOLSET=""

# ==============================================================================
# LOGGING
#   Pipeline messages  -> screen AND log file (tee)
#   Tool stdout/stderr -> log file only (run_tool / direct redirects)
# ==============================================================================
_ts()   { date '+%H:%M:%S'; }
log()   { printf "[%s INFO ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
warn()  { printf "[%s WARN ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
error() { printf "[%s ERROR]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
step()  { printf "\n======  %s  ======\n" "$*"     | tee -a "${LOGFILE:-/dev/null}"; }
die()   { error "$*"; exit 1; }

# run_tool LABEL CMD [ARGS...]
run_tool() {
    local label="$1"; shift
    log "  -> ${label}"
    if ! "$@" >> "${LOGFILE}" 2>&1; then
        local rc=$?
        error "  FAILED: ${label}  (exit ${rc}) -- details in log: ${LOGFILE}"
        return $rc
    fi
}

# check_output FILE LABEL
check_output() {
    local file="$1" label="${2:-output file}"
    if [[ ! -f "$file" || ! -s "$file" ]]; then
        die "Expected ${label} not found or empty: ${file}"
    fi
}

# do_intermediate_cleanup LABEL FILE [FILE ...]
do_intermediate_cleanup() {
    [[ "$DO_INTERMEDIATE_CLEANUP" != true ]] && return
    local label="$1"; shift
    log "  [CLEANUP] Removing obsolete intermediates after ${label}"
    local f sz
    for f in "$@"; do
        [[ -e "$f" || -L "$f" ]] || continue
        sz=$(du -sh "$f" 2>/dev/null | awk '{print $1}') || sz="?"
        rm -f "$f" "${f%.bam}.bai" "${f}.bai"
        log "    Removed: $(basename "$f") [${sz}]"
    done
}

# ==============================================================================
# BACKGROUND JOB HELPERS
# ==============================================================================
# Per-sample background job tracking (arrays reset at start of each sample).
_BG_PIDS=()
_BG_NAMES=()
_BG_LOGS=()

# bg_submit LABEL BG_LOG_FILE CMD [ARGS...]
#   Launches CMD in a background subshell, recording output to BG_LOG_FILE.
#   The calling process must have already run activate_tools for the required
#   toolset so that the PATH/env vars are inherited by the subshell.
bg_submit() {
    local label="$1" bg_log="$2"; shift 2
    log "  -> ${label} [background]"
    (set -euo pipefail; "$@") >> "$bg_log" 2>&1 &
    _BG_PIDS+=($!)
    _BG_NAMES+=("$label")
    _BG_LOGS+=("$bg_log")
}

# bg_wait_all [--nonfatal]
#   Waits for all tracked background jobs. By default, returns 1 if any failed.
#   With --nonfatal, failures are warnings and the return is always 0.
bg_wait_all() {
    local nonfatal=false
    [[ "${1:-}" == "--nonfatal" ]] && nonfatal=true

    local any_failed=false i
    for i in "${!_BG_PIDS[@]}"; do
        local pid="${_BG_PIDS[$i]}"
        local name="${_BG_NAMES[$i]}"
        local bg_log="${_BG_LOGS[$i]}"
        if wait "$pid"; then
            log "  [OK] ${name} [background done]"
        else
            if [[ "$nonfatal" == true ]]; then
                warn "  ${name} [background FAILED -- non-fatal, continuing]"
            else
                error "  FAILED: ${name} [background]"
                any_failed=true
            fi
        fi
        [[ -f "$bg_log" ]] && { cat "$bg_log" >> "${LOGFILE}"; rm -f "$bg_log"; }
    done
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()
    [[ "$any_failed" == true ]] && return 1
    return 0
}

# ==============================================================================
# USAGE
# ==============================================================================
usage() {
cat <<EOF
USAGE
  bash   ${SCRIPT_NAME} [OPTIONS]
  sbatch ${SCRIPT_NAME} [OPTIONS]

REQUIRED
  --input-dir   DIR   Directory containing input FASTQ.gz files
  --output-dir  DIR   Output directory (created if absent)
  --sample-sheet FILE One-column file with sample IDs (one per line)
  --reference   FILE  Reference genome FASTA (requires .fai and .dict)
  --target-bed  FILE  Target-regions BED file

OPTIONAL
  --bait-bed    FILE  Bait/probe BED  [default: same as --target-bed]
  --known-sites FILE  VCF for BQSR (repeat for multiple files)
  --threads     INT   Total CPU threads  [default: \$SLURM_CPUS_PER_TASK or 8]
  --java-mem    STR   Java heap size  [default: ${JAVA_MEM}]
  --min-reads   STR   CallDuplexConsensusReads min-reads  [default: "${MIN_READS}"]
  --bwa-chunk   INT   bwa -K chunk size in bp  [default: ${BWA_CHUNK}]
  --parallel-samples N  Run N samples concurrently; threads are divided among them.
                        Requires enough CPUs: ideally N * threads-per-sample.
                        [default: 1]
  --bg-qc             Run QC steps (FastQC, metrics) in background while the
                        main pipeline proceeds. Reduces wall time within a sample.
                        QC failures are non-fatal warnings.  [default: off]
  --cleanup           Remove per-sample tmp directory on success
  --cleanup-intermediate  Remove specific large intermediate files as soon as safe
  --force             Ignore checkpoints; re-run all steps
  --base-modules STR  Space-separated base modules to load first

MODULE OVERRIDES
  --mod-bwa STR       [default: ${MOD_BWA}]
  --mod-samtools STR  [default: ${MOD_SAMTOOLS}]
  --mod-fastqc STR    [default: ${MOD_FASTQC}]
  --mod-cutadapt STR  [default: ${MOD_CUTADAPT}]
  --mod-picard STR    [default: ${MOD_PICARD}]
  --mod-fgbio STR     [default: ${MOD_FGBIO}]
  --mod-gatk STR      [default: ${MOD_GATK}]
  --mod-multiqc STR   [default: ${MOD_MULTIQC}]
  --mod-r STR         [default: ${MOD_R}] (pass empty string to disable)

  --help              Print this message and exit

PERFORMANCE TIPS
  For a 24-core node with 3 samples:
    --threads 24 --parallel-samples 3 --bg-qc --cleanup-intermediate

  For a single large sample on 16 cores:
    --threads 16 --bg-qc

EOF
}

# ==============================================================================
# ARGUMENT PARSING
# ==============================================================================
parse_args() {
    [[ $# -eq 0 ]] && { usage; exit 0; }
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --input-dir)             INPUT_DIR="$2";           shift 2 ;;
            --output-dir)            OUTPUT_DIR="$2";          shift 2 ;;
            --sample-sheet)          SAMPLE_SHEET="$2";        shift 2 ;;
            --reference)             REFERENCE="$2";           shift 2 ;;
            --target-bed)            TARGET_BED="$2";          shift 2 ;;
            --bait-bed)              BAIT_BED="$2";            shift 2 ;;
            --known-sites)           KNOWN_SITES_LIST+=("$2"); shift 2 ;;
            --threads)               THREADS="$2";             shift 2 ;;
            --java-mem)              JAVA_MEM="$2";            shift 2 ;;
            --min-reads)             MIN_READS="$2";           shift 2 ;;
            --bwa-chunk)             BWA_CHUNK="$2";           shift 2 ;;
            --parallel-samples)      PARALLEL_SAMPLES="$2";   shift 2 ;;
            --bg-qc)                 DO_BG_QC=true;           shift   ;;
            --cleanup)               DO_CLEANUP=true;          shift   ;;
            --cleanup-intermediate)  DO_INTERMEDIATE_CLEANUP=true; shift ;;
            --force)                 FORCE=true;               shift   ;;
            --base-modules)          BASE_MODULES="$2";        shift 2 ;;
            --mod-bwa)               MOD_BWA="$2";             shift 2 ;;
            --mod-samtools)          MOD_SAMTOOLS="$2";       shift 2 ;;
            --mod-fastqc)            MOD_FASTQC="$2";         shift 2 ;;
            --mod-cutadapt)          MOD_CUTADAPT="$2";       shift 2 ;;
            --mod-picard)            MOD_PICARD="$2";          shift 2 ;;
            --mod-fgbio)             MOD_FGBIO="$2";          shift 2 ;;
            --mod-gatk)              MOD_GATK="$2";           shift 2 ;;
            --mod-multiqc)           MOD_MULTIQC="$2";        shift 2 ;;
            --mod-r)                 MOD_R="$2";              shift 2 ;;
            --help|-h)               usage; exit 0 ;;
            *) die "Unknown argument: '$1'. See --help." ;;
        esac
    done
}

# ==============================================================================
# VALIDATION
# ==============================================================================
validate_inputs() {
    local ok=true
    [[ -z "$INPUT_DIR"    ]] && { error "--input-dir is required";    ok=false; }
    [[ -z "$OUTPUT_DIR"   ]] && { error "--output-dir is required";   ok=false; }
    [[ -z "$SAMPLE_SHEET" ]] && { error "--sample-sheet is required"; ok=false; }
    [[ -z "$REFERENCE"    ]] && { error "--reference is required";    ok=false; }
    [[ -z "$TARGET_BED"   ]] && { error "--target-bed is required";   ok=false; }
    [[ "$ok" == false ]] && die "Missing required arguments. Use --help for usage."

    [[ -d "$INPUT_DIR"    ]] || die "Input directory not found: ${INPUT_DIR}"
    [[ -f "$SAMPLE_SHEET" ]] || die "Sample sheet not found: ${SAMPLE_SHEET}"
    [[ -f "$REFERENCE"    ]] || die "Reference FASTA not found: ${REFERENCE}"
    [[ -f "$TARGET_BED"   ]] || die "Target BED not found: ${TARGET_BED}"
    [[ -f "${REFERENCE}.fai" ]] \
        || die "Reference .fai missing. Run: samtools faidx ${REFERENCE}"

    if   [[ -f "${REFERENCE%.fa}.dict"    ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict" ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"        ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else
        die "Picard sequence dictionary not found for ${REFERENCE}
       Run: java -jar picard.jar CreateSequenceDictionary R=${REFERENCE}"
    fi

    local bwt_found=false
    for _bwt in "${REFERENCE}.bwt" "${REFERENCE%.fa}.bwt" "${REFERENCE%.fasta}.bwt"; do
        [[ -f "$_bwt" ]] && { bwt_found=true; break; }
    done
    [[ "$bwt_found" == true ]] || die "BWA index (.bwt) not found. Run: bwa index ${REFERENCE}"

    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "Known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index not found: ${vcf}.tbi"
    done
    [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] && DO_BQSR=true

    if [[ -n "$BAIT_BED" ]]; then
        [[ -f "$BAIT_BED" ]] || die "Bait BED not found: ${BAIT_BED}"
    else
        warn "No --bait-bed provided; using target BED as bait proxy"
        BAIT_BED="$TARGET_BED"
    fi

    [[ "$PARALLEL_SAMPLES" -ge 1 ]] 2>/dev/null \
        || die "--parallel-samples must be a positive integer"
}

# ==============================================================================
# MODULE SYSTEM
# ==============================================================================
init_modules() {
    if ! declare -f module &>/dev/null; then
        local found=false
        for _init in \
            /apps/lmod/lmod/init/bash \
            /etc/profile.d/lmod.sh \
            /usr/share/lmod/lmod/init/bash \
            /opt/ohpc/admin/lmod/lmod/init/bash; do
            if [[ -f "$_init" ]]; then
                # shellcheck source=/dev/null
                source "$_init"; found=true; break
            fi
        done
        $found || die "LMOD init script not found."
    fi
    log "Module system ready"
}

# activate_tools TOOLSET
#
# Module caching (v1.5.1 optimization):
#   If the requested toolset is already active in the current process
#   (_LAST_TOOLSET == toolset), skip module purge+load entirely. This saves
#   ~0.5–1s per call, which adds up to 15–30s per sample across 20+ steps.
#
#   Cache is per-process: each parallel sample subshell has its own _LAST_TOOLSET
#   (inherited from parent, then reset to "" at the start of process_sample so
#   the subshell starts clean).
#
# LMOD note: module loading silently resets 'set -e' / 'set -o pipefail' via
# eval. We always restore them at the end of this function.
activate_tools() {
    local toolset="$1"

    # Cache hit: same toolset already loaded in this process — skip reload.
    if [[ "$_LAST_TOOLSET" == "$toolset" ]]; then
        return 0
    fi

    {
        module purge 2>/dev/null || true
        # shellcheck disable=SC2086
        [[ -n "$BASE_MODULES" ]] && module load $BASE_MODULES
        case "$toolset" in
            bwa)      module load "$MOD_BWA"      "$MOD_SAMTOOLS" ;;
            fastqc)   module load "$MOD_FASTQC"                   ;;
            cutadapt) module load "$MOD_CUTADAPT"                 ;;
            picard)   module load "$MOD_PICARD"   "$MOD_SAMTOOLS" ;;
            fgbio)    module load "$MOD_FGBIO"                    ;;
            gatk)     module load "$MOD_GATK"     "$MOD_SAMTOOLS" ;;
            samtools) module load "$MOD_SAMTOOLS"                  ;;
            multiqc)  module load "$MOD_MULTIQC"                  ;;
            *)        echo "activate_tools: unknown toolset '${toolset}'" >&2; exit 1 ;;
        esac
    } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail
    _LAST_TOOLSET="$toolset"
}

# load_r_module: load R on top of the current environment (no purge).
load_r_module() {
    [[ -z "$MOD_R" ]] && return 1
    { module load "$MOD_R"; } >> "${LOGFILE:-/dev/null}" 2>&1 || {
        warn "Could not load R module '${MOD_R}'; PDF histogram will be skipped"
        set -euo pipefail; return 1
    }
    set -euo pipefail
    # Append +R to cache tag so next activate_tools call detects the state change
    _LAST_TOOLSET="${_LAST_TOOLSET}+R"
    return 0
}

probe_modules() {
    log "Probing module groups..."
    log "  Selected versions:"
    log "    BWA      : ${MOD_BWA}"
    log "    SAMtools : ${MOD_SAMTOOLS}"
    log "    FastQC   : ${MOD_FASTQC}"
    log "    cutadapt : ${MOD_CUTADAPT}"
    log "    picard   : ${MOD_PICARD}"
    log "    fgbio    : ${MOD_FGBIO}"
    log "    GATK     : ${MOD_GATK}"
    log "    MultiQC  : ${MOD_MULTIQC}"
    log "    R        : ${MOD_R:-[not configured]}"
    log "    bwa -K   : ${BWA_CHUNK}"

    local failed=0
    for toolset in bwa fastqc cutadapt picard fgbio gatk multiqc; do
        # Force reload even if cache says loaded (we're probing sequentially)
        _LAST_TOOLSET=""
        if activate_tools "$toolset"; then
            log "  [OK] ${toolset}"
        else
            warn "  [FAIL] ${toolset} -- module load failed"
            (( failed++ )) || true
        fi
    done

    if [[ -n "$MOD_R" ]]; then
        _LAST_TOOLSET=""; activate_tools picard
        if load_r_module; then log "  [OK] R"
        else warn "  [WARN] R module unavailable; InsertSizeMetrics PDF skipped"; fi
    fi

    { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail
    _LAST_TOOLSET=""   # reset cache after probe
    [[ $failed -gt 0 ]] && die "${failed} module group(s) failed. Check --mod-* overrides."
    log "Module probe passed"
}

# ==============================================================================
# CHECKPOINT SYSTEM
# ==============================================================================
ckpt_done()  { [[ "$FORCE" == true ]] && return 1; [[ -f "${CHECKPOINT_BASE}/${1}/${2}.done" ]]; }
ckpt_mark()  { mkdir -p "${CHECKPOINT_BASE}/${1}"; touch "${CHECKPOINT_BASE}/${1}/${2}.done"; log "  [DONE] checkpoint: ${2}"; }
ckpt_clear() { rm -f "${CHECKPOINT_BASE}/${1}/${2}.done"; }

# ==============================================================================
# DISK SPACE CHECK
# ==============================================================================
check_disk_space() {
    local target_dir="$1" required_gb="${2:-150}"
    mkdir -p "$target_dir"
    local avail_kb avail_gb mount_point
    avail_kb=$(df --output=avail "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || avail_kb=0
    avail_gb=$(( avail_kb / 1048576 ))
    mount_point=$(df --output=target "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || mount_point="?"
    if [[ $avail_gb -lt $required_gb ]]; then
        warn "LOW DISK SPACE on ${mount_point}: ${avail_gb} GB available (>=${required_gb} GB recommended)"
    else
        log "Disk space OK: ${avail_gb} GB available on ${mount_point}"
    fi
}

# ==============================================================================
# INTERVAL LIST PREPARATION  (once per output directory, cached)
# ==============================================================================
prepare_interval_lists() {
    local scratch="${OUTPUT_DIR}/tmp/intervals"
    mkdir -p "$scratch"
    TARGET_INTERVAL_LIST="${scratch}/target.interval_list"
    BAIT_INTERVAL_LIST="${scratch}/bait.interval_list"

    if [[ -f "$TARGET_INTERVAL_LIST" && -f "$BAIT_INTERVAL_LIST" && "$FORCE" != true ]]; then
        log "Interval lists already present, skipping conversion"; return
    fi

    activate_tools picard
    log "Converting BED -> Picard interval lists..."

    local -A BEDS=(  [target]="$TARGET_BED"           [bait]="$BAIT_BED" )
    local -A ILISTS=([target]="$TARGET_INTERVAL_LIST" [bait]="$BAIT_INTERVAL_LIST" )

    for key in target bait; do
        local bed="${BEDS[$key]}" ilist="${ILISTS[$key]}" clean_bed="${scratch}/${key}_clean.bed"
        tr -d '\r' < "$bed" \
            | grep -v -E '^[[:space:]]*(browser|track)[[:space:]]' \
            | grep -v '^[[:space:]]*$' \
            > "$clean_bed"
        run_tool "BedToIntervalList (${key})" \
            java -Xmx4g -jar "${EBROOTPICARD}/picard.jar" BedToIntervalList \
                I="$clean_bed" O="$ilist" SD="$REFERENCE_DICT"
        check_output "$ilist" "interval list (${key})"
        log "  ${key}: ${ilist}"
    done
}

# ==============================================================================
# FASTQ DISCOVERY
# ==============================================================================
R1_FILES=()
R2_FILES=()

find_fastqs() {
    local sample="$1"
    # Use process substitution + grep -F for fixed-string sample-ID matching.
    # This is both safe (hyphens/dots in sample IDs don't break regex) and fast.
    mapfile -t R1_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R1\.fastq\.gz$' | sort
    )
    mapfile -t R2_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R2\.fastq\.gz$' | sort
    )
    [[ ${#R1_FILES[@]} -gt 0 ]] \
        || die "[${sample}] No R1 FASTQ files found matching *_${sample}_*_R1.fastq.gz"
    [[ ${#R1_FILES[@]} -eq ${#R2_FILES[@]} ]] \
        || die "[${sample}] R1/R2 count mismatch: ${#R1_FILES[@]} R1 vs ${#R2_FILES[@]} R2"
    log "[${sample}] Found ${#R1_FILES[@]} lane(s):"
    for i in "${!R1_FILES[@]}"; do
        log "  R1: $(basename "${R1_FILES[$i]}")"
        log "  R2: $(basename "${R2_FILES[$i]}")"
    done
}

# ==============================================================================
# PER-SAMPLE PROCESSING
# ==============================================================================
process_sample() {
    local SAMPLE="$1"

    # -- Reset module cache for this process/subshell ---------------------------
    # Each parallel subshell inherits _LAST_TOOLSET from the parent. Reset it so
    # the first activate_tools call in this sample does a real module load.
    _LAST_TOOLSET=""

    # -- Reset background job tracking -----------------------------------------
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    # -- Thread allocation ------------------------------------------------------
    # When running N samples in parallel, each gets THREADS/N for bwa/samtools.
    # fgbio consensus threads are capped at 8 (diminishing returns above that).
    local EFF_THREADS=$(( THREADS / PARALLEL_SAMPLES ))
    EFF_THREADS=$(( EFF_THREADS < 1 ? 1 : EFF_THREADS ))
    local EFF_SORT=$(( EFF_THREADS / 2 ))
    EFF_SORT=$(( EFF_SORT < 1 ? 1 : EFF_SORT ))
    EFF_SORT=$(( EFF_SORT > SORT_THREADS ? SORT_THREADS : EFF_SORT ))
    local EFF_CONSENSUS=$(( EFF_THREADS < 8 ? EFF_THREADS : 8 ))

    local TMP="${OUTPUT_DIR}/tmp/${SAMPLE}"
    local QC="${OUTPUT_DIR}/qc/${SAMPLE}"
    local FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.final.bam"

    mkdir -p "$TMP" "$QC"
    step "SAMPLE: ${SAMPLE}  [threads: bwa=${EFF_THREADS}, sort=${EFF_SORT}, consensus=${EFF_CONSENSUS}]"

    # -- File paths (all prefixed with SAMPLE for MultiQC disambiguation) ------
    local MERGED_R1="${TMP}/${SAMPLE}_R1.fastq.gz"
    local MERGED_R2="${TMP}/${SAMPLE}_R2.fastq.gz"
    local TRIMMED_R1="${TMP}/${SAMPLE}_trimmed_R1.fastq.gz"
    local TRIMMED_R2="${TMP}/${SAMPLE}_trimmed_R2.fastq.gz"
    local UBAM="${TMP}/${SAMPLE}_unaligned.bam"
    local UBAM_UMI="${TMP}/${SAMPLE}_unaligned_umi.bam"
    local ALIGN_R1="${TMP}/${SAMPLE}_align_R1.fastq.gz"
    local ALIGN_R2="${TMP}/${SAMPLE}_align_R2.fastq.gz"
    local ALIGNED_BAM="${TMP}/${SAMPLE}_aligned.bam"
    local MERGED_BAM="${TMP}/${SAMPLE}_merged.bam"
    local RECAL_BAM="${TMP}/${SAMPLE}_recalibrated.bam"
    local PRE_CONS_BAM="$MERGED_BAM"
    local GROUPED_BAM="${TMP}/${SAMPLE}_grouped.bam"
    local CONS_UBAM="${TMP}/${SAMPLE}_consensus_unaligned.bam"
    local CONS_UBAM_QS="${TMP}/${SAMPLE}_consensus_unaligned_qs.bam"
    local CONS_R1="${TMP}/${SAMPLE}_consensus_R1.fastq.gz"
    local CONS_R2="${TMP}/${SAMPLE}_consensus_R2.fastq.gz"
    local CONS_ALIGNED="${TMP}/${SAMPLE}_consensus_aligned.bam"
    local CONS_MERGED="${TMP}/${SAMPLE}_consensus_merged.bam"

    # --------------------------------------------------------------------------
    # STEP 01 -- Merge FASTQ lanes
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 01 -- Merge FASTQ lanes"
    if ckpt_done "$SAMPLE" "01_merge_fastqs"; then log "Step 01 already done, skipping"
    else
        find_fastqs "$SAMPLE"
        if [[ ${#R1_FILES[@]} -eq 1 ]]; then
            ln -sf "$(realpath "${R1_FILES[0]}")" "$MERGED_R1"
            ln -sf "$(realpath "${R2_FILES[0]}")" "$MERGED_R2"
            log "[${SAMPLE}] Single lane -- symlinked"
        else
            log "[${SAMPLE}] Multiple lanes -- concatenating"
            cat "${R1_FILES[@]}" > "$MERGED_R1"
            cat "${R2_FILES[@]}" > "$MERGED_R2"
        fi
        ckpt_mark "$SAMPLE" "01_merge_fastqs"
    fi

    # --------------------------------------------------------------------------
    # STEPS 02 + 03 -- FastQC (raw) and Cutadapt
    #
    # BACKGROUND QC OPTIMIZATION (--bg-qc):
    #   Both tools read MERGED_R1/R2 and write to completely separate outputs
    #   (QC dir vs TMP trimmed FASTQs). It is safe to run them concurrently.
    #   When only one of the two checkpoints is missing, the respective step
    #   runs alone (sequential fallback preserving checkpoint semantics).
    # --------------------------------------------------------------------------
    local need02=true need03=true
    ckpt_done "$SAMPLE" "02_fastqc_raw" && need02=false || true
    ckpt_done "$SAMPLE" "03_cutadapt"  && need03=false || true

    if [[ "$DO_BG_QC" == true && "$need02" == true && "$need03" == true ]]; then
        step "[${SAMPLE}] Steps 02+03 -- FastQC (raw) + Cutadapt [parallel]"

        # Launch FastQC in background (inherits PATH with fastqc binary after
        # activate_tools fastqc). Module purge in subsequent activate_tools
        # calls does not affect already-launched subprocesses.
        activate_tools fastqc
        local bg02_log="${TMP}/bg_02_fastqc.log"
        bg_submit "FastQC raw [background]" "$bg02_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"

        # Cutadapt in foreground
        activate_tools cutadapt
        log "  R1 adapter : ${ADAPTER_R1}"
        log "  R2 adapter : ${ADAPTER_R2}"
        log "  Quality cutoff: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}"
        run_tool "cutadapt" \
            cutadapt \
                -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
                --quality-cutoff "${CUTADAPT_QUALITY}" \
                --minimum-length "${CUTADAPT_MIN_LENGTH}" \
                --cores "${EFF_THREADS}" \
                --json "${QC}/${SAMPLE}.cutadapt.json" \
                -o "${TRIMMED_R1}" -p "${TRIMMED_R2}" \
                "${MERGED_R1}" "${MERGED_R2}"
        check_output "$TRIMMED_R1" "trimmed R1"
        ckpt_mark "$SAMPLE" "03_cutadapt"

        # Wait for background FastQC before any cleanup that touches MERGED files
        if bg_wait_all --nonfatal; then
            ckpt_mark "$SAMPLE" "02_fastqc_raw"
        else
            warn "[${SAMPLE}] FastQC raw (background) failed -- checkpoint not marked, will retry on re-run"
        fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"

    else
        if [[ "$need02" == true ]]; then
            step "[${SAMPLE}] Step 02 -- FastQC (raw)"
            activate_tools fastqc
            run_tool "FastQC (raw)" \
                fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"
            ckpt_mark "$SAMPLE" "02_fastqc_raw"
        else
            log "[${SAMPLE}] Step 02 -- FastQC (raw): already done"
        fi

        if [[ "$need03" == true ]]; then
            step "[${SAMPLE}] Step 03 -- Cutadapt"
            activate_tools cutadapt
            log "  R1 adapter : ${ADAPTER_R1}"
            log "  R2 adapter : ${ADAPTER_R2}"
            log "  Quality cutoff: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}"
            run_tool "cutadapt" \
                cutadapt \
                    -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
                    --quality-cutoff "${CUTADAPT_QUALITY}" \
                    --minimum-length "${CUTADAPT_MIN_LENGTH}" \
                    --cores "${EFF_THREADS}" \
                    --json "${QC}/${SAMPLE}.cutadapt.json" \
                    -o "${TRIMMED_R1}" -p "${TRIMMED_R2}" \
                    "${MERGED_R1}" "${MERGED_R2}"
            check_output "$TRIMMED_R1" "trimmed R1"
            ckpt_mark "$SAMPLE" "03_cutadapt"
        else
            log "[${SAMPLE}] Step 03 -- Cutadapt: already done"
        fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 04 -- FastQC (trimmed)
    # Note: NOT backgrounded when --cleanup-intermediate is active, because
    # step 05 would delete TRIMMED_R1/R2 that FastQC still needs.
    # When --cleanup-intermediate is OFF, TRIMMED files persist; safe to skip.
    # For simplicity we always run step 04 sequentially (impact is minor).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 04 -- FastQC (trimmed)"
    if ckpt_done "$SAMPLE" "04_fastqc_trimmed"; then log "Step 04 already done, skipping"
    else
        activate_tools fastqc
        run_tool "FastQC (trimmed)" \
            fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"
        ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
    fi

    # --------------------------------------------------------------------------
    # STEP 05 -- picard FastqToSam -> unaligned BAM
    #
    # READ_GROUP_NAME="${SAMPLE}": ensures the @RG ID in the unaligned BAM
    # matches the RG tag that bwa embeds in aligned reads, preventing
    # READ_GROUP_NOT_FOUND errors in downstream picard validation.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 05 -- picard FastqToSam"
    if ckpt_done "$SAMPLE" "05_fastq_to_ubam"; then log "Step 05 already done, skipping"
    else
        activate_tools picard
        run_tool "FastqToSam" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" FastqToSam \
                F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" \
                SORT_ORDER=queryname TMP_DIR="${TMP}"
        check_output "$UBAM" "unaligned BAM"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"
        do_intermediate_cleanup "step 05" "$TRIMMED_R1" "$TRIMMED_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 06 -- fgbio CopyUmiFromReadName -> RX tag
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 06 -- fgbio CopyUmiFromReadName"
    if ckpt_done "$SAMPLE" "06_copy_umi"; then log "Step 06 already done, skipping"
    else
        activate_tools fgbio
        run_tool "CopyUmiFromReadName" \
            fgbio --tmp-dir="${TMP}" --compression=1 \
                CopyUmiFromReadName --input="${UBAM}" --output="${UBAM_UMI}"
        check_output "$UBAM_UMI" "UMI-tagged unaligned BAM"

        activate_tools samtools
        local first_rx
        first_rx=$(samtools view "${UBAM_UMI}" | head -1 | grep -o 'RX:Z:[^[:space:]]*' || true)
        if [[ -z "$first_rx" ]]; then
            die "[${SAMPLE}] No RX tags found. Check read names end with ':UMI1+UMI2'."
        fi
        log "[${SAMPLE}] RX tag verified: ${first_rx}"
        ckpt_mark "$SAMPLE" "06_copy_umi"
        do_intermediate_cleanup "step 06" "$UBAM"
    fi

    # --------------------------------------------------------------------------
    # STEP 07 -- picard SamToFastq -> R1 + R2 (non-interleaved)
    # Non-interleaved avoids the bwa -p interleaved parser zero-CIGAR edge case.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 07 -- picard SamToFastq (R1 + R2)"
    if ckpt_done "$SAMPLE" "07_ubam_to_fastq"; then log "Step 07 already done, skipping"
    else
        activate_tools picard
        run_tool "SamToFastq" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
                I="${UBAM_UMI}" F="${ALIGN_R1}" F2="${ALIGN_R2}" \
                INCLUDE_NON_PF_READS=true TMP_DIR="${TMP}"
        check_output "$ALIGN_R1" "R1 FASTQ for alignment"
        ckpt_mark "$SAMPLE" "07_ubam_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 08 -- bwa mem -Y -K (paired) + samtools sort
    #
    # -Y : soft-clip supplementary alignments (required for MergeBamAlignment)
    # -K : larger chunk prevents bwa 0.7.17 aux-field truncation bug
    # No -p: standard paired mode (not interleaved) avoids zero-CIGAR records
    #
    # OPTIMIZATION: samtools index is NOT called here (v1.5.1).
    #   The .bai created previously was never used: MergeBamAlignment does NOT
    #   require an index on its ALIGNED input (it re-sorts internally if needed)
    #   and creates the index on its OUTPUT via CREATE_INDEX=true.
    #   Removing this saves 30-90s per sample on real-size BAMs.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 08 -- bwa mem + samtools sort"
    if ckpt_done "$SAMPLE" "08_align"; then log "Step 08 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "08_align"
        activate_tools bwa
        local rg="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib_${SAMPLE}\tPL:ILLUMINA\tPU:unit_${SAMPLE}"
        log "[${SAMPLE}] Aligning (bwa mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
        bwa mem -Y -K "${BWA_CHUNK}" -t "${EFF_THREADS}" -R "${rg}" \
            "${REFERENCE}" "${ALIGN_R1}" "${ALIGN_R2}" \
            2>> "${LOGFILE}" \
        | samtools sort -@ "${EFF_SORT}" -T "${TMP}/samtools_sort" \
            -o "${ALIGNED_BAM}" - 2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem | samtools sort failed -- see log: ${LOGFILE}"
        check_output "$ALIGNED_BAM" "aligned BAM"
        # Index intentionally omitted: not needed by MergeBamAlignment (step 09)
        ckpt_mark "$SAMPLE" "08_align"
        do_intermediate_cleanup "step 08" "$ALIGN_R1" "$ALIGN_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 09 -- picard MergeBamAlignment (pre-consensus)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 09 -- picard MergeBamAlignment (pre-consensus)"
    if ckpt_done "$SAMPLE" "09_merge_bam"; then log "Step 09 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "09_merge_bam"
        activate_tools picard
        run_tool "MergeBamAlignment" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MergeBamAlignment \
                UNMAPPED="${UBAM_UMI}" ALIGNED="${ALIGNED_BAM}" \
                O="${MERGED_BAM}" R="${REFERENCE}" \
                CLIP_ADAPTERS=false VALIDATION_STRINGENCY=SILENT \
                CREATE_INDEX=true EXPECTED_ORIENTATIONS=FR \
                MAX_GAPS=-1 SO=coordinate ALIGNER_PROPER_PAIR_FLAGS=false \
                TMP_DIR="${TMP}"
        check_output "$MERGED_BAM" "merged BAM"
        ckpt_mark "$SAMPLE" "09_merge_bam"
        do_intermediate_cleanup "step 09" "$UBAM_UMI" "$ALIGNED_BAM"
    fi

    # --------------------------------------------------------------------------
    # STEP 10 -- GATK BQSR [optional]
    # --------------------------------------------------------------------------
    if [[ "$DO_BQSR" == true ]]; then
        step "[${SAMPLE}] Step 10 -- GATK BQSR"
        if ckpt_done "$SAMPLE" "10_bqsr"; then
            log "Step 10 already done, skipping"
            PRE_CONS_BAM="$RECAL_BAM"
        else
            ckpt_clear "$SAMPLE" "10_bqsr"
            activate_tools gatk
            local RECAL_TABLE="${TMP}/${SAMPLE}_bqsr_recal.table"
            local -a ks_args=()
            for vcf in "${KNOWN_SITES_LIST[@]}"; do ks_args+=("--known-sites" "$vcf"); done
            run_tool "BaseRecalibrator" \
                gatk BaseRecalibrator -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    -O "${RECAL_TABLE}" "${ks_args[@]}"
            run_tool "ApplyBQSR" \
                gatk ApplyBQSR -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    --bqsr-recal-file "${RECAL_TABLE}" -O "${RECAL_BAM}"
            check_output "$RECAL_BAM" "recalibrated BAM"
            activate_tools samtools
            run_tool "samtools index (recal)" samtools index "${RECAL_BAM}"
            PRE_CONS_BAM="$RECAL_BAM"
            ckpt_mark "$SAMPLE" "10_bqsr"
            do_intermediate_cleanup "step 10 BQSR" "$MERGED_BAM"
        fi
    else
        log "[${SAMPLE}] Step 10 -- BQSR skipped (no --known-sites provided)"
        PRE_CONS_BAM="$MERGED_BAM"
    fi

    # --------------------------------------------------------------------------
    # STEPS 11 + 12 + 13 -- Metrics and GroupReadsByUmi
    #
    # BACKGROUND QC OPTIMIZATION (--bg-qc):
    #   Steps 11 (CollectHsMetrics) and 12 (CollectAlignmentSummary +
    #   CollectInsertSizeMetrics) only READ PRE_CONS_BAM and write to the QC
    #   directory. Step 13 (GroupReadsByUmi) only READS PRE_CONS_BAM and writes
    #   GROUPED_BAM. No write conflicts exist. Running 11+12 in the background
    #   while 13 runs in the foreground saves the full duration of the metrics
    #   collection steps from the critical path.
    #
    #   Safety: The background subshell that runs 11+12 calls activate_tools and
    #   load_r_module independently. These modify only the subshell's environment
    #   (not the parent's), so there is no race on the parent's module state.
    #
    #   Checkpoint logic: step 11 and step 12 are checkpointed inside the
    #   background wait result. If the background job fails, those checkpoints
    #   are not written and the steps will re-run on the next invocation.
    # --------------------------------------------------------------------------
    local need11=true need12=true need13=true
    ckpt_done "$SAMPLE" "11_hs_metrics_pre" && need11=false || true
    ckpt_done "$SAMPLE" "12_aln_metrics"    && need12=false || true
    ckpt_done "$SAMPLE" "13_group_umi"      && need13=false || true

    if [[ "$DO_BG_QC" == true && ( "$need11" == true || "$need12" == true ) && "$need13" == true ]]; then
        step "[${SAMPLE}] Steps 11+12+13 -- Metrics [background] + GroupReadsByUmi [foreground]"

        # Load picard environment before forking so the background subshell
        # inherits PATH with java and EBROOTPICARD.
        activate_tools picard
        local EBR_PICARD="$EBROOTPICARD"  # capture before possible re-activate
        local bg1112_log="${TMP}/bg_metrics.log"

        # Background metrics subshell: runs steps 11 and 12 independently.
        # It calls load_r_module to add R for InsertSizeMetrics if available.
        (
            set -euo pipefail
            _LAST_TOOLSET="picard"  # already loaded, skip redundant reload

            if [[ "$need11" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" CollectHsMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.hs_metrics_pre.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_pre.txt" \
                    VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}"
            fi

            if [[ "$need12" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT TMP_DIR="${TMP}"

                local r_ok=false
                load_r_module && r_ok=true
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                    TMP_DIR="${TMP}" 2>&1 || {
                    printf "[%s WARN]  InsertSizeMetrics failed (R available: %s)\n" \
                        "$(date '+%H:%M:%S')" "$r_ok"
                }
            fi
        ) >> "$bg1112_log" 2>&1 &
        local bg1112_pid=$!
        _BG_PIDS+=($!); _BG_NAMES+=("Metrics bg"); _BG_LOGS+=("$bg1112_log")

        # GroupReadsByUmi in foreground
        if [[ "$need13" == true ]]; then
            activate_tools fgbio
            run_tool "GroupReadsByUmi" \
                fgbio --tmp-dir="${TMP}" --compression=1 \
                    GroupReadsByUmi \
                    --strategy=paired \
                    --input="${PRE_CONS_BAM}" \
                    --output="${GROUPED_BAM}" \
                    --raw-tag=RX \
                    --min-map-q="${GROUP_MIN_MAPQ}" \
                    --edits="${GROUP_EDITS}" \
                    --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
            check_output "$GROUPED_BAM" "grouped BAM"
            ckpt_mark "$SAMPLE" "13_group_umi"
        else
            log "[${SAMPLE}] Step 13 -- GroupReadsByUmi: already done"
        fi

        # Wait for background metrics
        if wait "$bg1112_pid"; then
            [[ -f "$bg1112_log" ]] && { cat "$bg1112_log" >> "${LOGFILE}"; rm -f "$bg1112_log"; }
            [[ "$need11" == true ]] && {
                check_output "${QC}/${SAMPLE}.hs_metrics_pre.txt" "pre-consensus HsMetrics"
                ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
            }
            [[ "$need12" == true ]] && ckpt_mark "$SAMPLE" "12_aln_metrics"
            log "  [OK] Metrics [background done]"
        else
            [[ -f "$bg1112_log" ]] && { cat "$bg1112_log" >> "${LOGFILE}"; rm -f "$bg1112_log"; }
            warn "[${SAMPLE}] Background metrics failed -- checkpoints not marked, will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    else
        # Sequential fallback

        if [[ "$need11" == true ]]; then
            step "[${SAMPLE}] Step 11 -- picard CollectHsMetrics (pre-consensus)"
            ckpt_clear "$SAMPLE" "11_hs_metrics_pre"
            activate_tools picard
            run_tool "CollectHsMetrics (pre-consensus)" \
                java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectHsMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.hs_metrics_pre.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_pre.txt" \
                    VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}"
            check_output "${QC}/${SAMPLE}.hs_metrics_pre.txt" "pre-consensus HsMetrics"
            ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
        else
            log "[${SAMPLE}] Step 11 -- CollectHsMetrics: already done"
        fi

        if [[ "$need12" == true ]]; then
            step "[${SAMPLE}] Step 12 -- picard AlignmentSummary + InsertSize metrics"
            ckpt_clear "$SAMPLE" "12_aln_metrics"
            activate_tools picard
            run_tool "CollectAlignmentSummaryMetrics" \
                java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
                    CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT TMP_DIR="${TMP}"
            check_output "${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                "AlignmentSummaryMetrics"

            local r_available=false
            load_r_module && r_available=true
            log "  -> CollectInsertSizeMetrics (R available: ${r_available})"
            if java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                    TMP_DIR="${TMP}" >> "${LOGFILE}" 2>&1; then
                log "  [OK] CollectInsertSizeMetrics"
            else
                warn "[${SAMPLE}] CollectInsertSizeMetrics non-zero (R unavailable or too few reads)"
            fi
            ckpt_mark "$SAMPLE" "12_aln_metrics"
        else
            log "[${SAMPLE}] Step 12 -- Metrics: already done"
        fi

        if [[ "$need13" == true ]]; then
            step "[${SAMPLE}] Step 13 -- fgbio GroupReadsByUmi"
            ckpt_clear "$SAMPLE" "13_group_umi"
            activate_tools fgbio
            run_tool "GroupReadsByUmi" \
                fgbio --tmp-dir="${TMP}" --compression=1 \
                    GroupReadsByUmi \
                    --strategy=paired \
                    --input="${PRE_CONS_BAM}" \
                    --output="${GROUPED_BAM}" \
                    --raw-tag=RX \
                    --min-map-q="${GROUP_MIN_MAPQ}" \
                    --edits="${GROUP_EDITS}" \
                    --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
            check_output "$GROUPED_BAM" "grouped BAM"
            ckpt_mark "$SAMPLE" "13_group_umi"
        else
            log "[${SAMPLE}] Step 13 -- GroupReadsByUmi: already done"
        fi
    fi

    # --------------------------------------------------------------------------
    # STEP 14 -- fgbio CallDuplexConsensusReads + picard SortSam (queryname)
    #
    # fgbio --threads optimization (v1.5.1):
    #   CallDuplexConsensusReads supports multi-threading and is the most
    #   CPU-intensive single-threaded step. EFF_CONSENSUS = min(8, EFF_THREADS).
    #
    # Queryname sort (v1.4.0 fix, preserved):
    #   fgbio emits consensus reads in TemplateCoordinate order. picard
    #   MergeBamAlignment requires LEXICOGRAPHIC queryname order on the UNMAPPED
    #   input. fgbio numeric read names (lib:297, lib:1000009) sort differently
    #   lexicographically vs numerically. picard SortSam SO=queryname produces
    #   the correct CONS_UBAM_QS used in steps 15 and 17.
    #
    # MIN_READS word-split fix (v1.3.0, preserved):
    #   IFS=$'\n\t' prevents space-splitting. Explicit IFS=' ' read into array.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 14 -- fgbio CallDuplexConsensusReads + SortSam (queryname)"
    if ckpt_done "$SAMPLE" "14_call_consensus"; then log "Step 14 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "14_call_consensus"
        activate_tools fgbio

        local -a min_reads_args=()
        local _mr
        IFS=' ' read -ra _mr_vals <<< "$MIN_READS"
        for _mr in "${_mr_vals[@]}"; do
            min_reads_args+=(--min-reads "$_mr")
        done

        log "  min-reads: ${MIN_READS}  |  error-rate-pre: ${ERROR_RATE_PRE_UMI}  |  error-rate-post: ${ERROR_RATE_POST_UMI}  |  consensus-threads: ${EFF_CONSENSUS}"
        run_tool "CallDuplexConsensusReads" \
            fgbio --tmp-dir="${TMP}" --compression=1 \
                CallDuplexConsensusReads \
                --input="${GROUPED_BAM}" \
                --output="${CONS_UBAM}" \
                --error-rate-pre-umi="${ERROR_RATE_PRE_UMI}" \
                --error-rate-post-umi="${ERROR_RATE_POST_UMI}" \
                --min-input-base-quality="${MIN_BASE_QUALITY}" \
                --threads="${EFF_CONSENSUS}" \
                "${min_reads_args[@]}"
        check_output "$CONS_UBAM" "consensus unaligned BAM"

        # Sort to queryname order (lexicographic) for MergeBamAlignment step 17
        activate_tools picard
        run_tool "SortSam (consensus unaligned, queryname)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SortSam \
                I="${CONS_UBAM}" O="${CONS_UBAM_QS}" SO=queryname TMP_DIR="${TMP}"
        check_output "$CONS_UBAM_QS" "queryname-sorted consensus unaligned BAM"

        ckpt_mark "$SAMPLE" "14_call_consensus"
        do_intermediate_cleanup "step 14" "$CONS_UBAM" "$GROUPED_BAM" "$PRE_CONS_BAM"
    fi

    # Empty consensus guard: with very low depth (toy/test data) duplex consensus
    # requires reads from BOTH strands; if none qualify, fgbio exits 0 but writes
    # an empty BAM ? skip steps 15-20 with warning instead of crashing.
    activate_tools samtools
    local cons_count
    cons_count=$(samtools view -c "${CONS_UBAM_QS}" 2>>"${LOGFILE}") || cons_count=0
    if [[ "$cons_count" -eq 0 ]]; then
        warn "[${SAMPLE}] CallDuplexConsensusReads produced 0 consensus reads."
        warn "[${SAMPLE}] Duplex consensus requires reads from BOTH strands of the same molecule."
        warn "[${SAMPLE}] Expected for low-depth/downsampled datasets. Skipping steps 15-20."
        warn "[${SAMPLE}] Tip: reduce --min-reads (e.g. '1 1 1') to test with toy data."
        return 0
    fi
    log "[${SAMPLE}] Consensus reads to align: ${cons_count}"

    # --------------------------------------------------------------------------
    # STEP 15 -- picard SamToFastq (consensus R1 + R2, non-interleaved)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 15 -- picard SamToFastq (consensus R1 + R2)"
    if ckpt_done "$SAMPLE" "15_consensus_to_fastq"; then log "Step 15 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "15_consensus_to_fastq"
        activate_tools picard
        run_tool "SamToFastq (consensus)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
                I="${CONS_UBAM_QS}" F="${CONS_R1}" F2="${CONS_R2}" \
                INCLUDE_NON_PF_READS=true TMP_DIR="${TMP}"
        check_output "$CONS_R1" "consensus R1 FASTQ"
        ckpt_mark "$SAMPLE" "15_consensus_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 16 -- bwa mem -Y -K (consensus) + samtools sort
    #
    # OPTIMIZATION: samtools index NOT called here (v1.5.1).
    #   Same reasoning as step 08: MergeBamAlignment (step 17) does not require
    #   an index on its ALIGNED input and creates one on its OUTPUT.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 16 -- bwa mem (consensus) + samtools sort"
    if ckpt_done "$SAMPLE" "16_align_consensus"; then log "Step 16 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "16_align_consensus"
        activate_tools bwa
        log "[${SAMPLE}] Aligning consensus reads (bwa mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
        bwa mem -Y -K "${BWA_CHUNK}" -t "${EFF_THREADS}" \
            "${REFERENCE}" "${CONS_R1}" "${CONS_R2}" \
            2>> "${LOGFILE}" \
        | samtools sort -@ "${EFF_SORT}" -T "${TMP}/samtools_sort_cons" \
            -o "${CONS_ALIGNED}" - 2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem (consensus) | samtools sort failed"
        check_output "$CONS_ALIGNED" "consensus aligned BAM"
        # Index intentionally omitted: not needed by MergeBamAlignment (step 17)
        ckpt_mark "$SAMPLE" "16_align_consensus"
        do_intermediate_cleanup "step 16" "$CONS_R1" "$CONS_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 17 -- picard MergeBamAlignment (consensus)
    #
    # UNMAPPED = CONS_UBAM_QS: the queryname-sorted consensus unaligned BAM
    # from step 14. Required because fgbio numeric read names (lib:297,
    # lib:1000009) have a different lexicographic vs numeric sort order, which
    # caused "Aligned record iterator is behind unmapped reads" without the sort.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 17 -- picard MergeBamAlignment (consensus)"
    if ckpt_done "$SAMPLE" "17_merge_consensus"; then log "Step 17 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "17_merge_consensus"
        activate_tools picard
        run_tool "MergeBamAlignment (consensus)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MergeBamAlignment \
                VALIDATION_STRINGENCY=SILENT \
                UNMAPPED="${CONS_UBAM_QS}" ALIGNED="${CONS_ALIGNED}" \
                O="${CONS_MERGED}" R="${REFERENCE}" \
                CLIP_ADAPTERS=false CREATE_INDEX=true \
                EXPECTED_ORIENTATIONS=FR MAX_GAPS=-1 \
                SORT_ORDER=coordinate ALIGNER_PROPER_PAIR_FLAGS=false \
                ATTRIBUTES_TO_RETAIN=X0 \
                ATTRIBUTES_TO_RETAIN=ZS ATTRIBUTES_TO_RETAIN=ZI \
                ATTRIBUTES_TO_RETAIN=ZM ATTRIBUTES_TO_RETAIN=ZC \
                ATTRIBUTES_TO_RETAIN=ZN \
                ATTRIBUTES_TO_RETAIN=ad ATTRIBUTES_TO_RETAIN=bd \
                ATTRIBUTES_TO_RETAIN=cd \
                ATTRIBUTES_TO_RETAIN=ae ATTRIBUTES_TO_RETAIN=be \
                ATTRIBUTES_TO_RETAIN=ce \
                TMP_DIR="${TMP}"
        check_output "$CONS_MERGED" "consensus merged BAM"
        ckpt_mark "$SAMPLE" "17_merge_consensus"
        do_intermediate_cleanup "step 17" "$CONS_UBAM_QS" "$CONS_ALIGNED"
    fi

    # --------------------------------------------------------------------------
    # STEP 18 -- picard AddOrReplaceReadGroups -> final BAM
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 18 -- picard AddOrReplaceReadGroups -> final BAM"
    if ckpt_done "$SAMPLE" "18_read_groups"; then log "Step 18 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "18_read_groups"
        activate_tools picard
        run_tool "AddOrReplaceReadGroups" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
                AddOrReplaceReadGroups \
                I="${CONS_MERGED}" O="${FINAL_BAM}" \
                RGID="${SAMPLE}" RGLB="lib_${SAMPLE}" \
                RGPL=ILLUMINA RGSM="${SAMPLE}" RGPU=NA \
                CREATE_INDEX=true TMP_DIR="${TMP}"
        check_output "$FINAL_BAM" "final BAM"
        ckpt_mark "$SAMPLE" "18_read_groups"
        do_intermediate_cleanup "step 18" "$CONS_MERGED"
    fi

    # --------------------------------------------------------------------------
    # STEP 19 -- picard CollectHsMetrics (post-consensus)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 19 -- picard CollectHsMetrics (post-consensus)"
    if ckpt_done "$SAMPLE" "19_hs_metrics_post"; then log "Step 19 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "19_hs_metrics_post"
        activate_tools picard
        run_tool "CollectHsMetrics (post-consensus)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectHsMetrics \
                I="${FINAL_BAM}" \
                O="${QC}/${SAMPLE}.hs_metrics_post.txt" \
                R="${REFERENCE}" \
                BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_post.txt" \
                VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}"
        check_output "${QC}/${SAMPLE}.hs_metrics_post.txt" "post-consensus HsMetrics"
        ckpt_mark "$SAMPLE" "19_hs_metrics_post"
    fi

    # --------------------------------------------------------------------------
    # STEP 20 -- samtools flagstat + idxstats
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 20 -- samtools flagstat + idxstats"
    if ckpt_done "$SAMPLE" "20_flagstat"; then log "Step 20 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "20_flagstat"
        activate_tools samtools
        run_tool "samtools flagstat" \
            bash -c "samtools flagstat '${FINAL_BAM}' > '${QC}/${SAMPLE}.flagstat.txt'"
        run_tool "samtools idxstats" \
            bash -c "samtools idxstats '${FINAL_BAM}' > '${QC}/${SAMPLE}.idxstats.txt'"
        ckpt_mark "$SAMPLE" "20_flagstat"
    fi

    if [[ "$DO_CLEANUP" == true ]]; then
        log "[${SAMPLE}] Removing entire tmp directory: ${TMP}"
        rm -rf "${TMP}"
    fi

    step "[${SAMPLE}] COMPLETE -- ${FINAL_BAM}"
}

# ==============================================================================
# MAIN
# ==============================================================================
main() {
    parse_args "$@"

    mkdir -p "${OUTPUT_DIR}" "${OUTPUT_DIR}/logs" "${OUTPUT_DIR}/tmp" "${OUTPUT_DIR}/qc"
    LOGFILE="${OUTPUT_DIR}/logs/pipeline_$(date '+%Y%m%d_%H%M%S').log"
    CHECKPOINT_BASE="${OUTPUT_DIR}/.checkpoints"
    mkdir -p "$CHECKPOINT_BASE"

    step "Twist UMI Consensus Preprocessing Pipeline  v${SCRIPT_VERSION}"
    log "Started   : ${SCRIPT_START}"
    log "Script    : ${SCRIPT_DIR}/${SCRIPT_NAME}"
    log "PID       : $$   |  SLURM_JOB_ID: ${SLURM_JOB_ID:-N/A}"
    log "Log file  : ${LOGFILE}"
    log ""
    log "=== CONFIGURATION ==="
    log "  Input dir              : ${INPUT_DIR}"
    log "  Output dir             : ${OUTPUT_DIR}"
    log "  Sample sheet           : ${SAMPLE_SHEET}"
    log "  Reference              : ${REFERENCE}"
    log "  Target BED             : ${TARGET_BED}"
    log "  Bait BED               : ${BAIT_BED:-[same as target]}"
    log "  Threads (total)        : ${THREADS}"
    local _eff=$(( THREADS / PARALLEL_SAMPLES )); _eff=$(( _eff < 1 ? 1 : _eff ))
    log "  Threads/sample         : ${_eff}  (total / parallel-samples)"
    log "  Parallel samples       : ${PARALLEL_SAMPLES}"
    log "  Background QC          : ${DO_BG_QC}"
    log "  Java heap              : ${JAVA_MEM}"
    log "  BQSR                   : ${DO_BQSR}$(  [[ "$DO_BQSR" == true ]] && printf " (%d VCF(s))" "${#KNOWN_SITES_LIST[@]}" )"
    log "  Min reads              : ${MIN_READS}"
    log "  bwa -K                 : ${BWA_CHUNK}"
    log "  Cleanup tmp (end)      : ${DO_CLEANUP}"
    log "  Cleanup intermediate   : ${DO_INTERMEDIATE_CLEANUP}"
    log "  Force re-run           : ${FORCE}"
    log "  Module BWA             : ${MOD_BWA}"
    log "  Module SAMtools        : ${MOD_SAMTOOLS}"
    log "  Module FastQC          : ${MOD_FASTQC}"
    log "  Module cutadapt        : ${MOD_CUTADAPT}"
    log "  Module picard          : ${MOD_PICARD}"
    log "  Module fgbio           : ${MOD_FGBIO}"
    log "  Module GATK            : ${MOD_GATK}"
    log "  Module MultiQC         : ${MOD_MULTIQC}"
    log "  Module R               : ${MOD_R:-[not configured]}"
    log "====================="

    validate_inputs
    init_modules
    probe_modules

    check_disk_space "$OUTPUT_DIR" 150

    # Interval lists are prepared once before any parallel sample processing.
    # They are read-only from the perspective of each sample's subshell.
    prepare_interval_lists

    mapfile -t SAMPLES < <(
        tr -d '\r' < "$SAMPLE_SHEET" \
        | grep -v '^[[:space:]]*$' \
        | grep -v '^[[:space:]]*#'
    )
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples found in ${SAMPLE_SHEET}"
    log "Samples to process (${#SAMPLES[@]}), parallel limit: ${PARALLEL_SAMPLES}"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    # -- Parallel sample execution -----------------------------------------------
    # Design:
    #   - Each sample runs in a background subshell (isolated module env,
    #     per-sample LOGFILE, independent checkpoint files).
    #   - THREADS is divided evenly: each subshell overrides THREADS to
    #     THREADS/PARALLEL_SAMPLES so bwa/samtools/fgbio use proportional CPUs.
    #   - A job pool limits concurrent samples to PARALLEL_SAMPLES.
    #   - Per-sample logs (${OUTPUT_DIR}/logs/${SAMPLE}_<ts>.log) are appended
    #     to the main LOGFILE when each sample completes.
    #   - Screen output from parallel subshells may interleave (cosmetic only;
    #     each line is timestamped and sample-prefixed via step()/log()).
    # ----------------------------------------------------------------------------
    local _threads_per_sample=$(( THREADS / PARALLEL_SAMPLES ))
    _threads_per_sample=$(( _threads_per_sample < 1 ? 1 : _threads_per_sample ))

    declare -a _POOL_PIDS=()
    declare -a _POOL_NAMES=()
    declare -a _POOL_LOGS=()
    declare -a FAILED_SAMPLES=()

    _pool_harvest() {
        # Check all running jobs; collect those that have exited.
        local new_pids=() new_names=() new_logs=()
        local i
        for i in "${!_POOL_PIDS[@]}"; do
            local pid="${_POOL_PIDS[$i]}"
            local name="${_POOL_NAMES[$i]}"
            local slog="${_POOL_LOGS[$i]}"
            if kill -0 "$pid" 2>/dev/null; then
                # Still running
                new_pids+=("$pid"); new_names+=("$name"); new_logs+=("$slog")
            else
                # Finished — collect exit status
                local rc=0
                wait "$pid" || rc=$?
                [[ -f "$slog" ]] && { cat "$slog" >> "$LOGFILE"; }
                if [[ $rc -eq 0 ]]; then
                    log "[OK] Sample ${name} -- SUCCESS"
                else
                    error "[FAIL] Sample ${name} -- FAILED"
                    FAILED_SAMPLES+=("$name")
                fi
            fi
        done
        _POOL_PIDS=("${new_pids[@]+"${new_pids[@]}"}")
        _POOL_NAMES=("${new_names[@]+"${new_names[@]}"}")
        _POOL_LOGS=("${new_logs[@]+"${new_logs[@]}"}")
    }

    for SAMPLE in "${SAMPLES[@]}"; do

        # Wait until the pool has a free slot
        while [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]]; do
            _pool_harvest
            [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]] && sleep 0.5
        done

        local s_log="${OUTPUT_DIR}/logs/${SAMPLE}_$(date '+%Y%m%d_%H%M%S').log"
        log ">>> Launching sample: ${SAMPLE}  (${_threads_per_sample} threads)"

        (
            set -euo pipefail
            # Per-sample LOGFILE: tool output and bg_submit logs go here.
            # After the subshell exits, this file is appended to the main LOGFILE.
            LOGFILE="$s_log"
            # Override thread counts for proportional allocation
            THREADS="$_threads_per_sample"
            SORT_THREADS=$(( _threads_per_sample / 2 ))
            SORT_THREADS=$(( SORT_THREADS < 1 ? 1 : SORT_THREADS ))
            # Module cache starts clean in each subshell
            _LAST_TOOLSET=""
            process_sample "$SAMPLE"
        ) &

        _POOL_PIDS+=($!)
        _POOL_NAMES+=("$SAMPLE")
        _POOL_LOGS+=("$s_log")
    done

    # Wait for all remaining pool jobs
    while [[ ${#_POOL_PIDS[@]} -gt 0 ]]; do
        _pool_harvest
        [[ ${#_POOL_PIDS[@]} -gt 0 ]] && sleep 0.5
    done

    # -- MultiQC ----------------------------------------------------------------
    step "MultiQC -- aggregating QC reports"
    _LAST_TOOLSET=""
    activate_tools multiqc
    log "  -> multiqc"
    if multiqc \
            --outdir "${OUTPUT_DIR}/qc" \
            --filename "multiqc_report" \
            --force \
            "${OUTPUT_DIR}/qc" \
            >> "${LOGFILE}" 2>&1; then
        log "[OK] MultiQC report: ${OUTPUT_DIR}/qc/multiqc_report.html"
    else
        warn "MultiQC exited non-zero -- report may be incomplete. See log: ${LOGFILE}"
    fi

    # -- Final summary ----------------------------------------------------------
    step "PIPELINE SUMMARY"
    log "Finished  : $(date '+%Y-%m-%dT%H:%M:%S')"
    log "Output    : ${OUTPUT_DIR}"
    log "Final BAMs: ${OUTPUT_DIR}/*.final.bam"
    log "MultiQC   : ${OUTPUT_DIR}/qc/multiqc_report.html"
    log "Log       : ${LOGFILE}"

    if [[ ${#FAILED_SAMPLES[@]} -gt 0 ]]; then
        error "FAILED samples (${#FAILED_SAMPLES[@]}): ${FAILED_SAMPLES[*]}"
        exit 1
    fi
    log "All ${#SAMPLES[@]} sample(s) completed successfully."
}

main "$@"
