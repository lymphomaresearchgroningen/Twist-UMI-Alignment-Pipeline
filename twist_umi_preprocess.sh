#!/usr/bin/env bash
# ==============================================================================
# twist_umi_consensus_preprocess.sh                                    v1.7.0
#
# FASTQ (demultiplexed, PE150) -> duplex-consensus BAM preprocessing pipeline
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
#
# CHANGES IN v1.7.0:
#
#   FIX — picard_common argument order
#     picard 2.27.5 rejects 'VERBOSITY=WARNING' as the first positional
#     argument; picard expects the sub-command name first, then args.
#     TMP_DIR and VERBOSITY=WARNING are now appended AFTER "$@".
#
#   SPEED — Steps 04+05 background overlap (--bg-qc)
#     FastQC (trimmed) and FastqToSam both read TRIMMED_R1/R2 read-only and
#     write to completely separate outputs (QC dir vs UBAM). Safe to overlap.
#     FastQC trimmed is launched in background; FastqToSam runs in foreground.
#     bg_wait_all is called before any cleanup that touches TRIMMED files.
#     Expected saving: ~45s per sample.
#
#   SPEED — Steps 19+20 parallel (always)
#     CollectHsMetrics (post-consensus) and samtools flagstat/idxstats all
#     read FINAL_BAM read-only and write to separate QC files. Launched as
#     three independent background jobs; waited on before sample completes.
#     Expected saving: 30-120s per sample depending on consensus BAM size.
#
#   SIMPLIFICATION — Auto-derive java-mem from SLURM memory
#     If --java-mem is not specified and SLURM_MEM_PER_NODE is set, the JVM
#     heap is auto-set to (SLURM_MEM_PER_NODE / parallel_samples) * 0.6,
#     capped at 24 GB. Users relying on sbatch #SBATCH --mem no longer need
#     to pass --java-mem manually in most cases.
#     --threads also auto-uses $SLURM_CPUS_PER_TASK; no explicit --threads
#     needed when submitted via sbatch.
#
#   FIX — Pool harvest array double-assignment typo in v1.6.0
#
# ALL PREVIOUS FIXES PRESERVED:
#   v1.1 — multiqc (lowercase); set -euo pipefail after every activate_tools;
#           bwa -Y; ckpt_clear; CollectInsertSizeMetrics non-fatal.
#   v1.2 — READ_GROUP_NAME=${SAMPLE}; IFS-safe MIN_READS; non-interleaved
#           SamToFastq; BAM files sample-prefixed; check_output.
#   v1.3 — bwa -K 100000000 ([E::aux_parse] batch bug); empty-consensus guard.
#   v1.4 — picard SortSam SO=queryname on consensus unaligned BAM (step 14/17).
#   v1.5 — --parallel-samples with pool; module caching; no redundant samtools
#           index (08/16); fgbio --threads; --bg-qc (02+03, 11+12+13).
#   v1.6 — PARALLEL_SAMPLES=1 inside subshell (double-division bug fix);
#           VERBOSITY=WARNING picard; fgbio --log-level Warning; bwa [M:: filter;
#           SBATCH/hardware recommendations.
#
# QUICK START (nibbler cpu_r6515, 12 large samples, recommended test B):
#   sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
#     twist_umi_consensus_preprocess.sh \
#     --input-dir /path/to/fastqs --output-dir ./out \
#     --sample-sheet samples.txt \
#     --reference /path/to/hg38.fasta --target-bed panel.bed \
#     --parallel-samples 6 --bg-qc --cleanup-intermediate
#
# (No --threads or --java-mem needed when using sbatch with --mem.)
# ==============================================================================
# SBATCH defaults optimised for nibbler cpu_r6515 (64 CPUs, 514 GB):
#SBATCH --partition=cpu_r6515
#SBATCH --job-name=twist_umi_preprocess
#SBATCH --cpus-per-task=60
#SBATCH --mem=450G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

readonly SCRIPT_VERSION="1.7.0"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"

# ── Thread / memory defaults ───────────────────────────────────────────────────
THREADS="${SLURM_CPUS_PER_TASK:-8}"
JAVA_MEM=""            # auto-derived below if empty
BWA_CHUNK=100000000    # -K: 100 Mbp bwa 0.7.17 batch-boundary bug fix

# ── Module versions ────────────────────────────────────────────────────────────
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"   # lowercase 'multiqc'
MOD_R="R/4.4.2-foss-2022a-bare"
BASE_MODULES=""

# ── Adapter sequences ──────────────────────────────────────────────────────────
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# ── Twist UMI pipeline parameters ─────────────────────────────────────────────
MIN_READS="2 1 1"
ERROR_RATE_PRE_UMI=45
ERROR_RATE_POST_UMI=30
MIN_BASE_QUALITY=30
GROUP_MIN_MAPQ=10
GROUP_EDITS=1
CUTADAPT_MIN_LENGTH=36
CUTADAPT_QUALITY=20

# ── Feature flags ──────────────────────────────────────────────────────────────
DO_BQSR=false
DO_CLEANUP=false
DO_INTERMEDIATE_CLEANUP=false
DO_BG_QC=false
PARALLEL_SAMPLES=1
FORCE=false

# ── Required arguments ─────────────────────────────────────────────────────────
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

# ── Module caching (per-process) ───────────────────────────────────────────────
_LAST_TOOLSET=""

# ==============================================================================
# LOGGING
# ==============================================================================
_ts()   { date '+%H:%M:%S'; }
log()   { printf "[%s INFO ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
warn()  { printf "[%s WARN ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
error() { printf "[%s ERROR]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
step()  { printf "\n======  %s  ======\n" "$*"      | tee -a "${LOGFILE:-/dev/null}"; }
die()   { error "$*"; exit 1; }

run_tool() {
    local label="$1"; shift
    log "  -> ${label}"
    if ! "$@" >> "${LOGFILE}" 2>&1; then
        local rc=$?
        error "  FAILED: ${label}  (exit ${rc}) -- see log: ${LOGFILE}"
        return $rc
    fi
}

check_output() {
    local file="$1" label="${2:-output file}"
    [[ -f "$file" && -s "$file" ]] || die "Expected ${label} not found or empty: ${file}"
}

do_intermediate_cleanup() {
    [[ "$DO_INTERMEDIATE_CLEANUP" != true ]] && return
    local label="$1"; shift
    log "  [CLEANUP] Removing intermediates after ${label}"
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
_BG_PIDS=()
_BG_NAMES=()
_BG_LOGS=()

bg_submit() {
    local label="$1" bg_log="$2"; shift 2
    log "  -> ${label} [background]"
    (set -euo pipefail; "$@") >> "$bg_log" 2>&1 &
    _BG_PIDS+=($!)
    _BG_NAMES+=("$label")
    _BG_LOGS+=("$bg_log")
}

# bg_wait_all [--nonfatal]
bg_wait_all() {
    local nonfatal=false
    [[ "${1:-}" == "--nonfatal" ]] && nonfatal=true
    local any_failed=false i
    for i in "${!_BG_PIDS[@]}"; do
        local pid="${_BG_PIDS[$i]}" name="${_BG_NAMES[$i]}" bg_log="${_BG_LOGS[$i]}"
        if wait "$pid"; then
            log "  [OK] ${name} [background done]"
        else
            if [[ "$nonfatal" == true ]]; then
                warn "  ${name} [background FAILED -- non-fatal]"
            else
                error "  FAILED: ${name} [background]"; any_failed=true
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
  --input-dir   DIR   Directory containing demultiplexed FASTQ.gz files
  --output-dir  DIR   Output directory (created if absent)
  --sample-sheet FILE One sample ID per line
  --reference   FILE  Reference FASTA (requires .fai and .dict)
  --target-bed  FILE  Target-regions BED file

OPTIONAL
  --bait-bed    FILE  Bait/probe BED  [default: same as target]
  --known-sites FILE  VCF for BQSR (repeat for multiple files)
  --parallel-samples N  Run N samples concurrently.
                        Threads and memory are divided equally among samples.
                        Recommended: N=4-6 on a 60-CPU node.  [default: 1]
  --bg-qc             Overlap QC/metrics steps with adjacent pipeline steps.
                        FastQC raw runs with cutadapt; FastQC trimmed runs with
                        FastqToSam; metrics (steps 11-12) run with GroupByUmi.
                        QC failures are non-fatal warnings.  [default: off]
  --threads     INT   Total CPUs for this job.
                        [default: \$SLURM_CPUS_PER_TASK or 8]
                        NOTE: When using sbatch --cpus-per-task=N, this is set
                        automatically. You do NOT need to specify --threads.
  --java-mem    STR   JVM heap size, e.g. 12g.
                        [default: auto-derived from \$SLURM_MEM_PER_NODE,
                        or 8g if not running under SLURM]
  --min-reads   STR   CallDuplexConsensusReads min-reads  [default: "${MIN_READS}"]
  --bwa-chunk   INT   bwa -K chunk size in bp  [default: ${BWA_CHUNK}]
  --cleanup           Remove per-sample tmp directory on success
  --cleanup-intermediate  Remove large intermediate files as soon as safe.
                        Strongly recommended for large batches.
  --force             Ignore checkpoints; re-run all steps
  --base-modules STR  Space-separated extra modules to load first

MODULE OVERRIDES (rarely needed)
  --mod-bwa/samtools/fastqc/cutadapt/picard/fgbio/gatk/multiqc/r STR

  --help              Print this message and exit

NIBBLER CLUSTER — RECOMMENDED SETTINGS (cpu_r6515, 64 CPUs, 514 GB)
  For a batch of 12+ large samples, two strategies are worth comparing:

  Strategy A (4 samples, 15 threads each):
    #SBATCH --cpus-per-task=60 --mem=450G
    script: --parallel-samples 4 --bg-qc --cleanup-intermediate

  Strategy B (6 samples, 10 threads each)  <-- likely faster overall:
    #SBATCH --cpus-per-task=60 --mem=450G
    script: --parallel-samples 6 --bg-qc --cleanup-intermediate

  bwa scales well to 8-12 threads; Strategy B keeps each sample near-optimal.
  For cpu_r630 (28 CPUs, 257 GB): --cpus-per-task=26 --mem=200G
    script: --parallel-samples 2 --bg-qc

  No --threads or --java-mem needed with sbatch -- both are auto-derived.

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
# AUTO-DERIVE java-mem FROM SLURM MEMORY
# ==============================================================================
derive_java_mem() {
    [[ -n "$JAVA_MEM" ]] && return   # user already set it

    local mem_mb=0
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        mem_mb="$SLURM_MEM_PER_NODE"
    elif [[ -n "${SLURM_MEM_PER_CPU:-}" && -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
        mem_mb=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK ))
    fi

    if [[ $mem_mb -gt 0 ]]; then
        # Per-sample allocation = total / parallel_samples
        local per_sample_mb=$(( mem_mb / PARALLEL_SAMPLES ))
        # JVM heap = 60% of per-sample memory, cap at 24 GB
        local heap_mb=$(( per_sample_mb * 60 / 100 ))
        local heap_gb=$(( heap_mb / 1024 ))
        [[ $heap_gb -lt 4  ]] && heap_gb=4
        [[ $heap_gb -gt 24 ]] && heap_gb=24
        JAVA_MEM="${heap_gb}g"
        log "Auto-derived java-mem: ${JAVA_MEM}  (from SLURM_MEM_PER_NODE=${mem_mb} MB, parallel_samples=${PARALLEL_SAMPLES})"
    else
        JAVA_MEM="8g"
        log "java-mem defaulting to ${JAVA_MEM} (no SLURM memory info available)"
    fi
}

# ==============================================================================
# VALIDATION
# ==============================================================================
validate_inputs() {
    local ok=true
    [[ -z "$INPUT_DIR"    ]] && { error "--input-dir required";    ok=false; }
    [[ -z "$OUTPUT_DIR"   ]] && { error "--output-dir required";   ok=false; }
    [[ -z "$SAMPLE_SHEET" ]] && { error "--sample-sheet required"; ok=false; }
    [[ -z "$REFERENCE"    ]] && { error "--reference required";    ok=false; }
    [[ -z "$TARGET_BED"   ]] && { error "--target-bed required";   ok=false; }
    [[ "$ok" == false ]] && die "Missing required arguments. Use --help."

    [[ -d "$INPUT_DIR"    ]] || die "Input dir not found: ${INPUT_DIR}"
    [[ -f "$SAMPLE_SHEET" ]] || die "Sample sheet not found: ${SAMPLE_SHEET}"
    [[ -f "$REFERENCE"    ]] || die "Reference FASTA not found: ${REFERENCE}"
    [[ -f "$TARGET_BED"   ]] || die "Target BED not found: ${TARGET_BED}"
    [[ -f "${REFERENCE}.fai" ]] \
        || die ".fai missing. Run: samtools faidx ${REFERENCE}"

    if   [[ -f "${REFERENCE%.fa}.dict"    ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict" ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"        ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else die ".dict not found for ${REFERENCE}"; fi

    local bwt_found=false
    for _bwt in "${REFERENCE}.bwt" "${REFERENCE%.fa}.bwt" "${REFERENCE%.fasta}.bwt"; do
        [[ -f "$_bwt" ]] && { bwt_found=true; break; }
    done
    [[ "$bwt_found" == true ]] || die "BWA index (.bwt) not found."

    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "Known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index not found."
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
# Module caching: skip purge+load if the requested toolset is already active.
# LMOD eval silently resets set -e/pipefail; always restore at end.
activate_tools() {
    local toolset="$1"
    [[ "$_LAST_TOOLSET" == "$toolset" ]] && return 0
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
            *)  echo "activate_tools: unknown toolset '${toolset}'" >&2; exit 1 ;;
        esac
    } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail
    _LAST_TOOLSET="$toolset"
}

load_r_module() {
    [[ -z "$MOD_R" ]] && return 1
    { module load "$MOD_R"; } >> "${LOGFILE:-/dev/null}" 2>&1 || {
        warn "R module unavailable; PDF histogram skipped"; set -euo pipefail; return 1
    }
    set -euo pipefail
    _LAST_TOOLSET="${_LAST_TOOLSET}+R"
    return 0
}

probe_modules() {
    log "Probing module groups..."
    local failed=0
    for toolset in bwa fastqc cutadapt picard fgbio gatk multiqc; do
        _LAST_TOOLSET=""
        if activate_tools "$toolset"; then log "  [OK] ${toolset}"
        else warn "  [FAIL] ${toolset}"; (( failed++ )) || true; fi
    done
    if [[ -n "$MOD_R" ]]; then
        _LAST_TOOLSET=""; activate_tools picard
        if load_r_module; then log "  [OK] R"
        else warn "  [WARN] R unavailable; InsertSizeMetrics PDF skipped"; fi
    fi
    { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail; _LAST_TOOLSET=""
    [[ $failed -gt 0 ]] && die "${failed} module group(s) failed."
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
        warn "LOW DISK SPACE on ${mount_point}: ${avail_gb} GB available"
    else
        log "Disk space OK: ${avail_gb} GB available on ${mount_point}"
    fi
}

# ==============================================================================
# INTERVAL LIST PREPARATION (once per output dir, cached)
# ==============================================================================
prepare_interval_lists() {
    local scratch="${OUTPUT_DIR}/tmp/intervals"
    mkdir -p "$scratch"
    TARGET_INTERVAL_LIST="${scratch}/target.interval_list"
    BAIT_INTERVAL_LIST="${scratch}/bait.interval_list"

    if [[ -f "$TARGET_INTERVAL_LIST" && -f "$BAIT_INTERVAL_LIST" && "$FORCE" != true ]]; then
        log "Interval lists already present, skipping"; return
    fi

    # Keep VERBOSITY=INFO for BedToIntervalList (runs once, few lines)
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
    mapfile -t R1_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R1\.fastq\.gz$' | sort
    )
    mapfile -t R2_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R2\.fastq\.gz$' | sort
    )
    [[ ${#R1_FILES[@]} -gt 0 ]] \
        || die "[${sample}] No R1 FASTQ found matching *_${sample}_*_R1.fastq.gz"
    [[ ${#R1_FILES[@]} -eq ${#R2_FILES[@]} ]] \
        || die "[${sample}] R1/R2 count mismatch: ${#R1_FILES[@]} vs ${#R2_FILES[@]}"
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

    _LAST_TOOLSET=""
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    # ── Thread allocation ──────────────────────────────────────────────────────
    # PARALLEL_SAMPLES is 1 inside the subshell (set before fork) so EFF_THREADS
    # = THREADS (already the per-sample allocation). Without this, the division
    # would halve threads again (double-division bug, v1.6.0 fix).
    local EFF_THREADS=$(( THREADS / PARALLEL_SAMPLES ))
    EFF_THREADS=$(( EFF_THREADS < 1 ? 1 : EFF_THREADS ))
    local EFF_SORT=$(( EFF_THREADS / 2 ))
    EFF_SORT=$(( EFF_SORT < 1 ? 1 : EFF_SORT ))
    EFF_SORT=$(( EFF_SORT > 10 ? 10 : EFF_SORT ))
    local EFF_CONSENSUS=$(( EFF_THREADS < 8 ? EFF_THREADS : 8 ))

    local TMP="${OUTPUT_DIR}/tmp/${SAMPLE}"
    local QC="${OUTPUT_DIR}/qc/${SAMPLE}"
    local FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.final.bam"
    mkdir -p "$TMP" "$QC"

    step "SAMPLE: ${SAMPLE}  [bwa=${EFF_THREADS}T  sort=${EFF_SORT}T  consensus=${EFF_CONSENSUS}T]"

    # ── File paths ─────────────────────────────────────────────────────────────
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

    # ── picard shorthand ───────────────────────────────────────────────────────
    # picard_common SUB_COMMAND [ARGS...]
    # Calls picard with the sub-command first (required by picard 2.27.5), then
    # user args, then TMP_DIR and VERBOSITY=WARNING appended at the end.
    # VERBOSITY=WARNING (v1.6.0): suppresses INFO progress counters ("Processed
    # N records", parameter dumps, "Executing as...") for large-sample log hygiene.
    # Keeps WARNING messages (sort warnings, alignment issues, etc.).
    picard_common() {
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
            "$@" TMP_DIR="${TMP}" VERBOSITY=WARNING
    }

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
    # STEPS 02 + 03 -- FastQC (raw) [bg] + Cutadapt [fg] when --bg-qc
    #   Both read MERGED_R1/R2 read-only; write to separate locations.
    # --------------------------------------------------------------------------
    local need02=true need03=true
    ckpt_done "$SAMPLE" "02_fastqc_raw" && need02=false || true
    ckpt_done "$SAMPLE" "03_cutadapt"  && need03=false || true

    if [[ "$DO_BG_QC" == true && "$need02" == true && "$need03" == true ]]; then
        step "[${SAMPLE}] Steps 02+03 -- FastQC (raw) [background] + Cutadapt [foreground]"
        activate_tools fastqc
        local bg02_log="${TMP}/bg_02_fastqc.log"
        bg_submit "FastQC raw [background]" "$bg02_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"

        activate_tools cutadapt
        log "  R1 adapter: ${ADAPTER_R1}  |  R2 adapter: ${ADAPTER_R2}"
        log "  Quality cutoff: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}"
        log "  Cutadapt cores: ${EFF_THREADS}"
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

        if bg_wait_all --nonfatal; then ckpt_mark "$SAMPLE" "02_fastqc_raw"
        else warn "[${SAMPLE}] FastQC raw failed -- will retry on re-run"; fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"

    else
        if [[ "$need02" == true ]]; then
            step "[${SAMPLE}] Step 02 -- FastQC (raw)"
            activate_tools fastqc
            run_tool "FastQC (raw)" \
                fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"
            ckpt_mark "$SAMPLE" "02_fastqc_raw"
        else log "[${SAMPLE}] Step 02 -- already done"; fi

        if [[ "$need03" == true ]]; then
            step "[${SAMPLE}] Step 03 -- Cutadapt"
            activate_tools cutadapt
            log "  Cutadapt cores: ${EFF_THREADS}"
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
        else log "[${SAMPLE}] Step 03 -- already done"; fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"
    fi

    # --------------------------------------------------------------------------
    # STEPS 04 + 05 -- FastQC (trimmed) [bg] + FastqToSam [fg] when --bg-qc
    #   Both read TRIMMED_R1/R2 read-only; write to separate locations.
    #   bg_wait_all before cleanup of TRIMMED files ensures FastQC finishes
    #   reading before those files are removed.
    # --------------------------------------------------------------------------
    local need04=true
    ckpt_done "$SAMPLE" "04_fastqc_trimmed" && need04=false || true
    local need05=true
    ckpt_done "$SAMPLE" "05_fastq_to_ubam" && need05=false || true

    if [[ "$DO_BG_QC" == true && "$need04" == true && "$need05" == true ]]; then
        step "[${SAMPLE}] Steps 04+05 -- FastQC (trimmed) [background] + FastqToSam [foreground]"
        activate_tools fastqc
        local bg04_log="${TMP}/bg_04_fastqc.log"
        bg_submit "FastQC trimmed [background]" "$bg04_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"

        activate_tools picard
        run_tool "FastqToSam" \
            picard_common FastqToSam \
                F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" SORT_ORDER=queryname
        check_output "$UBAM" "unaligned BAM"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"

        # Wait for FastQC before potentially removing trimmed files
        if bg_wait_all --nonfatal; then ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
        else warn "[${SAMPLE}] FastQC trimmed failed -- will retry on re-run"; fi
        do_intermediate_cleanup "step 04+05" "$TRIMMED_R1" "$TRIMMED_R2"

    else
        if [[ "$need04" == true ]]; then
            step "[${SAMPLE}] Step 04 -- FastQC (trimmed)"
            activate_tools fastqc
            run_tool "FastQC (trimmed)" \
                fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"
            ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
        else log "[${SAMPLE}] Step 04 -- already done"; fi

        if [[ "$need05" == true ]]; then
            step "[${SAMPLE}] Step 05 -- picard FastqToSam"
            activate_tools picard
            run_tool "FastqToSam" \
                picard_common FastqToSam \
                    F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                    SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                    PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" SORT_ORDER=queryname
            check_output "$UBAM" "unaligned BAM"
            ckpt_mark "$SAMPLE" "05_fastq_to_ubam"
            do_intermediate_cleanup "step 05" "$TRIMMED_R1" "$TRIMMED_R2"
        else log "[${SAMPLE}] Step 05 -- already done"; fi
    fi

    # --------------------------------------------------------------------------
    # STEP 06 -- fgbio CopyUmiFromReadName -> RX tag
    # --log-level Warning: suppresses "processed N records" INFO lines.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 06 -- fgbio CopyUmiFromReadName"
    if ckpt_done "$SAMPLE" "06_copy_umi"; then log "Step 06 already done, skipping"
    else
        activate_tools fgbio
        run_tool "CopyUmiFromReadName" \
            fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                CopyUmiFromReadName --input="${UBAM}" --output="${UBAM_UMI}"
        check_output "$UBAM_UMI" "UMI-tagged unaligned BAM"

        activate_tools samtools
        local first_rx
        first_rx=$(samtools view "${UBAM_UMI}" | head -1 \
                   | grep -o 'RX:Z:[^[:space:]]*' || true)
        [[ -n "$first_rx" ]] \
            || die "[${SAMPLE}] No RX tags found. Check read names end with ':UMI1+UMI2'."
        log "[${SAMPLE}] RX tag verified: ${first_rx}"
        ckpt_mark "$SAMPLE" "06_copy_umi"
        do_intermediate_cleanup "step 06" "$UBAM"
    fi

    # --------------------------------------------------------------------------
    # STEP 07 -- picard SamToFastq -> R1 + R2 (non-interleaved)
    # Non-interleaved: avoids bwa -p zero-CIGAR parser edge case.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 07 -- picard SamToFastq (R1 + R2)"
    if ckpt_done "$SAMPLE" "07_ubam_to_fastq"; then log "Step 07 already done, skipping"
    else
        activate_tools picard
        run_tool "SamToFastq" \
            picard_common SamToFastq \
                I="${UBAM_UMI}" F="${ALIGN_R1}" F2="${ALIGN_R2}" \
                INCLUDE_NON_PF_READS=true
        check_output "$ALIGN_R1" "R1 FASTQ for alignment"
        ckpt_mark "$SAMPLE" "07_ubam_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 08 -- bwa mem -Y -K + samtools sort
    # -Y: soft-clip supplementary (required for MergeBamAlignment)
    # -K: 100 Mbp chunks, prevents bwa 0.7.17 [E::aux_parse] batch boundary bug
    # bwa [M:: lines filtered: mem_pestat, mem_process_seqs, bwa_idx_load
    # No samtools index: MergeBamAlignment doesn't need it; creates index via
    # CREATE_INDEX=true on its output.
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
            2> >(grep -Ev "^\[M::" >> "${LOGFILE}") \
        | samtools sort -@ "${EFF_SORT}" -T "${TMP}/samtools_sort" \
            -o "${ALIGNED_BAM}" - 2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem | samtools sort failed -- see log: ${LOGFILE}"
        check_output "$ALIGNED_BAM" "aligned BAM"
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
            picard_common MergeBamAlignment \
                UNMAPPED="${UBAM_UMI}" ALIGNED="${ALIGNED_BAM}" \
                O="${MERGED_BAM}" R="${REFERENCE}" \
                CLIP_ADAPTERS=false VALIDATION_STRINGENCY=SILENT \
                CREATE_INDEX=true EXPECTED_ORIENTATIONS=FR \
                MAX_GAPS=-1 SO=coordinate ALIGNER_PROPER_PAIR_FLAGS=false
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
            log "Step 10 already done, skipping"; PRE_CONS_BAM="$RECAL_BAM"
        else
            ckpt_clear "$SAMPLE" "10_bqsr"
            activate_tools gatk
            local RECAL_TABLE="${TMP}/${SAMPLE}_bqsr_recal.table"
            local -a ks_args=()
            for vcf in "${KNOWN_SITES_LIST[@]}"; do ks_args+=("--known-sites" "$vcf"); done
            run_tool "BaseRecalibrator" \
                gatk --verbosity ERROR BaseRecalibrator \
                    -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    -O "${RECAL_TABLE}" "${ks_args[@]}"
            run_tool "ApplyBQSR" \
                gatk --verbosity ERROR ApplyBQSR \
                    -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    --bqsr-recal-file "${RECAL_TABLE}" -O "${RECAL_BAM}"
            check_output "$RECAL_BAM" "recalibrated BAM"
            activate_tools samtools
            run_tool "samtools index (recal)" samtools index "${RECAL_BAM}"
            PRE_CONS_BAM="$RECAL_BAM"
            ckpt_mark "$SAMPLE" "10_bqsr"
            do_intermediate_cleanup "step 10" "$MERGED_BAM"
        fi
    else
        log "[${SAMPLE}] Step 10 -- BQSR skipped"
        PRE_CONS_BAM="$MERGED_BAM"
    fi

    # --------------------------------------------------------------------------
    # STEPS 11 + 12 + 13 -- Metrics [bg] + GroupReadsByUmi [fg]  (--bg-qc)
    # All three steps read PRE_CONS_BAM read-only; no write conflicts.
    # The background subshell inherits PATH/EBROOTPICARD from activate_tools
    # picard called just before the fork.
    # --------------------------------------------------------------------------
    local need11=true need12=true need13=true
    ckpt_done "$SAMPLE" "11_hs_metrics_pre" && need11=false || true
    ckpt_done "$SAMPLE" "12_aln_metrics"    && need12=false || true
    ckpt_done "$SAMPLE" "13_group_umi"      && need13=false || true

    if [[ "$DO_BG_QC" == true && ( "$need11" == true || "$need12" == true ) && "$need13" == true ]]; then
        step "[${SAMPLE}] Steps 11+12+13 -- Metrics [background] + GroupReadsByUmi [foreground]"
        activate_tools picard
        local EBR_PICARD="$EBROOTPICARD"
        local bg1112_log="${TMP}/bg_metrics.log"

        (
            set -euo pipefail
            _LAST_TOOLSET="picard"

            if [[ "$need11" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" CollectHsMetrics \
                    I="${PRE_CONS_BAM}" O="${QC}/${SAMPLE}.hs_metrics_pre.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_pre.txt" \
                    VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}" VERBOSITY=WARNING
            fi

            if [[ "$need12" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT \
                    TMP_DIR="${TMP}" VERBOSITY=WARNING

                local r_ok=false
                load_r_module && r_ok=true
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                    TMP_DIR="${TMP}" VERBOSITY=WARNING 2>&1 || {
                    printf "[WARN] InsertSizeMetrics failed (R: %s)\n" "$r_ok"
                }
            fi
        ) >> "$bg1112_log" 2>&1 &
        local bg1112_pid=$!
        _BG_PIDS+=("$bg1112_pid"); _BG_NAMES+=("Metrics bg"); _BG_LOGS+=("$bg1112_log")

        activate_tools fgbio
        run_tool "GroupReadsByUmi" \
            fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                GroupReadsByUmi \
                --strategy=paired --input="${PRE_CONS_BAM}" \
                --output="${GROUPED_BAM}" --raw-tag=RX \
                --min-map-q="${GROUP_MIN_MAPQ}" --edits="${GROUP_EDITS}" \
                --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
        check_output "$GROUPED_BAM" "grouped BAM"
        ckpt_mark "$SAMPLE" "13_group_umi"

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
            warn "[${SAMPLE}] Background metrics failed -- will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    else
        if [[ "$need11" == true ]]; then
            step "[${SAMPLE}] Step 11 -- picard CollectHsMetrics (pre-consensus)"
            ckpt_clear "$SAMPLE" "11_hs_metrics_pre"
            activate_tools picard
            run_tool "CollectHsMetrics (pre-consensus)" \
                picard_common CollectHsMetrics \
                    I="${PRE_CONS_BAM}" O="${QC}/${SAMPLE}.hs_metrics_pre.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_pre.txt" \
                    VALIDATION_STRINGENCY=SILENT
            check_output "${QC}/${SAMPLE}.hs_metrics_pre.txt" "pre-consensus HsMetrics"
            ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
        else log "[${SAMPLE}] Step 11 -- already done"; fi

        if [[ "$need12" == true ]]; then
            step "[${SAMPLE}] Step 12 -- picard AlignmentSummary + InsertSize"
            ckpt_clear "$SAMPLE" "12_aln_metrics"
            activate_tools picard
            run_tool "CollectAlignmentSummaryMetrics" \
                picard_common CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT
            check_output "${QC}/${SAMPLE}.alignment_summary_metrics.txt" "AlignmentSummaryMetrics"

            local r_available=false
            load_r_module && r_available=true
            log "  -> CollectInsertSizeMetrics (R: ${r_available})"
            if picard_common CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                    >> "${LOGFILE}" 2>&1; then
                log "  [OK] CollectInsertSizeMetrics"
            else
                warn "[${SAMPLE}] CollectInsertSizeMetrics non-zero (R unavail or too few reads)"
            fi
            ckpt_mark "$SAMPLE" "12_aln_metrics"
        else log "[${SAMPLE}] Step 12 -- already done"; fi

        if [[ "$need13" == true ]]; then
            step "[${SAMPLE}] Step 13 -- fgbio GroupReadsByUmi"
            ckpt_clear "$SAMPLE" "13_group_umi"
            activate_tools fgbio
            run_tool "GroupReadsByUmi" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    GroupReadsByUmi \
                    --strategy=paired --input="${PRE_CONS_BAM}" \
                    --output="${GROUPED_BAM}" --raw-tag=RX \
                    --min-map-q="${GROUP_MIN_MAPQ}" --edits="${GROUP_EDITS}" \
                    --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
            check_output "$GROUPED_BAM" "grouped BAM"
            ckpt_mark "$SAMPLE" "13_group_umi"
        else log "[${SAMPLE}] Step 13 -- already done"; fi
    fi

    # --------------------------------------------------------------------------
    # STEP 14 -- fgbio CallDuplexConsensusReads + picard SortSam (queryname)
    #
    # QueryName sort (v1.4.0 fix): fgbio emits TemplateCoordinate order; numeric
    # read names (lib:297, lib:1000009) sort DIFFERENTLY lexicographically vs
    # numerically ("1000009"<"297" because '1'<'2' in ASCII). picard
    # MergeBamAlignment sorts ALIGNED lexicographically and iterates it
    # synchronously with UNMAPPED; without SortSam the iterators fall out of
    # sync -> "Aligned record iterator is behind unmapped reads" crash.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 14 -- fgbio CallDuplexConsensusReads + SortSam"
    if ckpt_done "$SAMPLE" "14_call_consensus"; then log "Step 14 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "14_call_consensus"
        activate_tools fgbio

        local -a min_reads_args=()
        local _mr
        IFS=' ' read -ra _mr_vals <<< "$MIN_READS"
        for _mr in "${_mr_vals[@]}"; do min_reads_args+=(--min-reads "$_mr"); done

        log "  min-reads: ${MIN_READS}  |  error-rate-pre: ${ERROR_RATE_PRE_UMI}  |  post: ${ERROR_RATE_POST_UMI}  |  threads: ${EFF_CONSENSUS}"
        run_tool "CallDuplexConsensusReads" \
            fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                CallDuplexConsensusReads \
                --input="${GROUPED_BAM}" --output="${CONS_UBAM}" \
                --error-rate-pre-umi="${ERROR_RATE_PRE_UMI}" \
                --error-rate-post-umi="${ERROR_RATE_POST_UMI}" \
                --min-input-base-quality="${MIN_BASE_QUALITY}" \
                --threads="${EFF_CONSENSUS}" \
                "${min_reads_args[@]}"
        check_output "$CONS_UBAM" "consensus unaligned BAM"

        activate_tools picard
        run_tool "SortSam (consensus, queryname)" \
            picard_common SortSam I="${CONS_UBAM}" O="${CONS_UBAM_QS}" SO=queryname
        check_output "$CONS_UBAM_QS" "queryname-sorted consensus unaligned BAM"

        ckpt_mark "$SAMPLE" "14_call_consensus"
        do_intermediate_cleanup "step 14" "$CONS_UBAM" "$GROUPED_BAM" "$PRE_CONS_BAM"
    fi

    # Empty consensus guard
    activate_tools samtools
    local cons_count
    cons_count=$(samtools view -c "${CONS_UBAM_QS}" 2>>"${LOGFILE}") || cons_count=0
    if [[ "$cons_count" -eq 0 ]]; then
        warn "[${SAMPLE}] 0 consensus reads produced. Expected for low-depth data."
        warn "[${SAMPLE}] Skipping steps 15-20. Tip: use --min-reads '1 1 1' for toy data."
        return 0
    fi
    log "[${SAMPLE}] Consensus reads to align: ${cons_count}"

    # --------------------------------------------------------------------------
    # STEP 15 -- picard SamToFastq (consensus)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 15 -- picard SamToFastq (consensus R1 + R2)"
    if ckpt_done "$SAMPLE" "15_consensus_to_fastq"; then log "Step 15 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "15_consensus_to_fastq"
        activate_tools picard
        run_tool "SamToFastq (consensus)" \
            picard_common SamToFastq \
                I="${CONS_UBAM_QS}" F="${CONS_R1}" F2="${CONS_R2}" \
                INCLUDE_NON_PF_READS=true
        check_output "$CONS_R1" "consensus R1 FASTQ"
        ckpt_mark "$SAMPLE" "15_consensus_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 16 -- bwa mem -Y -K (consensus) + samtools sort
    # Same filtering and no-index optimization as step 08.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 16 -- bwa mem (consensus) + samtools sort"
    if ckpt_done "$SAMPLE" "16_align_consensus"; then log "Step 16 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "16_align_consensus"
        activate_tools bwa
        log "[${SAMPLE}] Aligning consensus reads (bwa mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
        bwa mem -Y -K "${BWA_CHUNK}" -t "${EFF_THREADS}" \
            "${REFERENCE}" "${CONS_R1}" "${CONS_R2}" \
            2> >(grep -Ev "^\[M::" >> "${LOGFILE}") \
        | samtools sort -@ "${EFF_SORT}" -T "${TMP}/samtools_sort_cons" \
            -o "${CONS_ALIGNED}" - 2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem (consensus) | samtools sort failed"
        check_output "$CONS_ALIGNED" "consensus aligned BAM"
        ckpt_mark "$SAMPLE" "16_align_consensus"
        do_intermediate_cleanup "step 16" "$CONS_R1" "$CONS_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 17 -- picard MergeBamAlignment (consensus)
    # UNMAPPED=CONS_UBAM_QS: queryname-sorted (v1.4.0 fix).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 17 -- picard MergeBamAlignment (consensus)"
    if ckpt_done "$SAMPLE" "17_merge_consensus"; then log "Step 17 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "17_merge_consensus"
        activate_tools picard
        run_tool "MergeBamAlignment (consensus)" \
            picard_common MergeBamAlignment \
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
                ATTRIBUTES_TO_RETAIN=ce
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
            picard_common AddOrReplaceReadGroups \
                I="${CONS_MERGED}" O="${FINAL_BAM}" \
                RGID="${SAMPLE}" RGLB="lib_${SAMPLE}" \
                RGPL=ILLUMINA RGSM="${SAMPLE}" RGPU=NA \
                CREATE_INDEX=true
        check_output "$FINAL_BAM" "final BAM"
        ckpt_mark "$SAMPLE" "18_read_groups"
        do_intermediate_cleanup "step 18" "$CONS_MERGED"
    fi

    # --------------------------------------------------------------------------
    # STEPS 19 + 20 -- post-consensus metrics + flagstat/idxstats  [ALWAYS PARALLEL]
    #
    # CollectHsMetrics (step 19), flagstat, and idxstats (step 20) all read
    # FINAL_BAM read-only and write to separate QC files.
    # Running all three as background jobs and waiting at the end saves
    # 30-120s/sample for large consensus BAMs.
    # --------------------------------------------------------------------------
    local need19=true need20=true
    ckpt_done "$SAMPLE" "19_hs_metrics_post" && need19=false || true
    ckpt_done "$SAMPLE" "20_flagstat"         && need20=false || true

    if [[ "$need19" == true || "$need20" == true ]]; then
        step "[${SAMPLE}] Steps 19+20 -- post-consensus metrics + flagstat [parallel]"
        activate_tools picard
        local EBR_PICARD2="$EBROOTPICARD"
        local bg19_log="${TMP}/bg_19_hsmet.log"
        local bg20f_log="${TMP}/bg_20_flagstat.log"
        local bg20i_log="${TMP}/bg_20_idxstats.log"

        if [[ "$need19" == true ]]; then
            ckpt_clear "$SAMPLE" "19_hs_metrics_post"
            (
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD2}/picard.jar" CollectHsMetrics \
                    I="${FINAL_BAM}" O="${QC}/${SAMPLE}.hs_metrics_post.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_post.txt" \
                    VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}" VERBOSITY=WARNING
            ) >> "$bg19_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("CollectHsMetrics post"); _BG_LOGS+=("$bg19_log")
        fi

        if [[ "$need20" == true ]]; then
            ckpt_clear "$SAMPLE" "20_flagstat"
            activate_tools samtools
            (samtools flagstat "${FINAL_BAM}" > "${QC}/${SAMPLE}.flagstat.txt") \
                >> "$bg20f_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools flagstat"); _BG_LOGS+=("$bg20f_log")

            (samtools idxstats "${FINAL_BAM}" > "${QC}/${SAMPLE}.idxstats.txt") \
                >> "$bg20i_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools idxstats"); _BG_LOGS+=("$bg20i_log")
        fi

        # Wait for all and mark checkpoints
        local step19_ok=true step20_ok=true i
        for i in "${!_BG_PIDS[@]}"; do
            local pid="${_BG_PIDS[$i]}" name="${_BG_NAMES[$i]}" bg_log="${_BG_LOGS[$i]}"
            if wait "$pid"; then
                log "  [OK] ${name}"
            else
                warn "  ${name} FAILED (non-fatal)"
                [[ "$name" == "CollectHsMetrics post" ]] && step19_ok=false
                [[ "$name" == samtools* ]] && step20_ok=false
            fi
            [[ -f "$bg_log" ]] && { cat "$bg_log" >> "${LOGFILE}"; rm -f "$bg_log"; }
        done
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

        [[ "$step19_ok" == true && "$need19" == true ]] && {
            check_output "${QC}/${SAMPLE}.hs_metrics_post.txt" "post-consensus HsMetrics"
            ckpt_mark "$SAMPLE" "19_hs_metrics_post"
        }
        [[ "$step20_ok" == true && "$need20" == true ]] && ckpt_mark "$SAMPLE" "20_flagstat"
    else
        log "[${SAMPLE}] Steps 19+20 -- already done"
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

    derive_java_mem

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
    local _eff=$(( THREADS / PARALLEL_SAMPLES ))
    _eff=$(( _eff < 1 ? 1 : _eff ))
    log "  Threads/sample         : ${_eff}  (bwa=${_eff}, sort=$(( _eff/2 < 10 ? _eff/2 : 10 )), consensus=$(( _eff < 8 ? _eff : 8 )))"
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
    prepare_interval_lists

    mapfile -t SAMPLES < <(
        tr -d '\r' < "$SAMPLE_SHEET" \
        | grep -v '^[[:space:]]*$' \
        | grep -v '^[[:space:]]*#'
    )
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples found in ${SAMPLE_SHEET}"
    log "Samples to process (${#SAMPLES[@]}), parallel limit: ${PARALLEL_SAMPLES}"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    # ── Parallel sample execution ───────────────────────────────────────────────
    local _threads_per_sample=$(( THREADS / PARALLEL_SAMPLES ))
    _threads_per_sample=$(( _threads_per_sample < 1 ? 1 : _threads_per_sample ))

    declare -a _POOL_PIDS=()
    declare -a _POOL_NAMES=()
    declare -a _POOL_LOGS=()
    declare -a FAILED_SAMPLES=()

    _pool_harvest() {
        local new_pids=() new_names=() new_logs=() i
        for i in "${!_POOL_PIDS[@]}"; do
            local pid="${_POOL_PIDS[$i]}" name="${_POOL_NAMES[$i]}" slog="${_POOL_LOGS[$i]}"
            if kill -0 "$pid" 2>/dev/null; then
                new_pids+=("$pid"); new_names+=("$name"); new_logs+=("$slog")
            else
                local rc=0; wait "$pid" || rc=$?
                [[ -f "$slog" ]] && cat "$slog" >> "$LOGFILE"
                if [[ $rc -eq 0 ]]; then log "[OK] Sample ${name} -- SUCCESS"
                else error "[FAIL] Sample ${name} -- FAILED"; FAILED_SAMPLES+=("$name"); fi
            fi
        done
        _POOL_PIDS=("${new_pids[@]+"${new_pids[@]}"}")
        _POOL_NAMES=("${new_names[@]+"${new_names[@]}"}")
        _POOL_LOGS=("${new_logs[@]+"${new_logs[@]}"}")
    }

    for SAMPLE in "${SAMPLES[@]}"; do
        while [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]]; do
            _pool_harvest
            [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]] && sleep 0.5
        done

        local s_log="${OUTPUT_DIR}/logs/${SAMPLE}_$(date '+%Y%m%d_%H%M%S').log"
        log ">>> Launching sample: ${SAMPLE}  (${_threads_per_sample} threads)"

        (
            set -euo pipefail
            LOGFILE="$s_log"
            # PARALLEL_SAMPLES=1: prevents double-division of threads inside
            # process_sample (THREADS already holds the per-sample allocation).
            PARALLEL_SAMPLES=1
            THREADS="$_threads_per_sample"
            _LAST_TOOLSET=""
            process_sample "$SAMPLE"
        ) &

        _POOL_PIDS+=($!)
        _POOL_NAMES+=("$SAMPLE")
        _POOL_LOGS+=("$s_log")
    done

    while [[ ${#_POOL_PIDS[@]} -gt 0 ]]; do
        _pool_harvest
        [[ ${#_POOL_PIDS[@]} -gt 0 ]] && sleep 0.5
    done

    # ── MultiQC ────────────────────────────────────────────────────────────────
    step "MultiQC -- aggregating QC reports"
    _LAST_TOOLSET=""
    activate_tools multiqc
    if multiqc \
            --outdir "${OUTPUT_DIR}/qc" \
            --filename "multiqc_report" \
            --force \
            "${OUTPUT_DIR}/qc" \
            >> "${LOGFILE}" 2>&1; then
        log "[OK] MultiQC: ${OUTPUT_DIR}/qc/multiqc_report.html"
    else
        warn "MultiQC non-zero exit -- report may be incomplete."
    fi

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
