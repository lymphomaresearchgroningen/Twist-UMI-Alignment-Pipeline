#!/usr/bin/env bash
# ==============================================================================
# twist_umi_preprocess.sh                                              v2.0.0
#
# FASTQ (demultiplexed, PE150) -> consensus OR UMI-aware-deduplicated BAM
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
#
# CHANGES IN v2.0.0:
#
#   MAJOR — Dual processing modes: --mode consensus|dedup
#     consensus (default): full duplex-consensus calling via fgbio
#       Steps 01-18C unchanged from v1.x. Final BAM: {SAMPLE}.consensus.bam
#     dedup: UMI-aware duplicate marking via picard MarkDuplicates
#       BARCODE_TAG=RX, DUPLEX_UMI=true (duplex-aware; picard handles
#       both '+' and '-' UMI separators from fgbio CopyUmiFromReadName).
#       Branches at step 13D; no consensus re-alignment.
#       Final BAM: {SAMPLE}.dedup.bam
#       Metrics: {SAMPLE}.markdup_metrics.txt -> MultiQC Picard MarkDuplicates
#     Steps 01-12 are 100% shared between both modes.
#
#   NEW — fgbio ErrorRateByReadPosition (--error-rate + --snp-vcf)
#     Profiles base error rates by read position, masking known-variant sites.
#     Step 12b [pre]:  on PRE_CONS_BAM, bg in 11+12+13 group (--bg-qc) or
#                      sequential after step 12 (no --bg-qc).
#                      Output: {SAMPLE}.pre.error_rate_by_read_position.txt
#     Step 21  [post]: on FINAL_BAM, always bg in 19+20+21 parallel group.
#                      Output: {SAMPLE}.post.error_rate_by_read_position.txt
#     Uses TARGET_BED as --intervals to restrict to panel (faster).
#     Both outputs feed MultiQC fgbio section.
#
#   NEW — samtools stats after alignment (step 08b)
#     Always background during step 09 (MergeBamAlignment).
#     Both read/write to separate locations — no conflict.
#     Output: {SAMPLE}.samtools_stats.txt -> MultiQC samtools section.
#
#   NEW — VCF sharing (--snp-vcf / --known-sites / --bqsr / --error-rate)
#     --snp-vcf FILE    VCF for ErrorRateByReadPosition (repeat for multiple;
#                       auto-enabled when provided together with --error-rate)
#     --known-sites FILE  VCF for BQSR (existing; repeat for multiple)
#     --bqsr            Explicit BQSR flag (also auto-set by --known-sites)
#     --error-rate      Enable ErrorRateByReadPosition
#     Sharing rules applied in validate_inputs:
#       BQSR on, no --known-sites  -> use --snp-vcf list as known-sites
#       --error-rate, no --snp-vcf -> use --known-sites list as SNP list
#     Example: --bqsr --error-rate --snp-vcf dbsnp.vcf shares one VCF for both.
#
#   NEW — Pipeline flowchart per run
#     {output-dir}/pipeline_flowchart.md: Mermaid diagram + step table.
#     Adapts to current mode, BQSR, ErrorRate, bg-qc configuration.
#     Shows tool+version, fg/bg tags, intermediate file names, step numbers.
#     Generated in main() before sample processing.
#
# BREAKING CHANGES from v1.x:
#   Final BAM renamed: {SAMPLE}.final.bam -> {SAMPLE}.consensus.bam or .dedup.bam
#   Checkpoints from v1.x incompatible — use --force when reusing output dirs.
#
# ALL PREVIOUS FIXES PRESERVED (v1.1-v1.7.0):
#   See v1.7.0 header for full history (picard arg order, bg overlaps,
#   java-mem auto-derive, PARALLEL_SAMPLES subshell, RX tag verify, etc.)
#
# QUICK START (nibbler cpu_r6515, 12 samples, consensus mode):
#   sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
#     twist_umi_preprocess_v2.0.0.sh \
#     --input-dir /path/to/fastqs --output-dir ./out \
#     --sample-sheet samples.txt \
#     --reference hg38.fasta --target-bed panel.bed \
#     --parallel-samples 6 --bg-qc --cleanup-intermediate \
#     --mode consensus
#
# QUICK START (dedup mode + error rate + BQSR sharing one dbSNP VCF):
#   sbatch ... twist_umi_preprocess_v2.0.0.sh \
#     ... --mode dedup --bqsr --error-rate \
#     --snp-vcf /path/to/Homo_sapiens_assembly38.dbsnp138.vcf.gz
# ==============================================================================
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

readonly SCRIPT_VERSION="2.0.0"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"

# -- Thread / memory defaults ---------------------------------------------------
THREADS="${SLURM_CPUS_PER_TASK:-8}"
JAVA_MEM=""
BWA_CHUNK=100000000

# -- Module versions ------------------------------------------------------------
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"
MOD_R="R/4.4.2-foss-2022a-bare"
BASE_MODULES=""

# -- Adapter sequences ----------------------------------------------------------
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# -- Twist UMI pipeline parameters ---------------------------------------------
MIN_READS="2 1 1"
ERROR_RATE_PRE_UMI=45
ERROR_RATE_POST_UMI=30
MIN_BASE_QUALITY=30
GROUP_MIN_MAPQ=10
GROUP_EDITS=1
CUTADAPT_MIN_LENGTH=36
CUTADAPT_QUALITY=20

# -- Feature flags --------------------------------------------------------------
PIPELINE_MODE="consensus"   # consensus | dedup
DO_BQSR=false
DO_ERROR_RATE=false
DO_CLEANUP=false
DO_INTERMEDIATE_CLEANUP=false
DO_BG_QC=false
PARALLEL_SAMPLES=1
FORCE=false

# -- Required arguments ---------------------------------------------------------
INPUT_DIR=""
OUTPUT_DIR=""
SAMPLE_SHEET=""
REFERENCE=""
TARGET_BED=""
BAIT_BED=""
KNOWN_SITES_LIST=()
SNP_VCF_LIST=()
REFERENCE_DICT=""
TARGET_INTERVAL_LIST=""
BAIT_INTERVAL_LIST=""
LOGFILE=""
CHECKPOINT_BASE=""

# -- Module caching (per-process) -----------------------------------------------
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

MODE
  --mode STR    Processing mode: consensus | dedup  [default: consensus]
                  consensus: fgbio duplex consensus calling (steps 01-18C)
                             Final BAM: {SAMPLE}.consensus.bam
                  dedup:     picard MarkDuplicates UMI-aware deduplication
                             (BARCODE_TAG=RX, DUPLEX_UMI=true)
                             Final BAM: {SAMPLE}.dedup.bam

OPTIONAL
  --bait-bed    FILE  Bait/probe BED  [default: same as target]
  --known-sites FILE  VCF for BQSR (repeat for multiple; auto-enables BQSR)
  --bqsr              Explicitly enable BQSR (requires --known-sites or --snp-vcf)
  --snp-vcf     FILE  VCF of known SNPs for ErrorRateByReadPosition
                      (repeat for multiple; auto-shares with BQSR if needed)
  --error-rate        Enable fgbio ErrorRateByReadPosition (pre + post BAM).
                      Requires --snp-vcf, or --known-sites (shared automatically).
  --parallel-samples N  Run N samples concurrently.  [default: 1]
  --bg-qc             Overlap QC/metrics steps with adjacent pipeline steps.
  --threads     INT   Total CPUs.  [default: \$SLURM_CPUS_PER_TASK or 8]
  --java-mem    STR   JVM heap, e.g. 12g.  [default: auto-derived from SLURM]
  --min-reads   STR   fgbio min-reads  [default: "${MIN_READS}"]
  --bwa-chunk   INT   bwa -K chunk size  [default: ${BWA_CHUNK}]
  --cleanup           Remove per-sample tmp directory on success
  --cleanup-intermediate  Remove large intermediates as soon as safe
  --force             Ignore checkpoints; re-run all steps
  --base-modules STR  Space-separated extra modules to load first

MODULE OVERRIDES
  --mod-bwa/samtools/fastqc/cutadapt/picard/fgbio/gatk/multiqc/r STR

  --help              Print this message and exit

VCF SHARING (BQSR + ErrorRateByReadPosition)
  If --bqsr is enabled but no --known-sites provided: uses --snp-vcf list.
  If --error-rate enabled but no --snp-vcf provided: uses --known-sites list.
  Minimal example sharing one dbSNP VCF for both:
    --bqsr --error-rate --snp-vcf /path/to/dbsnp138.vcf.gz

NIBBLER CLUSTER — RECOMMENDED SETTINGS (cpu_r6515, 64 CPUs, 514 GB)
  Strategy B (6 samples, 10 threads each) recommended:
    #SBATCH --cpus-per-task=60 --mem=450G
    script: --parallel-samples 6 --bg-qc --cleanup-intermediate

  Dedup mode is faster than consensus (no second bwa alignment).
  With --error-rate, add ~10% extra wall-time estimate.

EOF
}

# ==============================================================================
# ARGUMENT PARSING
# ==============================================================================
parse_args() {
    [[ $# -eq 0 ]] && { usage; exit 0; }
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --input-dir)             INPUT_DIR="$2";             shift 2 ;;
            --output-dir)            OUTPUT_DIR="$2";            shift 2 ;;
            --sample-sheet)          SAMPLE_SHEET="$2";          shift 2 ;;
            --reference)             REFERENCE="$2";             shift 2 ;;
            --target-bed)            TARGET_BED="$2";            shift 2 ;;
            --bait-bed)              BAIT_BED="$2";              shift 2 ;;
            --mode)                  PIPELINE_MODE="$2";         shift 2 ;;
            --known-sites)           KNOWN_SITES_LIST+=("$2");   shift 2 ;;
            --bqsr)                  DO_BQSR=true;               shift   ;;
            --snp-vcf)               SNP_VCF_LIST+=("$2");       shift 2 ;;
            --error-rate)            DO_ERROR_RATE=true;         shift   ;;
            --threads)               THREADS="$2";               shift 2 ;;
            --java-mem)              JAVA_MEM="$2";              shift 2 ;;
            --min-reads)             MIN_READS="$2";             shift 2 ;;
            --bwa-chunk)             BWA_CHUNK="$2";             shift 2 ;;
            --parallel-samples)      PARALLEL_SAMPLES="$2";      shift 2 ;;
            --bg-qc)                 DO_BG_QC=true;              shift   ;;
            --cleanup)               DO_CLEANUP=true;            shift   ;;
            --cleanup-intermediate)  DO_INTERMEDIATE_CLEANUP=true; shift ;;
            --force)                 FORCE=true;                 shift   ;;
            --base-modules)          BASE_MODULES="$2";          shift 2 ;;
            --mod-bwa)               MOD_BWA="$2";               shift 2 ;;
            --mod-samtools)          MOD_SAMTOOLS="$2";          shift 2 ;;
            --mod-fastqc)            MOD_FASTQC="$2";            shift 2 ;;
            --mod-cutadapt)          MOD_CUTADAPT="$2";          shift 2 ;;
            --mod-picard)            MOD_PICARD="$2";            shift 2 ;;
            --mod-fgbio)             MOD_FGBIO="$2";             shift 2 ;;
            --mod-gatk)              MOD_GATK="$2";              shift 2 ;;
            --mod-multiqc)           MOD_MULTIQC="$2";           shift 2 ;;
            --mod-r)                 MOD_R="$2";                 shift 2 ;;
            --help|-h)               usage; exit 0 ;;
            *) die "Unknown argument: '$1'. See --help." ;;
        esac
    done
}

# ==============================================================================
# AUTO-DERIVE java-mem FROM SLURM MEMORY
# ==============================================================================
derive_java_mem() {
    [[ -n "$JAVA_MEM" ]] && return
    local mem_mb=0
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        mem_mb="$SLURM_MEM_PER_NODE"
    elif [[ -n "${SLURM_MEM_PER_CPU:-}" && -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
        mem_mb=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK ))
    fi
    if [[ $mem_mb -gt 0 ]]; then
        local per_sample_mb=$(( mem_mb / PARALLEL_SAMPLES ))
        local heap_mb=$(( per_sample_mb * 60 / 100 ))
        local heap_gb=$(( heap_mb / 1024 ))
        [[ $heap_gb -lt 4  ]] && heap_gb=4
        [[ $heap_gb -gt 24 ]] && heap_gb=24
        JAVA_MEM="${heap_gb}g"
        log "Auto-derived java-mem: ${JAVA_MEM}  (SLURM_MEM_PER_NODE=${mem_mb} MB, parallel_samples=${PARALLEL_SAMPLES})"
    else
        JAVA_MEM="8g"
        log "java-mem defaulting to ${JAVA_MEM} (no SLURM memory info)"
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

    [[ "$PIPELINE_MODE" == "consensus" || "$PIPELINE_MODE" == "dedup" ]] \
        || die "--mode must be 'consensus' or 'dedup' (got: '${PIPELINE_MODE}')"

    [[ -d "$INPUT_DIR"    ]] || die "Input dir not found: ${INPUT_DIR}"
    [[ -f "$SAMPLE_SHEET" ]] || die "Sample sheet not found: ${SAMPLE_SHEET}"
    [[ -f "$REFERENCE"    ]] || die "Reference FASTA not found: ${REFERENCE}"
    [[ -f "$TARGET_BED"   ]] || die "Target BED not found: ${TARGET_BED}"
    [[ -f "${REFERENCE}.fai" ]] || die ".fai missing. Run: samtools faidx ${REFERENCE}"

    if   [[ -f "${REFERENCE%.fa}.dict"     ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict"  ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"         ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else die ".dict not found for ${REFERENCE}"; fi

    local bwt_found=false
    for _bwt in "${REFERENCE}.bwt" "${REFERENCE%.fa}.bwt" "${REFERENCE%.fasta}.bwt"; do
        [[ -f "$_bwt" ]] && { bwt_found=true; break; }
    done
    [[ "$bwt_found" == true ]] || die "BWA index (.bwt) not found."

    # Validate explicit --known-sites
    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "--known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index (.tbi/.csi) not found: ${vcf}"
    done
    [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] && DO_BQSR=true

    # Validate explicit --snp-vcf
    for vcf in "${SNP_VCF_LIST[@]+"${SNP_VCF_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "--snp-vcf VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index (.tbi/.csi) not found: ${vcf}"
    done

    # -- VCF sharing logic -------------------------------------------------------
    # BQSR requested but no --known-sites -> fall back to --snp-vcf
    if [[ "$DO_BQSR" == true && ${#KNOWN_SITES_LIST[@]} -eq 0 ]]; then
        [[ ${#SNP_VCF_LIST[@]} -gt 0 ]] \
            || die "BQSR requires --known-sites or (when --error-rate) --snp-vcf"
        KNOWN_SITES_LIST=("${SNP_VCF_LIST[@]}")
        log "BQSR: using --snp-vcf list as known-sites (VCF sharing)"
    fi
    # --error-rate requested but no --snp-vcf -> fall back to --known-sites
    if [[ "$DO_ERROR_RATE" == true && ${#SNP_VCF_LIST[@]} -eq 0 ]]; then
        [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] \
            || die "--error-rate requires --snp-vcf or (when --bqsr) --known-sites"
        SNP_VCF_LIST=("${KNOWN_SITES_LIST[@]}")
        log "ErrorRateByReadPosition: using --known-sites list as SNP VCFs (VCF sharing)"
    fi
    # Sanity: --error-rate still needs VCFs after sharing
    if [[ "$DO_ERROR_RATE" == true && ${#SNP_VCF_LIST[@]} -eq 0 ]]; then
        die "--error-rate enabled but no SNP VCFs available (provide --snp-vcf)"
    fi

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
# INTERVAL LIST PREPARATION
# ==============================================================================
prepare_interval_lists() {
    local scratch="${OUTPUT_DIR}/tmp/intervals"
    mkdir -p "$scratch"
    TARGET_INTERVAL_LIST="${scratch}/target.interval_list"
    BAIT_INTERVAL_LIST="${scratch}/bait.interval_list"

    if [[ -f "$TARGET_INTERVAL_LIST" && -f "$BAIT_INTERVAL_LIST" && "$FORCE" != true ]]; then
        log "Interval lists already present, skipping"; return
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
# PIPELINE FLOWCHART GENERATOR
# Writes {output-dir}/pipeline_flowchart.md with Mermaid diagram + step table.
# Adapts to current mode, BQSR, ErrorRate, bg-qc configuration.
# Call from main() after configuration is finalised.
# ==============================================================================
generate_flowchart() {
    local out="${OUTPUT_DIR}/pipeline_flowchart.md"
    log "Generating pipeline flowchart -> ${out}"

    # Extract short version strings from module names (e.g. "BWA/0.7.17-GCC..." -> "0.7.17")
    local bwa_v;  bwa_v=$(echo  "$MOD_BWA"      | sed 's|.*/||;s/-.*//')
    local sam_v;  sam_v=$(echo  "$MOD_SAMTOOLS"  | sed 's|.*/||;s/-.*//')
    local fqc_v;  fqc_v=$(echo  "$MOD_FASTQC"   | sed 's|.*/||;s/-.*//')
    local cut_v;  cut_v=$(echo  "$MOD_CUTADAPT"  | sed 's|.*/||;s/-.*//')
    local pic_v;  pic_v=$(echo  "$MOD_PICARD"    | sed 's|.*/||;s/-.*//')
    local fgb_v;  fgb_v=$(echo  "$MOD_FGBIO"    | sed 's|.*/||;s/-.*//')
    local gat_v;  gat_v=$(echo  "$MOD_GATK"     | sed 's|.*/||;s/-.*//')

    local mode_label
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        mode_label="**consensus** (fgbio duplex calling)"
    else
        mode_label="**dedup** (picard MarkDuplicates UMI-aware)"
    fi

    {
    cat <<HEADER
# Pipeline Flowchart — v${SCRIPT_VERSION}

| Parameter | Value |
|-----------|-------|
| Version | ${SCRIPT_VERSION} |
| Generated | $(date '+%Y-%m-%dT%H:%M:%S') |
| Mode | ${mode_label} |
| BQSR | ${DO_BQSR} |
| ErrorRateByReadPosition | ${DO_ERROR_RATE} |
| Background QC | ${DO_BG_QC} |
| Parallel samples | ${PARALLEL_SAMPLES} |
| Threads (total) | ${THREADS} |

> **Legend:** Blue = foreground step | Orange = background step | Green = optional step  
> Dashed arrows (-.->): background step finishes before the next node proceeds.  
> File names shown without sample prefix for brevity ({SAMPLE} is implicit).

\`\`\`mermaid
flowchart TD
    classDef fg   fill:#2d7dd2,color:#fff,stroke:#1a5fa8,stroke-width:2px
    classDef bg   fill:#e07000,color:#fff,stroke:#a05000,stroke-width:2px
    classDef opt  fill:#4a8c0f,color:#fff,stroke:#366008,stroke-width:2px
    classDef io   fill:#f0f0ed,stroke:#888,color:#333,stroke-width:1px

    IN(["INPUT\n{SAMPLE}_*_R1/R2.fastq.gz"]):::io

    S01["01 · Merge FASTQ lanes [FG]\ncat / ln -s\nmerged_R1.fastq.gz\nmerged_R2.fastq.gz"]:::fg
    S02["02 · FastQC raw [BG]\nFastQC ${fqc_v}\n{SAMPLE}_R1/R2_fastqc.html/zip"]:::bg
    S03["03 · Cutadapt [FG]\ncutadapt ${cut_v}\ntrimmed_R1/R2.fastq.gz\n{SAMPLE}.cutadapt.json"]:::fg
    S04["04 · FastQC trimmed [BG]\nFastQC ${fqc_v}\ntrimmed_*_fastqc.html/zip"]:::bg
    S05["05 · FastqToSam [FG]\npicard ${pic_v}\nunaligned.bam"]:::fg
    S06["06 · CopyUmiFromReadName\nfgbio ${fgb_v}\nunaligned_umi.bam"]:::fg
    S07["07 · SamToFastq\npicard ${pic_v}\nalign_R1/R2.fastq.gz"]:::fg
    S08["08 · bwa mem + samtools sort [FG]\nbwa ${bwa_v} + samtools ${sam_v}\naligned.bam"]:::fg
    S08b["08b · samtools stats [BG]\nsamtools ${sam_v}\n{SAMPLE}.samtools_stats.txt"]:::bg
    S09["09 · MergeBamAlignment [FG]\npicard ${pic_v}\nmerged.bam"]:::fg
HEADER

    if [[ "$DO_BQSR" == true ]]; then
        cat <<BQSR
    S10["10 · GATK BQSR [OPT]\nGATK ${gat_v}\nrecalibrated.bam"]:::opt
BQSR
    fi

    cat <<METRICS
    S11["11 · CollectHsMetrics pre [BG]\npicard ${pic_v}\n{SAMPLE}.hs_metrics_pre.txt\n{SAMPLE}.per_target_coverage_pre.txt"]:::bg
    S12["12 · AlignmentSummary + InsertSize [BG]\npicard ${pic_v}\n{SAMPLE}.alignment_summary_metrics.txt\n{SAMPLE}.insert_size_metrics.txt"]:::bg
METRICS

    if [[ "$DO_ERROR_RATE" == true ]]; then
        cat <<ERRPRE
    S12b["12b · ErrorRateByReadPosition pre [BG]\nfgbio ${fgb_v}\n{SAMPLE}.pre.error_rate_by_read_position.txt"]:::bg
ERRPRE
    fi

    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        cat <<CONS
    S13["13 · GroupReadsByUmi [FG]\nfgbio ${fgb_v}\ngrouped.bam\n{SAMPLE}.family_size_histogram.txt"]:::fg
    S14["14 · CallDuplexConsensusReads + SortSam\nfgbio ${fgb_v}\nconsensus_unaligned.bam"]:::fg
    S15["15 · SamToFastq consensus\npicard ${pic_v}\nconsensus_R1/R2.fastq.gz"]:::fg
    S16["16 · bwa mem consensus + sort\nbwa ${bwa_v} + samtools ${sam_v}\nconsensus_aligned.bam"]:::fg
    S17["17 · MergeBamAlignment consensus\npicard ${pic_v}\nconsensus_merged.bam"]:::fg
    S18["18 · AddOrReplaceReadGroups\npicard ${pic_v}\n{SAMPLE}.consensus.bam FINAL"]:::fg
CONS
    else
        cat <<DEDUP
    S13D["13D · MarkDuplicates UMI-aware [FG]\npicard ${pic_v}\nBARCODE_TAG=RX DUPLEX_UMI=true\n{SAMPLE}.dedup.bam FINAL\n{SAMPLE}.markdup_metrics.txt"]:::fg
DEDUP
    fi

    cat <<POST
    S19["19 · CollectHsMetrics post [BG]\npicard ${pic_v}\n{SAMPLE}.hs_metrics_post.txt\n{SAMPLE}.per_target_coverage_post.txt"]:::bg
    S20["20 · flagstat + idxstats [BG]\nsamtools ${sam_v}\n{SAMPLE}.flagstat.txt\n{SAMPLE}.idxstats.txt"]:::bg
POST

    if [[ "$DO_ERROR_RATE" == true ]]; then
        cat <<ERRPOST
    S21["21 · ErrorRateByReadPosition post [BG]\nfgbio ${fgb_v}\n{SAMPLE}.post.error_rate_by_read_position.txt"]:::bg
ERRPOST
    fi

    cat <<MQCOUT
    OUT(["FINAL BAM + MultiQC Report\nmultiqc_report.html"]):::io

    %% --- Edges ---
    IN  --> S01
    S01 --> S02
    S01 --> S03
    S02 -.-> S03
    S03 --> S04
    S03 --> S05
    S04 -.-> S05
    S05 --> S06 --> S07 --> S08
    S08 --> S08b
    S08 --> S09
    S08b -.-> S09
MQCOUT

    if [[ "$DO_BQSR" == true ]]; then
        echo "    S09 --> S10"
        echo "    S10 --> S11"
        echo "    S10 --> S12"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S10 --> S12b"
    else
        echo "    S09 --> S11"
        echo "    S09 --> S12"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S09 --> S12b"
    fi

    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        echo "    S11 -.-> S13"
        echo "    S12 -.-> S13"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S12b -.-> S13"
        echo "    S13 --> S14 --> S15 --> S16 --> S17 --> S18"
        echo "    S18 --> S19"
        echo "    S18 --> S20"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S18 --> S21"
    else
        echo "    S11 -.-> S13D"
        echo "    S12 -.-> S13D"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S12b -.-> S13D"
        echo "    S13D --> S19"
        echo "    S13D --> S20"
        [[ "$DO_ERROR_RATE" == true ]] && echo "    S13D --> S21"
    fi

    cat <<EDGES_END
    S19 -.-> OUT
    S20 -.-> OUT
EDGES_END
    [[ "$DO_ERROR_RATE" == true ]] && echo "    S21 -.-> OUT"

    echo '```'
    echo ""
    echo "## Step summary"
    echo ""
    echo "| Step | Tool | Mode | Output files | fg/bg |"
    echo "|------|------|------|--------------|-------|"
    echo "| 01 · Merge FASTQ lanes | cat / ln -s | shared | \`merged_R1/R2.fastq.gz\` | fg |"
    echo "| 02 · FastQC raw | FastQC ${fqc_v} | shared | \`_R1/R2_fastqc.html/zip\` | bg with 03 |"
    echo "| 03 · Cutadapt | cutadapt ${cut_v} | shared | \`trimmed_R1/R2.fastq.gz\`, \`*.cutadapt.json\` | fg |"
    echo "| 04 · FastQC trimmed | FastQC ${fqc_v} | shared | \`trimmed_*_fastqc.html/zip\` | bg with 05 |"
    echo "| 05 · FastqToSam | picard ${pic_v} | shared | \`unaligned.bam\` | fg |"
    echo "| 06 · CopyUmiFromReadName | fgbio ${fgb_v} | shared | \`unaligned_umi.bam\` | fg |"
    echo "| 07 · SamToFastq | picard ${pic_v} | shared | \`align_R1/R2.fastq.gz\` | fg |"
    echo "| 08 · bwa mem + samtools sort | bwa ${bwa_v}, samtools ${sam_v} | shared | \`aligned.bam\` | fg |"
    echo "| **08b · samtools stats** | samtools ${sam_v} | shared | \`{S}.samtools_stats.txt\` | **bg with 09** |"
    echo "| 09 · MergeBamAlignment | picard ${pic_v} | shared | \`merged.bam\` | fg |"
    [[ "$DO_BQSR" == true ]] && \
        echo "| **10 · GATK BQSR** | GATK ${gat_v} | shared (opt) | \`recalibrated.bam\` | fg |"
    echo "| 11 · CollectHsMetrics pre | picard ${pic_v} | shared | \`*.hs_metrics_pre.txt\` | bg with 13 |"
    echo "| 12 · AlignmentSummary + InsertSize | picard ${pic_v} | shared | \`*.alignment_summary_metrics.txt\`, \`*.insert_size_metrics.txt\` | bg with 13 |"
    [[ "$DO_ERROR_RATE" == true ]] && \
        echo "| **12b · ErrorRateByReadPosition pre** | fgbio ${fgb_v} | shared (opt) | \`*.pre.error_rate_by_read_position.txt\` | **bg with 13** |"

    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        echo "| 13 · GroupReadsByUmi | fgbio ${fgb_v} | consensus | \`grouped.bam\`, \`*.family_size_histogram.txt\` | fg |"
        echo "| 14 · CallDuplexConsensusReads | fgbio ${fgb_v} | consensus | \`consensus_unaligned.bam\` | fg |"
        echo "| 15 · SamToFastq (consensus) | picard ${pic_v} | consensus | \`consensus_R1/R2.fastq.gz\` | fg |"
        echo "| 16 · bwa mem (consensus) | bwa ${bwa_v}, samtools ${sam_v} | consensus | \`consensus_aligned.bam\` | fg |"
        echo "| 17 · MergeBamAlignment (consensus) | picard ${pic_v} | consensus | \`consensus_merged.bam\` | fg |"
        echo "| 18 · AddOrReplaceReadGroups | picard ${pic_v} | consensus | \`{SAMPLE}.consensus.bam\` ? | fg |"
    else
        echo "| **13D · MarkDuplicates UMI-aware** | picard ${pic_v} | dedup | \`{SAMPLE}.dedup.bam\` ?, \`*.markdup_metrics.txt\` | fg |"
    fi

    echo "| 19 · CollectHsMetrics post | picard ${pic_v} | shared | \`*.hs_metrics_post.txt\` | bg with 20 |"
    echo "| 20 · flagstat + idxstats | samtools ${sam_v} | shared | \`*.flagstat.txt\`, \`*.idxstats.txt\` | bg with 19 |"
    [[ "$DO_ERROR_RATE" == true ]] && \
        echo "| **21 · ErrorRateByReadPosition post** | fgbio ${fgb_v} | shared (opt) | \`*.post.error_rate_by_read_position.txt\` | **bg with 19+20** |"

    echo ""
    echo "## MultiQC sections fed by this run"
    echo ""
    echo "| MultiQC section | Source files |"
    echo "|-----------------|--------------|"
    echo "| FastQC | \`*_fastqc.{html,zip}\` |"
    echo "| Cutadapt | \`*.cutadapt.json\` |"
    echo "| Picard HsMetrics | \`*.hs_metrics_{pre,post}.txt\` |"
    echo "| Picard AlignmentSummaryMetrics | \`*.alignment_summary_metrics.txt\` |"
    echo "| Picard InsertSizeMetrics | \`*.insert_size_metrics.txt\` |"
    [[ "$PIPELINE_MODE" == "consensus" ]] && \
        echo "| fgbio GroupByUmi family size | \`*.family_size_histogram.txt\` |"
    [[ "$PIPELINE_MODE" == "dedup" ]] && \
        echo "| Picard MarkDuplicates | \`*.markdup_metrics.txt\` |"
    echo "| samtools flagstat | \`*.flagstat.txt\` |"
    echo "| samtools idxstats | \`*.idxstats.txt\` |"
    echo "| samtools stats | \`*.samtools_stats.txt\` |"
    [[ "$DO_BQSR" == true ]] && \
        echo "| GATK BQSR | \`*_bqsr_recal.table\` |"
    [[ "$DO_ERROR_RATE" == true ]] && \
        echo "| fgbio ErrorRateByReadPosition | \`*.{pre,post}.error_rate_by_read_position.txt\` |"

    } > "$out"

    log "[OK] Flowchart written: ${out}"
}

# ==============================================================================
# PER-SAMPLE PROCESSING
# ==============================================================================
process_sample() {
    local SAMPLE="$1"

    _LAST_TOOLSET=""
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    local EFF_THREADS=$(( THREADS / PARALLEL_SAMPLES ))
    EFF_THREADS=$(( EFF_THREADS < 1 ? 1 : EFF_THREADS ))
    local EFF_SORT=$(( EFF_THREADS / 2 ))
    EFF_SORT=$(( EFF_SORT < 1 ? 1 : EFF_SORT ))
    EFF_SORT=$(( EFF_SORT > 10 ? 10 : EFF_SORT ))
    local EFF_CONSENSUS=$(( EFF_THREADS < 8 ? EFF_THREADS : 8 ))

    local TMP="${OUTPUT_DIR}/tmp/${SAMPLE}"
    local QC="${OUTPUT_DIR}/qc/${SAMPLE}"
    mkdir -p "$TMP" "$QC"

    # Mode-dependent final BAM name
    local FINAL_BAM
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.consensus.bam"
    else
        FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.dedup.bam"
    fi

    step "SAMPLE: ${SAMPLE}  [mode=${PIPELINE_MODE}  bwa=${EFF_THREADS}T  sort=${EFF_SORT}T  consensus=${EFF_CONSENSUS}T]"

    # -- File paths --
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
    # consensus-mode paths
    local GROUPED_BAM="${TMP}/${SAMPLE}_grouped.bam"
    local CONS_UBAM="${TMP}/${SAMPLE}_consensus_unaligned.bam"
    local CONS_UBAM_QS="${TMP}/${SAMPLE}_consensus_unaligned_qs.bam"
    local CONS_R1="${TMP}/${SAMPLE}_consensus_R1.fastq.gz"
    local CONS_R2="${TMP}/${SAMPLE}_consensus_R2.fastq.gz"
    local CONS_ALIGNED="${TMP}/${SAMPLE}_consensus_aligned.bam"
    local CONS_MERGED="${TMP}/${SAMPLE}_consensus_merged.bam"
    # dedup-mode paths
    local DEDUP_BAM_TMP="${TMP}/${SAMPLE}_markdup.bam"

    # picard shorthand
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
    # STEPS 02 + 03 -- FastQC (raw) [bg] + Cutadapt [fg]
    # --------------------------------------------------------------------------
    local need02=true need03=true
    ckpt_done "$SAMPLE" "02_fastqc_raw" && need02=false || true
    ckpt_done "$SAMPLE" "03_cutadapt"   && need03=false || true

    if [[ "$DO_BG_QC" == true && "$need02" == true && "$need03" == true ]]; then
        step "[${SAMPLE}] Steps 02+03 -- FastQC raw [bg] + Cutadapt [fg]"
        activate_tools fastqc
        local bg02_log="${TMP}/bg_02_fastqc.log"
        bg_submit "FastQC raw" "$bg02_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"

        activate_tools cutadapt
        log "  R1 adapter: ${ADAPTER_R1}  |  R2 adapter: ${ADAPTER_R2}"
        log "  Quality: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}  |  Cores: ${EFF_THREADS}"
        run_tool "cutadapt" \
            cutadapt -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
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
                cutadapt -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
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
    # STEPS 04 + 05 -- FastQC (trimmed) [bg] + FastqToSam [fg]
    # --------------------------------------------------------------------------
    local need04=true need05=true
    ckpt_done "$SAMPLE" "04_fastqc_trimmed" && need04=false || true
    ckpt_done "$SAMPLE" "05_fastq_to_ubam"  && need05=false || true

    if [[ "$DO_BG_QC" == true && "$need04" == true && "$need05" == true ]]; then
        step "[${SAMPLE}] Steps 04+05 -- FastQC trimmed [bg] + FastqToSam [fg]"
        activate_tools fastqc
        local bg04_log="${TMP}/bg_04_fastqc.log"
        bg_submit "FastQC trimmed" "$bg04_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"

        activate_tools picard
        run_tool "FastqToSam" \
            picard_common FastqToSam \
                F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" SORT_ORDER=queryname
        check_output "$UBAM" "unaligned BAM"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"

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
        || die "[${SAMPLE}] bwa mem | samtools sort failed"
        check_output "$ALIGNED_BAM" "aligned BAM"
        ckpt_mark "$SAMPLE" "08_align"
        do_intermediate_cleanup "step 08" "$ALIGN_R1" "$ALIGN_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 08b -- samtools stats [always background during step 09]
    # Reads ALIGNED_BAM (read-only), writes to separate QC file.
    # MergeBamAlignment is slow; stats is fast — always worth overlapping.
    # Output: {SAMPLE}.samtools_stats.txt -> MultiQC samtools section.
    # --------------------------------------------------------------------------
    local need08b=true
    ckpt_done "$SAMPLE" "08b_samtools_stats" && need08b=false || true
    if [[ "$need08b" == true ]]; then
        ckpt_clear "$SAMPLE" "08b_samtools_stats"
        activate_tools samtools
        local bg08b_log="${TMP}/bg_08b_stats.log"
        local _sam_stats_out="${QC}/${SAMPLE}.samtools_stats.txt"
        log "  -> samtools stats [background]"
        ( set -euo pipefail
          module purge 2>/dev/null || true
          module load "$MOD_SAMTOOLS"
          samtools stats "${ALIGNED_BAM}" > "${_sam_stats_out}"
        ) >> "$bg08b_log" 2>&1 &
        _BG_PIDS+=($!); _BG_NAMES+=("samtools stats"); _BG_LOGS+=("$bg08b_log")
    else
        log "[${SAMPLE}] Step 08b (samtools stats) -- already done"
    fi

    # --------------------------------------------------------------------------
    # STEP 09 -- picard MergeBamAlignment (pre-consensus / pre-dedup)
    # [fg while samtools stats runs in background from step 08b]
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

    # Wait for samtools stats background job (08b)
    if [[ "$need08b" == true ]]; then
        if bg_wait_all --nonfatal; then
            check_output "${QC}/${SAMPLE}.samtools_stats.txt" "samtools stats"
            ckpt_mark "$SAMPLE" "08b_samtools_stats"
        else
            warn "[${SAMPLE}] samtools stats failed (step 08b) -- will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()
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
            # Copy BQSR table to QC dir for MultiQC
            cp "${RECAL_TABLE}" "${QC}/${SAMPLE}_bqsr_recal.table" 2>/dev/null || true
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
    # STEPS 11 + 12 + [12b] + 13/13D
    #
    # Shared background group: CollectHsMetrics pre (11), AlignmentSummary +
    # InsertSize (12), and optionally ErrorRateByReadPosition pre (12b).
    # All three read PRE_CONS_BAM read-only; write to separate QC files.
    #
    # Foreground:
    #   consensus mode -> step 13: fgbio GroupReadsByUmi
    #   dedup mode     -> step 13D: picard MarkDuplicates (UMI-aware)
    #
    # When --bg-qc:   11+12+(12b) background, fg step runs in parallel.
    # When no --bg-qc: 11, 12, (12b) sequential, then fg step.
    # --------------------------------------------------------------------------
    local need11=true need12=true need12b=false need13=true
    ckpt_done "$SAMPLE" "11_hs_metrics_pre" && need11=false || true
    ckpt_done "$SAMPLE" "12_aln_metrics"    && need12=false || true
    if [[ "$DO_ERROR_RATE" == true ]]; then
        need12b=true
        ckpt_done "$SAMPLE" "12b_error_rate_pre" && need12b=false || true
    fi
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        ckpt_done "$SAMPLE" "13_group_umi" && need13=false || true
    else
        ckpt_done "$SAMPLE" "13D_markdup"  && need13=false || true
    fi

    # Determine whether to use background overlap for metrics
    local use_bg_metrics=false
    if [[ "$DO_BG_QC" == true && "$need13" == true \
          && ( "$need11" == true || "$need12" == true \
               || ( "$DO_ERROR_RATE" == true && "$need12b" == true ) ) ]]; then
        use_bg_metrics=true
    fi

    if [[ "$use_bg_metrics" == true ]]; then
        # --- BG MODE ---
        local bg_steps_label="11+12"
        [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]] && bg_steps_label+=" +12b"
        local fg_step_label
        [[ "$PIPELINE_MODE" == "consensus" ]] && fg_step_label="13" || fg_step_label="13D"
        step "[${SAMPLE}] Steps ${bg_steps_label}+${fg_step_label} -- Metrics [bg] + ${PIPELINE_MODE^^} step [fg]"

        activate_tools picard
        local EBR_PICARD="$EBROOTPICARD"
        local bg1112_log="${TMP}/bg_metrics.log"

        # Start metrics background subshell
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
                load_r_module || true
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                    TMP_DIR="${TMP}" VERBOSITY=WARNING 2>&1 || \
                    printf "[WARN] InsertSizeMetrics non-fatal failure\n"
            fi
        ) >> "$bg1112_log" 2>&1 &
        _BG_PIDS+=($!); _BG_NAMES+=("Metrics 11+12"); _BG_LOGS+=("$bg1112_log")

        # Start ErrorRateByReadPosition pre background subshell (if enabled)
        if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
            ckpt_clear "$SAMPLE" "12b_error_rate_pre"
            local bg12b_log="${TMP}/bg_12b_errrate.log"
            local _errpre_args=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpre_args+=("--variants" "$_v"); done
            log "  -> ErrorRateByReadPosition pre [background]"
            ( set -euo pipefail
              module purge 2>/dev/null || true
              module load "$MOD_FGBIO"
              fgbio --tmp-dir="${TMP}" --log-level=Warning \
                  ErrorRateByReadPosition \
                  --input="${PRE_CONS_BAM}" \
                  --output="${QC}/${SAMPLE}.pre" \
                  --ref="${REFERENCE}" \
                  "${_errpre_args[@]}" \
                  --intervals="${TARGET_BED}"
            ) >> "$bg12b_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("ErrorRateByReadPosition pre"); _BG_LOGS+=("$bg12b_log")
        fi

        # --- Foreground step (mode-dependent) ---
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            # Step 13: GroupReadsByUmi
            ckpt_clear "$SAMPLE" "13_group_umi"
            activate_tools fgbio
            log "  -> GroupReadsByUmi (strategy=paired, min-map-q=${GROUP_MIN_MAPQ}, edits=${GROUP_EDITS})"
            run_tool "GroupReadsByUmi" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    GroupReadsByUmi \
                    --strategy=paired --input="${PRE_CONS_BAM}" \
                    --output="${GROUPED_BAM}" --raw-tag=RX \
                    --min-map-q="${GROUP_MIN_MAPQ}" --edits="${GROUP_EDITS}" \
                    --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
            check_output "$GROUPED_BAM" "grouped BAM"
        else
            # Step 13D: picard MarkDuplicates (UMI-aware, duplex)
            # BARCODE_TAG=RX: reads UMI from fgbio CopyUmiFromReadName RX tag
            # DUPLEX_UMI=true: treats UMI as duplex pair (handles '+' separator)
            ckpt_clear "$SAMPLE" "13D_markdup"
            activate_tools picard
            log "  -> MarkDuplicates (BARCODE_TAG=RX, DUPLEX_UMI=true)"
            run_tool "MarkDuplicates (UMI-aware)" \
                picard_common MarkDuplicates \
                    I="${PRE_CONS_BAM}" O="${DEDUP_BAM_TMP}" \
                    M="${QC}/${SAMPLE}.markdup_metrics.txt" \
                    BARCODE_TAG=RX DUPLEX_UMI=true CREATE_INDEX=true
            check_output "$DEDUP_BAM_TMP" "UMI-deduplicated BAM"
        fi

        # Wait for background metrics group, then mark checkpoints
        if bg_wait_all --nonfatal; then
            [[ "$need11" == true ]] && {
                check_output "${QC}/${SAMPLE}.hs_metrics_pre.txt" "pre HsMetrics"
                ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
            }
            [[ "$need12" == true ]] && ckpt_mark "$SAMPLE" "12_aln_metrics"
            if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
                check_output "${QC}/${SAMPLE}.pre.error_rate_by_read_position.txt" \
                             "ErrorRateByReadPosition pre"
                ckpt_mark "$SAMPLE" "12b_error_rate_pre"
            fi
            log "  [OK] Background metrics (steps 11+12${DO_ERROR_RATE:++12b}) done"
        else
            warn "[${SAMPLE}] Background metrics (steps 11+12) failed -- will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

        # Mark step 13 / 13D checkpoint
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            ckpt_mark "$SAMPLE" "13_group_umi"
        else
            # Finalise dedup BAM: move from TMP to output dir
            mv "${DEDUP_BAM_TMP}" "${FINAL_BAM}"
            # Picard CREATE_INDEX=true produces TMP/${SAMPLE}_markdup.bai
            local _dedup_idx="${TMP}/${SAMPLE}_markdup.bai"
            if [[ -f "$_dedup_idx" ]]; then
                mv "$_dedup_idx" "${FINAL_BAM%.bam}.bai"
            else
                activate_tools samtools
                run_tool "samtools index (dedup final)" samtools index "${FINAL_BAM}"
            fi
            check_output "$FINAL_BAM" "deduplicated final BAM"
            ckpt_mark "$SAMPLE" "13D_markdup"
            do_intermediate_cleanup "step 13D" "$PRE_CONS_BAM"
        fi

    else
        # --- SEQUENTIAL MODE ---
        # Step 11
        if [[ "$need11" == true ]]; then
            step "[${SAMPLE}] Step 11 -- picard CollectHsMetrics (pre)"
            ckpt_clear "$SAMPLE" "11_hs_metrics_pre"
            activate_tools picard
            run_tool "CollectHsMetrics (pre)" \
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

        # Step 12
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

        # Step 12b: ErrorRateByReadPosition pre (sequential)
        if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
            step "[${SAMPLE}] Step 12b -- fgbio ErrorRateByReadPosition (pre)"
            ckpt_clear "$SAMPLE" "12b_error_rate_pre"
            activate_tools fgbio
            local _errpre_args_seq=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpre_args_seq+=("--variants" "$_v"); done
            run_tool "ErrorRateByReadPosition pre" \
                fgbio --tmp-dir="${TMP}" --log-level=Warning \
                    ErrorRateByReadPosition \
                    --input="${PRE_CONS_BAM}" \
                    --output="${QC}/${SAMPLE}.pre" \
                    --ref="${REFERENCE}" \
                    "${_errpre_args_seq[@]}" \
                    --intervals="${TARGET_BED}"
            check_output "${QC}/${SAMPLE}.pre.error_rate_by_read_position.txt" \
                         "ErrorRateByReadPosition pre"
            ckpt_mark "$SAMPLE" "12b_error_rate_pre"
        elif [[ "$DO_ERROR_RATE" == true ]]; then
            log "[${SAMPLE}] Step 12b -- already done"
        fi

        # Step 13 (consensus) or 13D (dedup)
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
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
        else
            if [[ "$need13" == true ]]; then
                step "[${SAMPLE}] Step 13D -- picard MarkDuplicates (UMI-aware, duplex)"
                ckpt_clear "$SAMPLE" "13D_markdup"
                activate_tools picard
                run_tool "MarkDuplicates (UMI-aware)" \
                    picard_common MarkDuplicates \
                        I="${PRE_CONS_BAM}" O="${DEDUP_BAM_TMP}" \
                        M="${QC}/${SAMPLE}.markdup_metrics.txt" \
                        BARCODE_TAG=RX DUPLEX_UMI=true CREATE_INDEX=true
                check_output "$DEDUP_BAM_TMP" "UMI-deduplicated BAM"
                mv "${DEDUP_BAM_TMP}" "${FINAL_BAM}"
                local _dedup_idx2="${TMP}/${SAMPLE}_markdup.bai"
                if [[ -f "$_dedup_idx2" ]]; then
                    mv "$_dedup_idx2" "${FINAL_BAM%.bam}.bai"
                else
                    activate_tools samtools
                    run_tool "samtools index (dedup)" samtools index "${FINAL_BAM}"
                fi
                check_output "$FINAL_BAM" "deduplicated final BAM"
                ckpt_mark "$SAMPLE" "13D_markdup"
                do_intermediate_cleanup "step 13D" "$PRE_CONS_BAM"
            else log "[${SAMPLE}] Step 13D -- already done"; fi
        fi
    fi # end sequential/bg mode

    # ==========================================================================
    # CONSENSUS MODE ONLY: steps 14-18
    # ==========================================================================
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then

        # -----------------------------------------------------------------------
        # STEP 14 -- fgbio CallDuplexConsensusReads + picard SortSam (queryname)
        # -----------------------------------------------------------------------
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
            warn "[${SAMPLE}] Skipping steps 15-21. Tip: use --min-reads '1 1 1' for toy data."
            return 0
        fi
        log "[${SAMPLE}] Consensus reads to align: ${cons_count}"

        # -----------------------------------------------------------------------
        # STEP 15 -- picard SamToFastq (consensus)
        # -----------------------------------------------------------------------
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

        # -----------------------------------------------------------------------
        # STEP 16 -- bwa mem -Y -K (consensus) + samtools sort
        # -----------------------------------------------------------------------
        step "[${SAMPLE}] Step 16 -- bwa mem (consensus) + samtools sort"
        if ckpt_done "$SAMPLE" "16_align_consensus"; then log "Step 16 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "16_align_consensus"
            activate_tools bwa
            log "[${SAMPLE}] Aligning consensus (bwa mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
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

        # -----------------------------------------------------------------------
        # STEP 17 -- picard MergeBamAlignment (consensus)
        # -----------------------------------------------------------------------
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

        # -----------------------------------------------------------------------
        # STEP 18 -- picard AddOrReplaceReadGroups -> final consensus BAM
        # -----------------------------------------------------------------------
        step "[${SAMPLE}] Step 18 -- picard AddOrReplaceReadGroups -> ${FINAL_BAM}"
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
            check_output "$FINAL_BAM" "final consensus BAM"
            ckpt_mark "$SAMPLE" "18_read_groups"
            do_intermediate_cleanup "step 18" "$CONS_MERGED"
        fi

    fi # end consensus-only steps 14-18

    # ==========================================================================
    # STEPS 19 + 20 + [21] -- Post-final metrics [ALWAYS PARALLEL]
    #
    # CollectHsMetrics (19), samtools flagstat+idxstats (20), and optionally
    # ErrorRateByReadPosition post (21) all read FINAL_BAM read-only and write
    # to separate QC files. All launched as background jobs.
    # ==========================================================================
    local need19=true need20=true need21=false
    ckpt_done "$SAMPLE" "19_hs_metrics_post" && need19=false || true
    ckpt_done "$SAMPLE" "20_flagstat"         && need20=false || true
    if [[ "$DO_ERROR_RATE" == true ]]; then
        need21=true
        ckpt_done "$SAMPLE" "21_error_rate_post" && need21=false || true
    fi

    if [[ "$need19" == true || "$need20" == true || ( "$DO_ERROR_RATE" == true && "$need21" == true ) ]]; then
        step "[${SAMPLE}] Steps 19+20${DO_ERROR_RATE:++21} -- post-final metrics [parallel]"

        local bg19_log="${TMP}/bg_19_hsmet.log"
        local bg20f_log="${TMP}/bg_20_flagstat.log"
        local bg20i_log="${TMP}/bg_20_idxstats.log"
        local bg21_log="${TMP}/bg_21_errrate.log"

        # Step 19: CollectHsMetrics post
        if [[ "$need19" == true ]]; then
            ckpt_clear "$SAMPLE" "19_hs_metrics_post"
            activate_tools picard
            local EBR_PICARD2="$EBROOTPICARD"
            log "  -> CollectHsMetrics post [background]"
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

        # Step 20: flagstat + idxstats
        if [[ "$need20" == true ]]; then
            ckpt_clear "$SAMPLE" "20_flagstat"
            activate_tools samtools
            log "  -> samtools flagstat [background]"
            ( samtools flagstat "${FINAL_BAM}" > "${QC}/${SAMPLE}.flagstat.txt" ) \
                >> "$bg20f_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools flagstat"); _BG_LOGS+=("$bg20f_log")

            log "  -> samtools idxstats [background]"
            ( samtools idxstats "${FINAL_BAM}" > "${QC}/${SAMPLE}.idxstats.txt" ) \
                >> "$bg20i_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools idxstats"); _BG_LOGS+=("$bg20i_log")
        fi

        # Step 21: ErrorRateByReadPosition post
        if [[ "$DO_ERROR_RATE" == true && "$need21" == true ]]; then
            ckpt_clear "$SAMPLE" "21_error_rate_post"
            activate_tools fgbio
            local bg21_log="${TMP}/bg_21_errrate.log"
            local -a _errpost_args=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpost_args+=("--variants" "$_v"); done
            log "  -> ErrorRateByReadPosition post [background]"
            (
                fgbio --tmp-dir="${TMP}" --log-level=Warning \
                    ErrorRateByReadPosition \
                    --input="${FINAL_BAM}" \
                    --output="${QC}/${SAMPLE}.post" \
                    --ref="${REFERENCE}" \
                    "${_errpost_args[@]}" \
                    --intervals="${TARGET_BED}"
            ) >> "$bg21_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("ErrorRateByReadPosition post"); _BG_LOGS+=("$bg21_log")
        fi

        local step19_ok=true step20_ok=true step21_ok=true i
        for i in "${!_BG_PIDS[@]}"; do
            local pid="${_BG_PIDS[$i]}" name="${_BG_NAMES[$i]}" bg_log="${_BG_LOGS[$i]}"
            if wait "$pid"; then
                log "  [OK] ${name}"
            else
                warn "  ${name} FAILED (non-fatal)"
                case "$name" in
                    "CollectHsMetrics post") step19_ok=false ;;
                    "samtools flagstat"|"samtools idxstats") step20_ok=false ;;
                    "ErrorRateByReadPosition post") step21_ok=false ;;
                esac
            fi
            [[ -f "$bg_log" ]] && { cat "$bg_log" >> "${LOGFILE}"; rm -f "$bg_log"; }
        done
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

        if [[ "$step19_ok" == true && "$need19" == true ]]; then
            check_output "${QC}/${SAMPLE}.hs_metrics_post.txt" "post-consensus HsMetrics"
            ckpt_mark "$SAMPLE" "19_hs_metrics_post"
        fi
        if [[ "$step20_ok" == true && "$need20" == true ]]; then
            check_output "${QC}/${SAMPLE}.flagstat.txt" "samtools flagstat"
            check_output "${QC}/${SAMPLE}.idxstats.txt" "samtools idxstats"
            ckpt_mark "$SAMPLE" "20_flagstat"
        fi
        if [[ "$DO_ERROR_RATE" == true && "$step21_ok" == true && "$need21" == true ]]; then
            check_output "${QC}/${SAMPLE}.post.error_rate_by_read_position.txt" \
                         "ErrorRateByReadPosition post"
            ckpt_mark "$SAMPLE" "21_error_rate_post"
        fi
    else
        log "[${SAMPLE}] Steps 19+20${DO_ERROR_RATE:++21} -- already done"
    fi

    if [[ "$DO_CLEANUP" == true ]]; then
        log "[${SAMPLE}] Removing entire tmp directory: ${TMP}"
        rm -rf "${TMP}"
    fi

    step "[${SAMPLE}] COMPLETE -- ${FINAL_BAM}"
}

# ============================================================================
# MAIN
# ============================================================================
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
    log "  Pipeline mode          : ${PIPELINE_MODE}"
    log "  Error rate             : ${DO_ERROR_RATE}"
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
    generate_flowchart

    mapfile -t SAMPLES < <(
        tr -d '\r' < "$SAMPLE_SHEET" \
        | grep -v '^[[:space:]]*$' \
        | grep -v '^[[:space:]]*#'
    )
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples found in ${SAMPLE_SHEET}"
    log "Samples to process (${#SAMPLES[@]}), parallel limit: ${PARALLEL_SAMPLES}"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    # -- Parallel sample execution -------------------------------------------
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
                new_pids+=("$pid")
                new_names+=("$name")
                new_logs+=("$slog")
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

    # -- MultiQC -------------------------------------------------------------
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
    log "Final BAMs: ${OUTPUT_DIR}/*.consensus.bam or ${OUTPUT_DIR}/*.dedup.bam"
    log "MultiQC   : ${OUTPUT_DIR}/qc/multiqc_report.html"
    log "Log       : ${LOGFILE}"

    if [[ ${#FAILED_SAMPLES[@]} -gt 0 ]]; then
        error "FAILED samples (${#FAILED_SAMPLES[@]}): ${FAILED_SAMPLES[*]}"
        exit 1
    fi
    log "All ${#SAMPLES[@]} sample(s) completed successfully."
}

main "$@"
