#!/usr/bin/env bash
# ==============================================================================
# twist_umi_consensus_preprocess.sh                                    v1.3.0
#
# FASTQ (demultiplexed, PE150) -> duplex-consensus BAM preprocessing pipeline
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
#
# KEY ASSUMPTION -- UMI LOCATION:
#   bcl2fastq/DRAGEN has already extracted the 5 bp Twist UMI from the read
#   sequence and placed it as the last colon-delimited field of the read name
#   (e.g. @instrument:...:ATCTC+CGTGT). fgbio CopyUmiFromReadName is used.
#
# PIPELINE STEPS (per sample):
#   01  Merge FASTQ lanes
#   02  FastQC (raw)
#   03  Cutadapt -- adapter trimming
#   04  FastQC (trimmed)
#   05  picard FastqToSam          -> unaligned BAM
#   06  fgbio CopyUmiFromReadName  -> RX tag
#   07  picard SamToFastq          -> R1 + R2 FASTQ (non-interleaved)
#   08  bwa mem -Y -K + samtools sort -> aligned BAM
#   09  picard MergeBamAlignment   -> merged BAM
#   10  GATK BQSR  [optional]
#   11  picard CollectHsMetrics (pre-consensus)
#   12  picard CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics
#   13  fgbio GroupReadsByUmi
#   14  fgbio CallDuplexConsensusReads
#       [guard: if 0 consensus reads emitted, skip 15-20 with warning]
#   15  picard SamToFastq          -> consensus R1 + R2 FASTQ
#   16  bwa mem -Y -K + samtools sort -> aligned consensus BAM
#   17  picard MergeBamAlignment   (consensus)
#   18  picard AddOrReplaceReadGroups -> final BAM
#   19  picard CollectHsMetrics (post-consensus)
#   20  samtools flagstat + idxstats
#   21  MultiQC
#
# USAGE:
#   bash   twist_umi_consensus_preprocess.sh [OPTIONS]
#   sbatch twist_umi_consensus_preprocess.sh [OPTIONS]
# ==============================================================================
# SBATCH directives (uncomment/adjust for batch submission):
#SBATCH --job-name=twist_umi_preprocess
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

# -- Script identity ------------------------------------------------------------
readonly SCRIPT_VERSION="1.3.0"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"

# -- Compute defaults -----------------------------------------------------------
THREADS="${SLURM_CPUS_PER_TASK:-8}"
SORT_THREADS=4
JAVA_MEM="8g"

# bwa -K: chunk size in base pairs.
# Default in bwa 0.7.17 is 10,000,000 (10 Mbp). At that chunk size, bwa
# occasionally writes a truncated SAM auxiliary field at batch boundaries,
# causing htslib to raise "[E::aux_parse] Incomplete aux field" and samtools
# to abort. Setting -K 100000000 (100 Mbp) avoids those batch boundaries and
# is the GATK best-practices recommendation for bwa 0.7.17.
BWA_CHUNK=100000000

# -- Module versions ------------------------------------------------------------
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"   # lowercase 'multiqc'
MOD_R="R/4.4.2-foss-2022a-bare"                # optional; for InsertSizeMetrics PDF
BASE_MODULES=""

# -- Adapter sequences ----------------------------------------------------------
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# -- Twist-recommended pipeline parameters -------------------------------------
# MIN_READS is stored as a space-separated string.
# It is split into an array with explicit IFS=' ' in step 14 to bypass the
# global IFS=$'\n\t' that would otherwise prevent word-splitting.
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

# ==============================================================================
# LOGGING
#   Pipeline messages  -> screen AND log file (via tee)
#   Tool stdout/stderr -> log file ONLY        (via run_tool / redirects)
# ==============================================================================
_ts()   { date '+%H:%M:%S'; }
log()   { printf "[%s INFO ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
warn()  { printf "[%s WARN ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
error() { printf "[%s ERROR]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
step()  { printf "\n======  %s  ======\n" "$*"     | tee -a "${LOGFILE:-/dev/null}"; }
die()   { error "$*"; exit 1; }

# run_tool LABEL CMD [ARGS...]
#   Runs CMD with all stdout/stderr sent to the log file only.
#   On failure: prints an error on screen and returns non-zero.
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
#   Dies if FILE is absent or empty.
#   Guards against tools that exit 0 despite writing nothing.
check_output() {
    local file="$1" label="${2:-output file}"
    if [[ ! -f "$file" || ! -s "$file" ]]; then
        die "Expected ${label} not found or empty: ${file}"
    fi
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
  --threads     INT   CPU threads  [default: \$SLURM_CPUS_PER_TASK or 8]
  --java-mem    STR   Java heap size  [default: ${JAVA_MEM}]
  --min-reads   STR   CallDuplexConsensusReads min-reads  [default: "${MIN_READS}"]
  --bwa-chunk   INT   bwa -K chunk size in bp  [default: ${BWA_CHUNK}]
  --cleanup           Remove per-sample tmp files on success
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

EOF
}

# ==============================================================================
# ARGUMENT PARSING
# ==============================================================================
parse_args() {
    [[ $# -eq 0 ]] && { usage; exit 0; }
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --input-dir)      INPUT_DIR="$2";           shift 2 ;;
            --output-dir)     OUTPUT_DIR="$2";          shift 2 ;;
            --sample-sheet)   SAMPLE_SHEET="$2";        shift 2 ;;
            --reference)      REFERENCE="$2";           shift 2 ;;
            --target-bed)     TARGET_BED="$2";          shift 2 ;;
            --bait-bed)       BAIT_BED="$2";            shift 2 ;;
            --known-sites)    KNOWN_SITES_LIST+=("$2"); shift 2 ;;
            --threads)        THREADS="$2";             shift 2 ;;
            --java-mem)       JAVA_MEM="$2";            shift 2 ;;
            --min-reads)      MIN_READS="$2";           shift 2 ;;
            --bwa-chunk)      BWA_CHUNK="$2";           shift 2 ;;
            --cleanup)        DO_CLEANUP=true;          shift   ;;
            --force)          FORCE=true;               shift   ;;
            --base-modules)   BASE_MODULES="$2";        shift 2 ;;
            --mod-bwa)        MOD_BWA="$2";             shift 2 ;;
            --mod-samtools)   MOD_SAMTOOLS="$2";        shift 2 ;;
            --mod-fastqc)     MOD_FASTQC="$2";         shift 2 ;;
            --mod-cutadapt)   MOD_CUTADAPT="$2";       shift 2 ;;
            --mod-picard)     MOD_PICARD="$2";          shift 2 ;;
            --mod-fgbio)      MOD_FGBIO="$2";          shift 2 ;;
            --mod-gatk)       MOD_GATK="$2";           shift 2 ;;
            --mod-multiqc)    MOD_MULTIQC="$2";        shift 2 ;;
            --mod-r)          MOD_R="$2";              shift 2 ;;
            --help|-h)        usage; exit 0 ;;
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

    # Sequence dictionary
    if   [[ -f "${REFERENCE%.fa}.dict"    ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict" ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"        ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else
        die "Picard sequence dictionary not found for ${REFERENCE}
       Run: java -jar picard.jar CreateSequenceDictionary R=${REFERENCE}"
    fi

    # BWA index
    local bwt_found=false
    for _bwt in "${REFERENCE}.bwt" "${REFERENCE%.fa}.bwt" "${REFERENCE%.fasta}.bwt"; do
        [[ -f "$_bwt" ]] && { bwt_found=true; break; }
    done
    [[ "$bwt_found" == true ]] || die "BWA index (.bwt) not found. Run: bwa index ${REFERENCE}"

    # Known-sites VCFs
    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "Known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] \
            || die "VCF index not found: ${vcf}.tbi"
    done
    [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] && DO_BQSR=true

    # Bait BED
    if [[ -n "$BAIT_BED" ]]; then
        [[ -f "$BAIT_BED" ]] || die "Bait BED not found: ${BAIT_BED}"
    else
        warn "No --bait-bed provided; using target BED as bait proxy for CollectHsMetrics"
        BAIT_BED="$TARGET_BED"
    fi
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
                source "$_init"
                found=true; break
            fi
        done
        $found || die "LMOD init script not found."
    fi
    log "Module system ready"
}

# activate_tools TOOLSET
#
# Loads a named group of modules after purging the current environment.
# All module output is redirected to the log file.
#
# CRITICAL: LMOD silently resets 'set -e' / 'set -o pipefail' via eval.
# We always restore these options at the end of this function.
activate_tools() {
    local toolset="$1"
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
    # Restore shell options -- LMOD may have reset them during module loading.
    set -euo pipefail
}

# load_r_module
#   Loads R on top of the current environment (no purge).
#   Returns 0 on success, 1 if MOD_R is empty or load fails.
load_r_module() {
    [[ -z "$MOD_R" ]] && return 1
    { module load "$MOD_R"; } >> "${LOGFILE:-/dev/null}" 2>&1 || {
        warn "Could not load R module '${MOD_R}'; PDF histogram will be skipped"
        set -euo pipefail; return 1
    }
    set -euo pipefail; return 0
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
        if activate_tools "$toolset"; then
            log "  [OK] ${toolset}"
        else
            warn "  [FAIL] ${toolset} -- module load failed"
            (( failed++ )) || true
        fi
    done

    if [[ -n "$MOD_R" ]]; then
        activate_tools picard
        if load_r_module; then log "  [OK] R"
        else warn "  [WARN] R module not available; InsertSizeMetrics PDF skipped"; fi
    fi

    { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail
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
# INTERVAL LIST PREPARATION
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
    mapfile -t R1_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R1\.fastq\.gz$' | sort
    )
    mapfile -t R2_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" | grep -E '_R2\.fastq\.gz$' | sort
    )
    [[ ${#R1_FILES[@]} -gt 0 ]] \
        || die "[${sample}] No R1 FASTQ files found matching *_${sample}_*_R1.fastq.gz in ${INPUT_DIR}"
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
    local TMP="${OUTPUT_DIR}/tmp/${SAMPLE}"
    local QC="${OUTPUT_DIR}/qc/${SAMPLE}"
    local FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.final.bam"

    mkdir -p "$TMP" "$QC"
    step "SAMPLE: ${SAMPLE}"

    # -- File paths -------------------------------------------------------------
    # All FASTQ and BAM files are prefixed with the sample name so that
    # MultiQC can distinguish them across samples in combined reports.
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
    local CONS_R1="${TMP}/${SAMPLE}_consensus_R1.fastq.gz"
    local CONS_R2="${TMP}/${SAMPLE}_consensus_R2.fastq.gz"
    local CONS_ALIGNED="${TMP}/${SAMPLE}_consensus_aligned.bam"
    local CONS_MERGED="${TMP}/${SAMPLE}_consensus_merged.bam"

    # --------------------------------------------------------------------------
    # STEP 01 -- Merge FASTQ lanes
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 01 -- Merge FASTQ lanes"
    if ckpt_done "$SAMPLE" "01_merge_fastqs"; then
        log "Step 01 already done, skipping"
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
    # STEP 02 -- FastQC (raw)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 02 -- FastQC (raw)"
    if ckpt_done "$SAMPLE" "02_fastqc_raw"; then log "Step 02 already done, skipping"
    else
        activate_tools fastqc
        run_tool "FastQC (raw)" \
            fastqc --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"
        ckpt_mark "$SAMPLE" "02_fastqc_raw"
    fi

    # --------------------------------------------------------------------------
    # STEP 03 -- Cutadapt
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 03 -- Cutadapt"
    if ckpt_done "$SAMPLE" "03_cutadapt"; then log "Step 03 already done, skipping"
    else
        activate_tools cutadapt
        log "  R1 adapter : ${ADAPTER_R1}"
        log "  R2 adapter : ${ADAPTER_R2}"
        log "  Quality cutoff: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}"
        run_tool "cutadapt" \
            cutadapt \
                -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
                --quality-cutoff "${CUTADAPT_QUALITY}" \
                --minimum-length "${CUTADAPT_MIN_LENGTH}" \
                --cores          "${THREADS}" \
                --json           "${QC}/${SAMPLE}.cutadapt.json" \
                -o "${TRIMMED_R1}" -p "${TRIMMED_R2}" \
                "${MERGED_R1}"    "${MERGED_R2}"
        check_output "$TRIMMED_R1" "trimmed R1"
        ckpt_mark "$SAMPLE" "03_cutadapt"
    fi

    # --------------------------------------------------------------------------
    # STEP 04 -- FastQC (trimmed)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 04 -- FastQC (trimmed)"
    if ckpt_done "$SAMPLE" "04_fastqc_trimmed"; then log "Step 04 already done, skipping"
    else
        activate_tools fastqc
        run_tool "FastQC (trimmed)" \
            fastqc --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"
        ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
    fi

    # --------------------------------------------------------------------------
    # STEP 05 -- picard FastqToSam -> unaligned BAM
    #
    # READ_GROUP_NAME="${SAMPLE}" ensures the @RG ID in the unaligned BAM
    # matches the RG tag that bwa writes in the aligned BAM. Without this,
    # MergeBamAlignment retains the unaligned BAM's @RG header (which would
    # default to "A") while the aligned reads carry RG:Z:SAMPLE, causing
    # READ_GROUP_NOT_FOUND errors in downstream picard tools.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 05 -- picard FastqToSam"
    if ckpt_done "$SAMPLE" "05_fastq_to_ubam"; then log "Step 05 already done, skipping"
    else
        activate_tools picard
        run_tool "FastqToSam" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" FastqToSam \
                F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" \
                O="${UBAM}" \
                SM="${SAMPLE}" \
                LB="lib_${SAMPLE}" \
                PU="unit_${SAMPLE}" \
                PL=ILLUMINA \
                READ_GROUP_NAME="${SAMPLE}" \
                SORT_ORDER=queryname \
                TMP_DIR="${TMP}"
        check_output "$UBAM" "unaligned BAM"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"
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
                CopyUmiFromReadName \
                --input="${UBAM}" --output="${UBAM_UMI}"
        check_output "$UBAM_UMI" "UMI-tagged unaligned BAM"

        activate_tools samtools
        local first_rx
        first_rx=$(samtools view "${UBAM_UMI}" | head -1 | grep -o 'RX:Z:[^[:space:]]*' || true)
        if [[ -z "$first_rx" ]]; then
            die "[${SAMPLE}] No RX tags found. Check that read names end with ':UMI1+UMI2'."
        fi
        log "[${SAMPLE}] RX tag verified: ${first_rx}"
        ckpt_mark "$SAMPLE" "06_copy_umi"
    fi

    # --------------------------------------------------------------------------
    # STEP 07 -- picard SamToFastq -> R1 + R2 (non-interleaved)
    # Non-interleaved is used to avoid the bwa -p interleaved-parser CIGAR bug.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 07 -- picard SamToFastq (R1 + R2)"
    if ckpt_done "$SAMPLE" "07_ubam_to_fastq"; then log "Step 07 already done, skipping"
    else
        activate_tools picard
        run_tool "SamToFastq" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
                I="${UBAM_UMI}" \
                F="${ALIGN_R1}" F2="${ALIGN_R2}" \
                INCLUDE_NON_PF_READS=true \
                TMP_DIR="${TMP}"
        check_output "$ALIGN_R1" "R1 FASTQ for alignment"
        ckpt_mark "$SAMPLE" "07_ubam_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 08 -- bwa mem -Y -K + samtools sort
    #
    # -Y  : soft-clip supplementary alignments (required for MergeBamAlignment)
    # -K ${BWA_CHUNK}: process reads in larger base-pair batches.
    #
    #   Root cause of "[E::aux_parse] Incomplete aux field":
    #   bwa 0.7.17 occasionally writes a truncated SAM auxiliary field when
    #   transitioning between internal processing batches (default 10 Mbp).
    #   htslib raises the [E::aux_parse] error and samtools sort aborts.
    #   Setting -K 100000000 (100 Mbp) extends the batch boundary past the
    #   typical position of the corrupt record and eliminates the error.
    #   This is the GATK best-practices recommendation for bwa 0.7.17.
    #
    # No -p: standard paired mode (not interleaved) avoids a separate bwa
    #   parser bug that causes zero-CIGAR records.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 08 -- bwa mem + samtools sort"
    if ckpt_done "$SAMPLE" "08_align"; then log "Step 08 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "08_align"
        activate_tools bwa
        local rg="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib_${SAMPLE}\tPL:ILLUMINA\tPU:unit_${SAMPLE}"
        log "[${SAMPLE}] Aligning (bwa mem -Y -K ${BWA_CHUNK} -t ${THREADS})..."
        bwa mem \
            -Y \
            -K "${BWA_CHUNK}" \
            -t "${THREADS}" \
            -R "${rg}" \
            "${REFERENCE}" \
            "${ALIGN_R1}" \
            "${ALIGN_R2}" \
            2>> "${LOGFILE}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -T "${TMP}/samtools_sort" \
            -o "${ALIGNED_BAM}" \
            - \
            2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem | samtools sort failed -- see log: ${LOGFILE}"
        check_output "$ALIGNED_BAM" "aligned BAM"
        run_tool "samtools index (aligned)" samtools index "${ALIGNED_BAM}"
        ckpt_mark "$SAMPLE" "08_align"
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
        fi
    else
        log "[${SAMPLE}] Step 10 -- BQSR skipped (no --known-sites provided)"
        PRE_CONS_BAM="$MERGED_BAM"
    fi

    # --------------------------------------------------------------------------
    # STEP 11 -- picard CollectHsMetrics (pre-consensus)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 11 -- picard CollectHsMetrics (pre-consensus)"
    if ckpt_done "$SAMPLE" "11_hs_metrics_pre"; then log "Step 11 already done, skipping"
    else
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
                VALIDATION_STRINGENCY=SILENT \
                TMP_DIR="${TMP}"
        check_output "${QC}/${SAMPLE}.hs_metrics_pre.txt" "pre-consensus HsMetrics"
        ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
    fi

    # --------------------------------------------------------------------------
    # STEP 12 -- picard CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 12 -- picard AlignmentSummary + InsertSize metrics"
    if ckpt_done "$SAMPLE" "12_aln_metrics"; then log "Step 12 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "12_aln_metrics"
        activate_tools picard
        run_tool "CollectAlignmentSummaryMetrics" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
                CollectAlignmentSummaryMetrics \
                I="${PRE_CONS_BAM}" \
                O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
                R="${REFERENCE}" \
                VALIDATION_STRINGENCY=LENIENT \
                TMP_DIR="${TMP}"
        check_output "${QC}/${SAMPLE}.alignment_summary_metrics.txt" "AlignmentSummaryMetrics"

        local r_available=false
        load_r_module && r_available=true

        log "  -> CollectInsertSizeMetrics (R available: ${r_available})"
        if java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
                CollectInsertSizeMetrics \
                I="${PRE_CONS_BAM}" \
                O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
                H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
                TMP_DIR="${TMP}" \
                >> "${LOGFILE}" 2>&1; then
            log "  [OK] CollectInsertSizeMetrics"
        else
            warn "[${SAMPLE}] CollectInsertSizeMetrics non-zero exit (R unavailable or too few reads). Metrics .txt may still be present."
        fi
        ckpt_mark "$SAMPLE" "12_aln_metrics"
    fi

    # --------------------------------------------------------------------------
    # STEP 13 -- fgbio GroupReadsByUmi (paired strategy)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 13 -- fgbio GroupReadsByUmi"
    if ckpt_done "$SAMPLE" "13_group_umi"; then log "Step 13 already done, skipping"
    else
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
    fi

    # --------------------------------------------------------------------------
    # STEP 14 -- fgbio CallDuplexConsensusReads
    #
    # MIN_READS word-split fix: IFS=$'\n\t' (global) prevents space-splitting.
    # We split the string with explicit IFS=' ' and build a --min-reads array.
    # Each value gets its own --min-reads flag (fgbio expects repeated flags).
    #
    # EMPTY CONSENSUS GUARD:
    # With --min-reads 2 1 1, a duplex consensus requires reads from BOTH
    # strands of the same molecule. This never happens with toy/downsampled
    # datasets (too few reads ? no AB+BA pairs). fgbio exits 0 but writes an
    # empty BAM. Without this guard, the empty BAM causes a cascade of empty
    # FASTQ ? [gzclose] buffer error in bwa ? sample failure.
    # We detect 0 consensus reads and skip steps 15-20 with a warning.
    # The sample is still recorded as having completed (with warning).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 14 -- fgbio CallDuplexConsensusReads"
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

        log "  min-reads: ${MIN_READS}  |  error-rate-pre: ${ERROR_RATE_PRE_UMI}  |  error-rate-post: ${ERROR_RATE_POST_UMI}"
        run_tool "CallDuplexConsensusReads" \
            fgbio --tmp-dir="${TMP}" --compression=1 \
                CallDuplexConsensusReads \
                --input="${GROUPED_BAM}" \
                --output="${CONS_UBAM}" \
                --error-rate-pre-umi="${ERROR_RATE_PRE_UMI}" \
                --error-rate-post-umi="${ERROR_RATE_POST_UMI}" \
                --min-input-base-quality="${MIN_BASE_QUALITY}" \
                "${min_reads_args[@]}"
        check_output "$CONS_UBAM" "consensus unaligned BAM"
        ckpt_mark "$SAMPLE" "14_call_consensus"
    fi

    # EMPTY CONSENSUS GUARD: count records in the consensus BAM.
    activate_tools samtools
    local cons_read_count
    cons_read_count=$(samtools view -c "${CONS_UBAM}" 2>>"${LOGFILE}" || echo "0")
    if [[ "$cons_read_count" -eq 0 ]]; then
        warn "[${SAMPLE}] CallDuplexConsensusReads produced 0 consensus reads."
        warn "[${SAMPLE}] This is expected for datasets with very low depth"
        warn "[${SAMPLE}] (duplex consensus requires reads from BOTH strands of the same molecule)."
        warn "[${SAMPLE}] Skipping steps 15-20. No final BAM will be produced for this sample."
        warn "[${SAMPLE}] Re-run with real data or reduce --min-reads (e.g. '1 1 1') to test on small datasets."
        return 0   # not a pipeline failure
    fi
    log "[${SAMPLE}] Consensus reads to align: ${cons_read_count}"

    # --------------------------------------------------------------------------
    # STEP 15 -- picard SamToFastq (consensus, R1 + R2)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 15 -- picard SamToFastq (consensus R1 + R2)"
    if ckpt_done "$SAMPLE" "15_consensus_to_fastq"; then log "Step 15 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "15_consensus_to_fastq"
        activate_tools picard
        run_tool "SamToFastq (consensus)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
                I="${CONS_UBAM}" \
                F="${CONS_R1}" F2="${CONS_R2}" \
                INCLUDE_NON_PF_READS=true \
                TMP_DIR="${TMP}"
        check_output "$CONS_R1" "consensus R1 FASTQ"
        ckpt_mark "$SAMPLE" "15_consensus_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 16 -- bwa mem -Y -K (consensus) + samtools sort
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 16 -- bwa mem (consensus) + samtools sort"
    if ckpt_done "$SAMPLE" "16_align_consensus"; then log "Step 16 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "16_align_consensus"
        activate_tools bwa
        log "[${SAMPLE}] Aligning consensus reads (bwa mem -Y -K ${BWA_CHUNK} -t ${THREADS})..."
        bwa mem \
            -Y \
            -K "${BWA_CHUNK}" \
            -t "${THREADS}" \
            "${REFERENCE}" \
            "${CONS_R1}" \
            "${CONS_R2}" \
            2>> "${LOGFILE}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -T "${TMP}/samtools_sort_cons" \
            -o "${CONS_ALIGNED}" \
            - \
            2>> "${LOGFILE}" \
        || die "[${SAMPLE}] bwa mem (consensus) | samtools sort failed -- see log: ${LOGFILE}"
        check_output "$CONS_ALIGNED" "consensus aligned BAM"
        run_tool "samtools index (consensus aligned)" samtools index "${CONS_ALIGNED}"
        ckpt_mark "$SAMPLE" "16_align_consensus"
    fi

    # --------------------------------------------------------------------------
    # STEP 17 -- picard MergeBamAlignment (consensus)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 17 -- picard MergeBamAlignment (consensus)"
    if ckpt_done "$SAMPLE" "17_merge_consensus"; then log "Step 17 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "17_merge_consensus"
        activate_tools picard
        run_tool "MergeBamAlignment (consensus)" \
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MergeBamAlignment \
                VALIDATION_STRINGENCY=SILENT \
                UNMAPPED="${CONS_UBAM}" ALIGNED="${CONS_ALIGNED}" \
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
            java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" AddOrReplaceReadGroups \
                I="${CONS_MERGED}" O="${FINAL_BAM}" \
                RGID="${SAMPLE}" RGLB="lib_${SAMPLE}" \
                RGPL=ILLUMINA RGSM="${SAMPLE}" RGPU=NA \
                CREATE_INDEX=true \
                TMP_DIR="${TMP}"
        check_output "$FINAL_BAM" "final BAM"
        ckpt_mark "$SAMPLE" "18_read_groups"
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
                VALIDATION_STRINGENCY=SILENT \
                TMP_DIR="${TMP}"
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
        log "[${SAMPLE}] Removing intermediate tmp files: ${TMP}"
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
    log "  Input dir      : ${INPUT_DIR}"
    log "  Output dir     : ${OUTPUT_DIR}"
    log "  Sample sheet   : ${SAMPLE_SHEET}"
    log "  Reference      : ${REFERENCE}"
    log "  Target BED     : ${TARGET_BED}"
    log "  Bait BED       : ${BAIT_BED:-[same as target]}"
    log "  Threads        : ${THREADS}"
    log "  Java heap      : ${JAVA_MEM}"
    log "  BQSR           : ${DO_BQSR}$(  [[ "$DO_BQSR" == true ]] && printf " (%d VCF(s))" "${#KNOWN_SITES_LIST[@]}" )"
    log "  Min reads      : ${MIN_READS}  (duplex / strand1 / strand2)"
    log "  bwa -K         : ${BWA_CHUNK}"
    log "  Cleanup tmp    : ${DO_CLEANUP}"
    log "  Force re-run   : ${FORCE}"
    log "  Module BWA     : ${MOD_BWA}"
    log "  Module SAMtools: ${MOD_SAMTOOLS}"
    log "  Module FastQC  : ${MOD_FASTQC}"
    log "  Module cutadapt: ${MOD_CUTADAPT}"
    log "  Module picard  : ${MOD_PICARD}"
    log "  Module fgbio   : ${MOD_FGBIO}"
    log "  Module GATK    : ${MOD_GATK}"
    log "  Module MultiQC : ${MOD_MULTIQC}"
    log "  Module R       : ${MOD_R:-[not configured]}"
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
    log "Samples to process (${#SAMPLES[@]}):"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    # Process each sample in an isolated subshell so a failure in one sample
    # does not abort the remaining samples.
    # Future parallelisation:
    #   printf '%s\n' "${SAMPLES[@]}" | xargs -P "${PARALLEL:-1}" -I{} bash -c 'process_sample "$@"' _ {}
    local -a FAILED_SAMPLES=()
    for SAMPLE in "${SAMPLES[@]}"; do
        if ( set -euo pipefail; process_sample "$SAMPLE" ); then
            log "[OK] Sample ${SAMPLE} -- SUCCESS"
        else
            error "[FAIL] Sample ${SAMPLE} -- FAILED  (continuing with remaining samples)"
            FAILED_SAMPLES+=("$SAMPLE")
        fi
    done

    # -- MultiQC ----------------------------------------------------------------
    step "MultiQC -- aggregating QC reports"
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
