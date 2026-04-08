#!/usr/bin/env bash
# ==============================================================================
# twist_umi_consensus_preprocess.sh                                    v1.0.0
#
# FASTQ (demultiplexed, PE150) ? duplex-consensus BAM preprocessing pipeline
#
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
#   "Processing Sequencing Data Utilizing Twist UMI Adapter System"
#
# KEY ASSUMPTION — UMI LOCATION (verified from input FASTQ headers):
#   bcl2fastq/DRAGEN has already extracted the 5 bp Twist UMI from the
#   read sequence and embedded it in the FASTQ read name as the last
#   colon-delimited field (e.g. @instrument:...:tile:x:y:ATCTC+CGTGT).
#   Because the first bases of R1/R2 do NOT match the header UMI,
#   fgbio CopyUmiFromReadName is used instead of ExtractUmisFromBam.
#   Using ExtractUmisFromBam with read-structure 5M2S+T on this data
#   would incorrectly treat the first 5 template bases as UMI.
#
# PIPELINE STEPS (per sample):
#   01  Merge FASTQ lanes (cat for multi-lane; symlink for single lane)
#   02  FastQC (raw)
#   03  Cutadapt  ? adapter trimming (xGen / TruSeq sequences)
#   04  FastQC (trimmed)
#   05  picard FastqToSam       ? unaligned BAM
#   06  fgbio CopyUmiFromReadName ? RX tag from read-name UMI field
#   07  picard SamToFastq       ? interleaved FASTQ
#   08  bwa mem -p + samtools sort ? aligned BAM
#   09  picard MergeBamAlignment ? merged BAM (aligned + UMI tags)
#   10  GATK BQSR  [optional; enabled when --known-sites is supplied]
#   11  picard CollectHsMetrics (pre-consensus)
#   12  picard CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics
#   13  fgbio GroupReadsByUmi   (paired strategy, raw-tag RX)
#   14  fgbio CallDuplexConsensusReads
#   15  picard SamToFastq       ? consensus interleaved FASTQ
#   16  bwa mem -p + samtools sort ? aligned consensus BAM
#   17  picard MergeBamAlignment (consensus; retains duplex BAM tags)
#   18  picard AddOrReplaceReadGroups ? final BAM
#   19  picard CollectHsMetrics (post-consensus)
#   20  samtools flagstat + idxstats
#   21  MultiQC (runs after all samples complete)
#
# MODULES (selected for GCCcore-11.3.0 / Java compatibility):
#   BWA/0.7.17-GCCcore-11.3.0, SAMtools/1.17-GCCcore-11.3.0,
#   FastQC/0.12.1-Java-11-LTS, cutadapt/4.2-GCCcore-11.3.0,
#   picard/2.27.5-Java-15, fgbio/2.2.1-Java-8,
#   GATK/4.3.0.0-GCCcore-11.3.0-Java-11, multiqc/1.22.3-GCCcore-11.3.0
#   Java conflicts between tools are handled by purging before each group.
#
# USAGE:
#   bash   twist_umi_consensus_preprocess.sh [OPTIONS]
#   sbatch twist_umi_consensus_preprocess.sh [OPTIONS]
#
# EXAMPLE:
#   bash twist_umi_consensus_preprocess.sh \
#     --input-dir  /path/to/fastqs \
#     --output-dir /path/to/output \
#     --sample-sheet samples.txt \
#     --reference  /ref/hg38.fa \
#     --target-bed panel.bed \
#     --known-sites /ref/dbsnp_146.hg38.vcf.gz \
#     --known-sites /ref/Mills_1000G.hg38.vcf.gz \
#     --threads 12
# ==============================================================================
# SBATCH directives (uncomment and adjust when submitting as batch job):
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
readonly SCRIPT_VERSION="1.0.0"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"

# -- Compute defaults (respect SLURM environment if present) -------------------
THREADS="${SLURM_CPUS_PER_TASK:-8}"
SORT_THREADS=4
JAVA_MEM="8g"

# -- Module versions ------------------------------------------------------------
# Java conflicts: picard=Java-15, fgbio=Java-8, GATK=Java-11.
# Tools are loaded in isolated groups (module purge before each group).
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"
BASE_MODULES=""   # mandatory cluster base modules (e.g. "StdEnv/2020"); leave empty if none

# -- Adapter sequences ----------------------------------------------------------
# Illumina TruSeq / xGen Dual Index UMI adapters (from Twist/IDT documentation)
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# -- Twist-recommended pipeline parameters ------------------------------------
MIN_READS="2 1 1"          # duplex / strand-1 / strand-2 minimum reads
ERROR_RATE_PRE_UMI=45      # Twist default
ERROR_RATE_POST_UMI=30     # Twist default
MIN_BASE_QUALITY=30        # Twist default
GROUP_MIN_MAPQ=10          # Twist default
GROUP_EDITS=1              # Twist default

# -- Cutadapt defaults ----------------------------------------------------------
CUTADAPT_MIN_LENGTH=36
CUTADAPT_QUALITY=20

# -- Feature flags --------------------------------------------------------------
DO_BQSR=false
DO_CLEANUP=false
FORCE=false

# -- Required arguments (filled by parse_args) ---------------------------------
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

# -- Colours (disabled when not a TTY or in batch) -----------------------------
if [[ -t 1 && "${TERM:-dumb}" != "dumb" ]]; then
    RED='\033[0;31m'   GREEN='\033[0;32m'   YELLOW='\033[1;33m'
    CYAN='\033[0;36m'  BOLD='\033[1m'        RESET='\033[0m'
else
    RED=''  GREEN=''  YELLOW=''  CYAN=''  BOLD=''  RESET=''
fi

# ==============================================================================
# LOGGING
# ==============================================================================
_ts()   { date '+%H:%M:%S'; }
log()   { printf "${GREEN}[%s INFO ]${RESET}  %s\n"   "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
warn()  { printf "${YELLOW}[%s WARN ]${RESET}  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
error() { printf "${RED}[%s ERROR]${RESET}  %s\n"    "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
step()  { printf "\n${CYAN}${BOLD}??????  %s  ??????${RESET}\n" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
die()   { error "$*"; exit 1; }

# ==============================================================================
# USAGE
# ==============================================================================
usage() {
cat <<EOF
${BOLD}USAGE${RESET}
  bash   ${SCRIPT_NAME} [OPTIONS]
  sbatch ${SCRIPT_NAME} [OPTIONS]

${BOLD}REQUIRED${RESET}
  --input-dir   DIR   Directory containing input FASTQ.gz files
  --output-dir  DIR   Output directory (created if absent)
  --sample-sheet FILE One-column file with sample IDs (one per line)
  --reference   FILE  Reference genome FASTA (requires .fai and .dict)
  --target-bed  FILE  Target-regions BED file

${BOLD}OPTIONAL${RESET}
  --bait-bed    FILE  Bait/probe BED  [default: same as --target-bed]
  --known-sites FILE  VCF for BQSR (repeat for multiple files)
                      Providing =1 file enables BQSR automatically
  --threads     INT   CPU threads  [default: \$SLURM_CPUS_PER_TASK or 8]
  --java-mem    STR   Java heap, e.g. 8g  [default: ${JAVA_MEM}]
  --min-reads   STR   CallDuplexConsensusReads min-reads  [default: "${MIN_READS}"]
  --cleanup           Remove per-sample tmp files on success
  --force             Ignore checkpoints; re-run all steps
  --base-modules STR  Space-separated base modules to load first

${BOLD}MODULE OVERRIDES${RESET}
  --mod-bwa STR       [default: ${MOD_BWA}]
  --mod-samtools STR  [default: ${MOD_SAMTOOLS}]
  --mod-fastqc STR    [default: ${MOD_FASTQC}]
  --mod-cutadapt STR  [default: ${MOD_CUTADAPT}]
  --mod-picard STR    [default: ${MOD_PICARD}]
  --mod-fgbio STR     [default: ${MOD_FGBIO}]
  --mod-gatk STR      [default: ${MOD_GATK}]
  --mod-multiqc STR   [default: ${MOD_MULTIQC}]

  --help              Print this message and exit

${BOLD}NOTES${RESET}
  - Reference must be indexed: bwa index + samtools faidx + picard CreateSequenceDictionary
  - The BED file may contain browser/track header lines and Windows line endings; both are handled.
  - For future per-sample parallelisation, replace the main for-loop with GNU parallel or xargs -P.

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
    [[ -f "${REFERENCE}.fai" ]] || die "Reference .fai missing: ${REFERENCE}.fai  ?  samtools faidx ${REFERENCE}"

    # Locate sequence dictionary (.dict); picard expects ref.dict OR ref.fa.dict
    if   [[ -f "${REFERENCE%.fa}.dict"    ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict" ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"        ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else
        die "Picard sequence dictionary not found. Expected: ${REFERENCE%.fa*}.dict
       Run: java -jar picard.jar CreateSequenceDictionary R=${REFERENCE}"
    fi

    # BWA index (.bwt required)
    local bwt_found=false
    for bwt_candidate in "${REFERENCE}.bwt" "${REFERENCE%.fa}.bwt" "${REFERENCE%.fasta}.bwt"; do
        [[ -f "$bwt_candidate" ]] && { bwt_found=true; break; }
    done
    [[ "$bwt_found" == true ]] || die "BWA index not found for ${REFERENCE}.  ?  bwa index ${REFERENCE}"

    # Known-sites VCFs for BQSR
    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "Known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] \
            || die "VCF index not found: ${vcf}.tbi  ?  tabix -p vcf ${vcf}"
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
                found=true
                break
            fi
        done
        $found || die "LMOD init script not found; cannot load modules. Ensure the module system is available."
    fi
    log "Module system ready"
}

# Activate a named tool group.
# Purges all loaded modules first to eliminate Java/GCC conflicts,
# then loads only the required tools for the next pipeline step.
activate_tools() {
    local toolset="$1"
    module purge 2>/dev/null || true
    # shellcheck disable=SC2086   # BASE_MODULES intentionally word-split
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
        *)        die "activate_tools: unknown toolset '${toolset}'" ;;
    esac
}

# Probe each tool group in sequence to catch version/conflict issues early.
probe_modules() {
    log "Probing module groups for compatibility..."
    local failed=0
    for toolset in bwa fastqc cutadapt picard fgbio gatk multiqc; do
        if activate_tools "$toolset" 2>/dev/null; then
            log "  ? ${toolset}  ($(module list 2>&1 | grep -o "${toolset}[^ ]*" | head -1 || echo 'loaded'))"
        else
            warn "  ? ${toolset} — module load failed"
            (( failed++ )) || true
        fi
    done
    module purge 2>/dev/null || true
    [[ $failed -gt 0 ]] && die "${failed} module group(s) failed. Check --mod-* overrides."
    log "Module probe passed"
}

# ==============================================================================
# CHECKPOINT SYSTEM
# ==============================================================================
ckpt_done() {
    # Returns 0 (true) if checkpoint exists AND --force is not set
    local sample="$1" step="$2"
    [[ "$FORCE" == true ]] && return 1
    [[ -f "${CHECKPOINT_BASE}/${sample}/${step}.done" ]]
}

ckpt_mark() {
    local sample="$1" step="$2"
    mkdir -p "${CHECKPOINT_BASE}/${sample}"
    touch "${CHECKPOINT_BASE}/${sample}/${step}.done"
    log "[${sample}] ? checkpoint: ${step}"
}

# ==============================================================================
# DISK SPACE CHECK
# ==============================================================================
check_disk_space() {
    local target_dir="$1"
    local required_gb="${2:-150}"
    mkdir -p "$target_dir"

    local avail_kb avail_gb mount_point
    avail_kb=$(df --output=avail "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || avail_kb=0
    avail_gb=$(( avail_kb / 1048576 ))
    mount_point=$(df --output=target "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || mount_point="?"

    if [[ $avail_gb -lt $required_gb ]]; then
        warn "LOW DISK SPACE on ${mount_point}: ${avail_gb} GB available, =${required_gb} GB recommended"
        warn "Proceeding — monitor disk usage during the run!"
    else
        log "Disk space OK: ${avail_gb} GB available on ${mount_point}"
    fi
}

# ==============================================================================
# INTERVAL LIST PREPARATION  (once per pipeline run)
# ==============================================================================
prepare_interval_lists() {
    local scratch="${OUTPUT_DIR}/tmp/intervals"
    mkdir -p "$scratch"

    TARGET_INTERVAL_LIST="${scratch}/target.interval_list"
    BAIT_INTERVAL_LIST="${scratch}/bait.interval_list"

    if [[ -f "$TARGET_INTERVAL_LIST" && -f "$BAIT_INTERVAL_LIST" && "$FORCE" != true ]]; then
        log "Interval lists already present, skipping conversion"
        return
    fi

    activate_tools picard
    log "Converting BED ? Picard interval lists..."

    # Process both target and bait (may be identical if --bait-bed not supplied)
    local -A BEDS=( [target]="$TARGET_BED" [bait]="$BAIT_BED" )
    local -A ILISTS=( [target]="$TARGET_INTERVAL_LIST" [bait]="$BAIT_INTERVAL_LIST" )

    for key in target bait; do
        local bed="${BEDS[$key]}"
        local ilist="${ILISTS[$key]}"
        local clean_bed="${scratch}/${key}_clean.bed"

        # Strip Windows \r, browser lines, track lines, blank lines
        tr -d '\r' < "$bed" \
            | grep -v -E '^[[:space:]]*(browser|track)[[:space:]]' \
            | grep -v '^[[:space:]]*$' \
            > "$clean_bed"

        java -Xmx4g -jar "${EBROOTPICARD}/picard.jar" BedToIntervalList \
            I="$clean_bed" \
            O="$ilist" \
            SD="$REFERENCE_DICT" \
            2>> "${LOGFILE:-/dev/null}"

        log "  ${key}: ${ilist}"
    done
}

# ==============================================================================
# FASTQ DISCOVERY
# ==============================================================================
# Populates global arrays R1_FILES and R2_FILES for the given sample ID.
# Uses grep -F (fixed string) to match _<sampleID>_ in filenames — safe for
# sample IDs containing hyphens, dots, or other special characters.
R1_FILES=()
R2_FILES=()

find_fastqs() {
    local sample="$1"

    mapfile -t R1_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" \
        | grep -E '_R1\.fastq\.gz$' \
        | sort
    )
    mapfile -t R2_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" \
        | grep -F "_${sample}_" \
        | grep -E '_R2\.fastq\.gz$' \
        | sort
    )

    [[ ${#R1_FILES[@]} -gt 0 ]] \
        || die "[${sample}] No R1 FASTQ files found in ${INPUT_DIR} matching *_${sample}_*_R1.fastq.gz"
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

    # -- File path shortcuts ----------------------------------------------------
    local MERGED_R1="${TMP}/merged_R1.fastq.gz"
    local MERGED_R2="${TMP}/merged_R2.fastq.gz"
    local TRIMMED_R1="${TMP}/trimmed_R1.fastq.gz"
    local TRIMMED_R2="${TMP}/trimmed_R2.fastq.gz"
    local UBAM="${TMP}/unaligned.bam"
    local UBAM_UMI="${TMP}/unaligned_umi.bam"
    local INTERLEAVED="${TMP}/interleaved.fastq.gz"
    local ALIGNED_BAM="${TMP}/aligned.bam"
    local MERGED_BAM="${TMP}/merged.bam"
    local RECAL_BAM="${TMP}/recalibrated.bam"
    local PRE_CONS_BAM="$MERGED_BAM"    # pointer updated to RECAL_BAM if BQSR runs
    local GROUPED_BAM="${TMP}/grouped.bam"
    local CONS_UBAM="${TMP}/consensus_unaligned.bam"
    local CONS_INTERLEAVED="${TMP}/consensus_interleaved.fastq.gz"
    local CONS_ALIGNED="${TMP}/consensus_aligned.bam"
    local CONS_MERGED="${TMP}/consensus_merged.bam"

    # --------------------------------------------------------------------------
    # STEP 01 — Discover and merge FASTQ lanes
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 01 — Merge FASTQ lanes"
    if ckpt_done "$SAMPLE" "01_merge_fastqs"; then
        log "Step 01 already done, skipping"
    else
        find_fastqs "$SAMPLE"
        if [[ ${#R1_FILES[@]} -eq 1 ]]; then
            # Single lane: use symlinks to avoid unnecessary copy
            ln -sf "$(realpath "${R1_FILES[0]}")" "$MERGED_R1"
            ln -sf "$(realpath "${R2_FILES[0]}")" "$MERGED_R2"
            log "[${SAMPLE}] Single lane — symlinked"
        else
            # Multiple lanes: concatenate gzip streams (valid multi-stream gzip)
            log "[${SAMPLE}] Multiple lanes — concatenating"
            cat "${R1_FILES[@]}" > "$MERGED_R1"
            cat "${R2_FILES[@]}" > "$MERGED_R2"
        fi
        ckpt_mark "$SAMPLE" "01_merge_fastqs"
    fi

    # --------------------------------------------------------------------------
    # STEP 02 — FastQC (raw)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 02 — FastQC (raw)"
    if ckpt_done "$SAMPLE" "02_fastqc_raw"; then
        log "Step 02 already done, skipping"
    else
        activate_tools fastqc
        fastqc --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"
        ckpt_mark "$SAMPLE" "02_fastqc_raw"
    fi

    # --------------------------------------------------------------------------
    # STEP 03 — Cutadapt (adapter trimming)
    # Removes Illumina TruSeq / xGen UMI adapter sequences from 3' ends.
    # UMI is NOT in the read sequence (it is in the header), so no UMI-aware
    # trimming is needed here — pure adapter removal only.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 03 — Cutadapt"
    if ckpt_done "$SAMPLE" "03_cutadapt"; then
        log "Step 03 already done, skipping"
    else
        activate_tools cutadapt
        log "R1 adapter: ${ADAPTER_R1}"
        log "R2 adapter: ${ADAPTER_R2}"
        log "Quality cutoff: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}"
        cutadapt \
            -a "${ADAPTER_R1}" \
            -A "${ADAPTER_R2}" \
            --quality-cutoff "${CUTADAPT_QUALITY}" \
            --minimum-length "${CUTADAPT_MIN_LENGTH}" \
            --cores          "${THREADS}" \
            --json           "${QC}/${SAMPLE}.cutadapt.json" \
            -o               "${TRIMMED_R1}" \
            -p               "${TRIMMED_R2}" \
            "${MERGED_R1}"   "${MERGED_R2}" \
            2>&1 | tee "${QC}/${SAMPLE}.cutadapt.log"
        ckpt_mark "$SAMPLE" "03_cutadapt"
    fi

    # --------------------------------------------------------------------------
    # STEP 04 — FastQC (trimmed)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 04 — FastQC (trimmed)"
    if ckpt_done "$SAMPLE" "04_fastqc_trimmed"; then
        log "Step 04 already done, skipping"
    else
        activate_tools fastqc
        fastqc --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"
        ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
    fi

    # --------------------------------------------------------------------------
    # STEP 05 — picard FastqToSam  ?  unaligned BAM
    # Converts trimmed FASTQs to an unaligned BAM with read metadata.
    # The UMI field in the read name (e.g. ATCTC+CGTGT) is preserved here;
    # it will be moved to the RX tag in the next step.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 05 — picard FastqToSam"
    if ckpt_done "$SAMPLE" "05_fastq_to_ubam"; then
        log "Step 05 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" FastqToSam \
            F1="${TRIMMED_R1}" \
            F2="${TRIMMED_R2}" \
            O="${UBAM}" \
            SM="${SAMPLE}" \
            LB="lib_${SAMPLE}" \
            PU="unit_${SAMPLE}" \
            PL=ILLUMINA \
            SORT_ORDER=queryname \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"
    fi

    # --------------------------------------------------------------------------
    # STEP 06 — fgbio CopyUmiFromReadName  ?  RX tag
    # The Twist 5bp UMI was extracted by bcl2fastq and placed as the last
    # colon-delimited field of the read name (format: UMI1+UMI2).
    # CopyUmiFromReadName copies this to the BAM RX tag (converting + ? -)
    # as required by fgbio GroupReadsByUmi (--raw-tag=RX).
    # NOTE: ExtractUmisFromBam with 5M2S+T is NOT used here because the UMI
    # is NOT present at the start of the read sequence in this dataset.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 06 — fgbio CopyUmiFromReadName"
    if ckpt_done "$SAMPLE" "06_copy_umi"; then
        log "Step 06 already done, skipping"
    else
        activate_tools fgbio
        fgbio \
            --tmp-dir="${TMP}" \
            --compression=1 \
            CopyUmiFromReadName \
            --input="${UBAM}" \
            --output="${UBAM_UMI}"

        # Sanity check: verify that RX tags were populated
        activate_tools samtools
        local first_rx
        first_rx=$(samtools view "${UBAM_UMI}" | head -1 \
                   | grep -o 'RX:Z:[^[:space:]]*' || true)
        if [[ -z "$first_rx" ]]; then
            die "[${SAMPLE}] CopyUmiFromReadName produced no RX tags.
            Check that the FASTQ read names end with ':UMI1+UMI2' (colon-separated, e.g. ':ATCTC+CGTGT').
            First read name: $(samtools view '${UBAM}' | head -1 | awk '{print $1}')"
        fi
        log "[${SAMPLE}] RX tag verified in output: ${first_rx}"
        ckpt_mark "$SAMPLE" "06_copy_umi"
    fi

    # --------------------------------------------------------------------------
    # STEP 07 — picard SamToFastq  ?  interleaved FASTQ
    # Converts the UMI-tagged unaligned BAM back to FASTQ for alignment.
    # INTERLEAVE=true creates a single interleaved file consumed by bwa mem -p.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 07 — picard SamToFastq (interleaved)"
    if ckpt_done "$SAMPLE" "07_ubam_to_fastq"; then
        log "Step 07 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
            I="${UBAM_UMI}" \
            F="${INTERLEAVED}" \
            INTERLEAVE=true \
            INCLUDE_NON_PF_READS=true \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "07_ubam_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 08 — bwa mem -p  +  samtools sort
    # -p: paired/interleaved mode to match the SamToFastq output.
    # set -o pipefail ensures bwa failures are not silently swallowed.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 08 — bwa mem + samtools sort"
    if ckpt_done "$SAMPLE" "08_align"; then
        log "Step 08 already done, skipping"
    else
        activate_tools bwa
        log "[${SAMPLE}] Aligning with bwa mem -p, threads=${THREADS}"
        bwa mem \
            -p \
            -t "${THREADS}" \
            -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib_${SAMPLE}\tPL:ILLUMINA\tPU:unit_${SAMPLE}" \
            "${REFERENCE}" \
            "${INTERLEAVED}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -T "${TMP}/samtools_sort" \
            -o "${ALIGNED_BAM}" \
            -
        samtools index "${ALIGNED_BAM}"
        ckpt_mark "$SAMPLE" "08_align"
    fi

    # --------------------------------------------------------------------------
    # STEP 09 — picard MergeBamAlignment (pre-consensus)
    # Merges the aligned BAM with the unaligned UMI-tagged BAM to produce a
    # coordinate-sorted BAM that retains RX tags alongside alignment information.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 09 — picard MergeBamAlignment (pre-consensus)"
    if ckpt_done "$SAMPLE" "09_merge_bam"; then
        log "Step 09 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MergeBamAlignment \
            UNMAPPED="${UBAM_UMI}" \
            ALIGNED="${ALIGNED_BAM}" \
            O="${MERGED_BAM}" \
            R="${REFERENCE}" \
            CLIP_ADAPTERS=false \
            VALIDATION_STRINGENCY=SILENT \
            CREATE_INDEX=true \
            EXPECTED_ORIENTATIONS=FR \
            MAX_GAPS=-1 \
            SO=coordinate \
            ALIGNER_PROPER_PAIR_FLAGS=false \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "09_merge_bam"
    fi

    # --------------------------------------------------------------------------
    # STEP 10 — GATK BQSR  [optional; enabled when --known-sites is provided]
    # Applied to the merged pre-consensus BAM to improve base quality scores
    # before UMI-based consensus calling.
    # BQSR is NOT re-applied after consensus calling (consensus quality scores
    # are synthetic and BQSR would be meaningless at that stage).
    # --------------------------------------------------------------------------
    if [[ "$DO_BQSR" == true ]]; then
        step "[${SAMPLE}] Step 10 — GATK BQSR"
        if ckpt_done "$SAMPLE" "10_bqsr"; then
            log "Step 10 already done, skipping"
            PRE_CONS_BAM="$RECAL_BAM"
        else
            activate_tools gatk
            local RECAL_TABLE="${TMP}/bqsr_recal.table"

            local -a ks_args=()
            for vcf in "${KNOWN_SITES_LIST[@]}"; do
                ks_args+=("--known-sites" "$vcf")
            done

            gatk BaseRecalibrator \
                -I "${MERGED_BAM}" \
                -R "${REFERENCE}" \
                -O "${RECAL_TABLE}" \
                "${ks_args[@]}"

            gatk ApplyBQSR \
                -I "${MERGED_BAM}" \
                -R "${REFERENCE}" \
                --bqsr-recal-file "${RECAL_TABLE}" \
                -O "${RECAL_BAM}"

            activate_tools samtools
            samtools index "${RECAL_BAM}"
            PRE_CONS_BAM="$RECAL_BAM"
            ckpt_mark "$SAMPLE" "10_bqsr"
        fi
    else
        log "[${SAMPLE}] Step 10 — BQSR skipped (no --known-sites provided)"
    fi

    # --------------------------------------------------------------------------
    # STEP 11 — picard CollectHsMetrics  (pre-consensus)
    # Captures fold-80, coverage, off-target rate etc. on the primary alignments
    # before duplex consensus collapse, as recommended by Twist (step 6).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 11 — picard CollectHsMetrics (pre-consensus)"
    if ckpt_done "$SAMPLE" "11_hs_metrics_pre"; then
        log "Step 11 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectHsMetrics \
            I="${PRE_CONS_BAM}" \
            O="${QC}/${SAMPLE}.hs_metrics_pre.txt" \
            R="${REFERENCE}" \
            BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
            TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
            PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_pre.txt" \
            VALIDATION_STRINGENCY=SILENT \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
    fi

    # --------------------------------------------------------------------------
    # STEP 12 — picard AlignmentSummaryMetrics + InsertSizeMetrics
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 12 — picard AlignmentSummary + InsertSize metrics"
    if ckpt_done "$SAMPLE" "12_aln_metrics"; then
        log "Step 12 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectAlignmentSummaryMetrics \
            I="${PRE_CONS_BAM}" \
            O="${QC}/${SAMPLE}.alignment_summary_metrics.txt" \
            R="${REFERENCE}" \
            TMP_DIR="${TMP}"

        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectInsertSizeMetrics \
            I="${PRE_CONS_BAM}" \
            O="${QC}/${SAMPLE}.insert_size_metrics.txt" \
            H="${QC}/${SAMPLE}.insert_size_histogram.pdf" \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "12_aln_metrics"
    fi

    # --------------------------------------------------------------------------
    # STEP 13 — fgbio GroupReadsByUmi  (paired strategy)
    # Groups reads by template position and UMI sequence.
    # Strategy=paired is required for CallDuplexConsensusReads (Twist step 7).
    # --raw-tag=RX uses the RX tag populated by CopyUmiFromReadName in step 06.
    # The family-size histogram is useful QC output (captured by MultiQC).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 13 — fgbio GroupReadsByUmi"
    if ckpt_done "$SAMPLE" "13_group_umi"; then
        log "Step 13 already done, skipping"
    else
        activate_tools fgbio
        fgbio \
            --tmp-dir="${TMP}" \
            --compression=1 \
            GroupReadsByUmi \
            --strategy=paired \
            --input="${PRE_CONS_BAM}" \
            --output="${GROUPED_BAM}" \
            --raw-tag=RX \
            --min-map-q="${GROUP_MIN_MAPQ}" \
            --edits="${GROUP_EDITS}" \
            --family-size-histogram="${QC}/${SAMPLE}.family_size_histogram.txt"
        ckpt_mark "$SAMPLE" "13_group_umi"
    fi

    # --------------------------------------------------------------------------
    # STEP 14 — fgbio CallDuplexConsensusReads
    # Assembles duplex consensus reads from UMI families (Twist step 8).
    # --min-reads 2 1 1: =2 total reads, =1 from each strand (Twist default).
    # Output is an UNALIGNED consensus BAM.
    # NOTE: --min-reads takes multiple space-separated integers (word-split here).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 14 — fgbio CallDuplexConsensusReads"
    if ckpt_done "$SAMPLE" "14_call_consensus"; then
        log "Step 14 already done, skipping"
    else
        activate_tools fgbio
        log "[${SAMPLE}] min-reads: ${MIN_READS}  |  error-rate-pre: ${ERROR_RATE_PRE_UMI}  |  error-rate-post: ${ERROR_RATE_POST_UMI}"
        # shellcheck disable=SC2086  # MIN_READS intentionally word-split: e.g. "2 1 1"
        fgbio \
            --tmp-dir="${TMP}" \
            --compression=1 \
            CallDuplexConsensusReads \
            --input="${GROUPED_BAM}" \
            --output="${CONS_UBAM}" \
            --error-rate-pre-umi="${ERROR_RATE_PRE_UMI}" \
            --error-rate-post-umi="${ERROR_RATE_POST_UMI}" \
            --min-input-base-quality="${MIN_BASE_QUALITY}" \
            --min-reads ${MIN_READS}
        ckpt_mark "$SAMPLE" "14_call_consensus"
    fi

    # --------------------------------------------------------------------------
    # STEP 15 — picard SamToFastq  (consensus, interleaved)
    # Converts unaligned consensus BAM back to FASTQ for re-alignment (Twist step 9).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 15 — picard SamToFastq (consensus)"
    if ckpt_done "$SAMPLE" "15_consensus_to_fastq"; then
        log "Step 15 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" SamToFastq \
            I="${CONS_UBAM}" \
            F="${CONS_INTERLEAVED}" \
            INTERLEAVE=true \
            INCLUDE_NON_PF_READS=true \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "15_consensus_to_fastq"
    fi

    # --------------------------------------------------------------------------
    # STEP 16 — bwa mem -p  +  samtools sort  (consensus alignment)
    # Re-aligns the consensus FASTQ to the reference (Twist step 9).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 16 — bwa mem (consensus) + samtools sort"
    if ckpt_done "$SAMPLE" "16_align_consensus"; then
        log "Step 16 already done, skipping"
    else
        activate_tools bwa
        bwa mem \
            -p \
            -t "${THREADS}" \
            "${REFERENCE}" \
            "${CONS_INTERLEAVED}" \
        | samtools sort \
            -@ "${SORT_THREADS}" \
            -T "${TMP}/samtools_sort_cons" \
            -o "${CONS_ALIGNED}" \
            -
        samtools index "${CONS_ALIGNED}"
        ckpt_mark "$SAMPLE" "16_align_consensus"
    fi

    # --------------------------------------------------------------------------
    # STEP 17 — picard MergeBamAlignment  (consensus)
    # Merges the aligned consensus BAM with the unaligned consensus BAM to
    # retain all fgbio duplex consensus tags (Twist step 10).
    # ATTRIBUTES_TO_RETAIN preserves fgbio consensus-specific tags.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 17 — picard MergeBamAlignment (consensus)"
    if ckpt_done "$SAMPLE" "17_merge_consensus"; then
        log "Step 17 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MergeBamAlignment \
            VALIDATION_STRINGENCY=SILENT \
            UNMAPPED="${CONS_UBAM}" \
            ALIGNED="${CONS_ALIGNED}" \
            O="${CONS_MERGED}" \
            R="${REFERENCE}" \
            CLIP_ADAPTERS=false \
            CREATE_INDEX=true \
            EXPECTED_ORIENTATIONS=FR \
            MAX_GAPS=-1 \
            SORT_ORDER=coordinate \
            ALIGNER_PROPER_PAIR_FLAGS=false \
            ATTRIBUTES_TO_RETAIN=X0 \
            ATTRIBUTES_TO_RETAIN=ZS \
            ATTRIBUTES_TO_RETAIN=ZI \
            ATTRIBUTES_TO_RETAIN=ZM \
            ATTRIBUTES_TO_RETAIN=ZC \
            ATTRIBUTES_TO_RETAIN=ZN \
            ATTRIBUTES_TO_RETAIN=ad \
            ATTRIBUTES_TO_RETAIN=bd \
            ATTRIBUTES_TO_RETAIN=cd \
            ATTRIBUTES_TO_RETAIN=ae \
            ATTRIBUTES_TO_RETAIN=be \
            ATTRIBUTES_TO_RETAIN=ce \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "17_merge_consensus"
    fi

    # --------------------------------------------------------------------------
    # STEP 18 — picard AddOrReplaceReadGroups  ?  final BAM
    # Assigns a clean read group to the final BAM (Twist step 10).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 18 — picard AddOrReplaceReadGroups ? final BAM"
    if ckpt_done "$SAMPLE" "18_read_groups"; then
        log "Step 18 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" AddOrReplaceReadGroups \
            I="${CONS_MERGED}" \
            O="${FINAL_BAM}" \
            RGID="${SAMPLE}" \
            RGLB="lib_${SAMPLE}" \
            RGPL=ILLUMINA \
            RGSM="${SAMPLE}" \
            RGPU=NA \
            CREATE_INDEX=true \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "18_read_groups"
    fi

    # --------------------------------------------------------------------------
    # STEP 19 — picard CollectHsMetrics  (post-consensus)
    # Assesses coverage, fold-80, off-bait rate on the final consensus BAM
    # (Twist step 10a).
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 19 — picard CollectHsMetrics (post-consensus)"
    if ckpt_done "$SAMPLE" "19_hs_metrics_post"; then
        log "Step 19 already done, skipping"
    else
        activate_tools picard
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" CollectHsMetrics \
            I="${FINAL_BAM}" \
            O="${QC}/${SAMPLE}.hs_metrics_post.txt" \
            R="${REFERENCE}" \
            BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
            TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
            PER_TARGET_COVERAGE="${QC}/${SAMPLE}.per_target_coverage_post.txt" \
            VALIDATION_STRINGENCY=SILENT \
            TMP_DIR="${TMP}"
        ckpt_mark "$SAMPLE" "19_hs_metrics_post"
    fi

    # --------------------------------------------------------------------------
    # STEP 20 — samtools flagstat + idxstats
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 20 — samtools flagstat + idxstats"
    if ckpt_done "$SAMPLE" "20_flagstat"; then
        log "Step 20 already done, skipping"
    else
        activate_tools samtools
        samtools flagstat "${FINAL_BAM}" > "${QC}/${SAMPLE}.flagstat.txt"
        samtools idxstats "${FINAL_BAM}" > "${QC}/${SAMPLE}.idxstats.txt"
        ckpt_mark "$SAMPLE" "20_flagstat"
    fi

    # --------------------------------------------------------------------------
    # Cleanup intermediate tmp files (optional, --cleanup flag)
    # --------------------------------------------------------------------------
    if [[ "$DO_CLEANUP" == true ]]; then
        log "[${SAMPLE}] Removing intermediate tmp files: ${TMP}"
        rm -rf "${TMP}"
    fi

    step "[${SAMPLE}] COMPLETE ? ${FINAL_BAM}"
}

# ==============================================================================
# MAIN
# ==============================================================================
main() {
    parse_args "$@"

    # Set up output directories and logging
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
    log "---------------- CONFIGURATION ----------------"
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
    log "-----------------------------------------------"

    validate_inputs
    init_modules
    probe_modules

    check_disk_space "$OUTPUT_DIR" 150

    prepare_interval_lists

    # Read sample sheet; strip Windows \r, skip blank lines and comments
    mapfile -t SAMPLES < <(
        tr -d '\r' < "$SAMPLE_SHEET" \
        | grep -v '^[[:space:]]*$' \
        | grep -v '^[[:space:]]*#'
    )
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples found in ${SAMPLE_SHEET}"
    log "Samples to process: ${#SAMPLES[@]}"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    # Process each sample.
    # Each sample runs in a subshell for proper set -e error isolation.
    # Failures are collected without aborting the run for other samples.
    # Future parallelisation: replace the for-loop with:
    #   printf '%s\n' "${SAMPLES[@]}" | xargs -P "${PARALLEL:-1}" -I{} bash -c 'process_sample "$@"' _ {}
    local -a FAILED_SAMPLES=()
    for SAMPLE in "${SAMPLES[@]}"; do
        if ( set -euo pipefail; process_sample "$SAMPLE" ); then
            log "? Sample ${SAMPLE} — SUCCESS"
        else
            error "? Sample ${SAMPLE} — FAILED  (other samples will continue)"
            FAILED_SAMPLES+=("$SAMPLE")
        fi
    done

    # -- MultiQC — aggregate all QC files --------------------------------------
    step "MultiQC — aggregating QC reports"
    activate_tools multiqc
    multiqc \
        --outdir "${OUTPUT_DIR}/qc" \
        --filename "multiqc_report" \
        --force \
        "${OUTPUT_DIR}/qc" \
        2>&1 | tee -a "${LOGFILE}"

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
