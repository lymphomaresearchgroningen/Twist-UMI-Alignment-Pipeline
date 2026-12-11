#!/usr/bin/env bash
# ==============================================================================
# submit_twist_array.sh -- run twist_umi_preprocess.sh as SLURM job arrays: one task per sample
#
#   bash slurm/submit_twist_array.sh --run-dir DIR --sample-sheet FILE [options] -- PIPELINE ARGUMENTS
#
# Run it on the login node. Every sample gets its own --output-dir DIR/samples/<SAMPLE> and --parallel-samples 1.
#
# Staged (the default with a pipeline of v2.0.19 or later): one job array per stage, task i = sample i.
#   stage  steps   pipeline              resources
#   trim   01-03   --stop-after 03       many cores (cutadapt)
#   prep   04-07   --stop-after 07       few cores (picard / fgbio, one thread each)
#   align  08      --stop-after 08       many cores (the aligner)
#   post   09-24   (all remaining steps) few cores, more memory (several JVMs at the same time)
# Each stage array waits per task for the previous one (--dependency=aftercorr): sample i starts its next stage as
# soon as its own previous stage ended OK. A sample whose stage fails does not run its later stages.
# Every stage continues from the checkpoints of the previous one, in the same output directory.
#   Memory and time per stage come from --estimates (a stage_estimates.tsv written by the finalize job of an
#   earlier run, or by stage_estimates.sh from the profile of an earlier run) and the FASTQ size of the largest
#   sample of this submission. Without it, the defaults below are used: they are assumptions, not measurements.
#   --stage overrides one stage.
#   --wave-size N: the samples go in waves of about N. Between the stages a sample keeps its large intermediate
#   files on disk (after prep: the unaligned UMI BAM and the FASTQs for the aligner; after align: that BAM and the
#   aligned BAM) until step 09 at the start of post. Trim and prep are fast and post is slow, so without waves
#   nearly every sample of a large submission can be waiting with those files at the same time. With waves, the
#   trim of wave k waits until the align of wave k-1 and the post of wave k-2 have ended: at most two waves are
#   in progress, and only one of them before post.
# --single-job: one job per sample with --cpus / --mem / --time, as before v2.0.19 (also used automatically
#   with an older pipeline).
#
# Then a small finalize job (afterany): run status table, final_bams/ symlinks, the run files (flowchart and
# MultiQC config, made once in DIR/run_info/ with --run-files-only), ONE MultiQC report over all samples in DIR,
# the cross-sample resource summary, a sacct efficiency report and DIR/resources/stage_estimates.tsv (from the
# profile) for the next run.
# With a pipeline of v2.0.18 or later every task gets --no-run-files, so no sample makes its own flowchart or
# MultiQC report. An older pipeline (--pipeline) has no such options: then every sample makes them, as before.
# The pipeline script itself is not changed; a copy is frozen per submission (DIR/submissions/<stamp>/bin)
# so editing the repo while tasks are queued does not affect them.
#
# Options (defaults in brackets)
#   --run-dir DIR            run directory; on Nibbler it must lie under /groups/<group>/tmp*/  [required]
#   --sample-sheet FILE      one sample ID per line, as for the pipeline                           [required]
#   --pipeline FILE          pipeline script                              [<repo>/twist_umi_preprocess.sh]
#   --estimates FILE         stage_estimates.tsv of an earlier run: memory and time per stage. An estimate made
#                            with more CPUs than requested now gets proportionally more time; one made with
#                            fewer CPUs does not lower the memory below the default (threads need memory)
#   --stage NAME,CPUS[,MEM[,TIME]]   resources of one stage (trim, prep, align, post); empty fields keep the
#                            estimate or default, e.g. --stage align,16  or  --stage post,,40G,12:00:00
#                            defaults: trim 32 CPUs 8G | prep 4 CPUs java-mem+6G | align 32 CPUs 32G |
#                            post 4 CPUs 2 x java-mem+8G; 24:00:00 each (assumptions, not measurements)
#   --wave-size N            staged: samples in waves of about N (equal sizes), to limit the disk space of the
#                            intermediate files; see above                                     [0 = one wave]
#   --single-job             one job per sample (no stages); then:
#     --cpus N               CPUs per sample task                                                   [8]
#     --mem SIZE             memory per sample task (sbatch --mem)                                  [48G]
#     --time TIME            time limit per sample task (sbatch --time)                             [24:00:00]
#   --java-mem SIZE          JVM heap per Java tool (pipeline --java-mem)                           [8g]
#   --partition NAME         SLURM partition                                                        [cpu_r6515]
#   --max-running N          at most N tasks of one array at the same time (throttle %N; 0 = none)   [32]
#   --job-name NAME          SLURM job name (staged: + _<stage>)                  [twist_<run-dir name>]
#   --no-profile             do not run profile_monitor.sh next to the pipeline (no stage_estimates.tsv then)
#   --profile-interval SEC   seconds between profile samples                                        [15]
#   --pilot N                submit only N samples spread over the FASTQ size range (smallest ... largest)
#   --skip-done              leave out samples that finished OK (all steps) with the SAME pipeline script
#                            and the SAME pipeline arguments (resources may differ)
#   --no-finalize            do not submit the finalize job
#   --finalize-mem SIZE      memory of the finalize job (MultiQC over all samples)                  [16G]
#   --finalize-time TIME     time limit of the finalize job                                         [04:00:00]
#   --sbatch-arg ARG         extra sbatch argument for all jobs, repeatable (e.g. --sbatch-arg=--qos=regular)
#   --java-tool-options STR  experimental: export JAVA_TOOL_OPTIONS=STR in every task
#                            (e.g. "-XX:ParallelGCThreads=2"); every JVM then logs "Picked up ..."
#   --dry-run                write the submission directory and print the sbatch commands; submit nothing
#
# Owned by this script, so NOT allowed after '--':
#   --output-dir --sample-sheet --parallel-samples --threads --java-mem --no-run-files --run-files-only --stop-after
#
# Example
#   bash slurm/submit_twist_array.sh --run-dir /groups/umcg-xxx/tmp02/projects/run42 \
#        --sample-sheet samples.txt --java-mem 8g --estimates /groups/umcg-xxx/tmp02/projects/run41/resources/stage_estimates.tsv -- \
#        --input-dir /groups/.../fastq --reference /groups/.../hg38.fa --target-bed /groups/.../panel.bed \
#        --mode dedup --vcr --bg-qc --cleanup-intermediate
# ==============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"

RUN_DIR="" SAMPLE_SHEET="" PIPELINE="${REPO}/twist_umi_preprocess.sh"
CPUS=8 MEM="48G" TIME="24:00:00" JAVA_MEM="8g" PARTITION="cpu_r6515" MAX_RUNNING=32 JOB_NAME=""
PROFILE=true PROFILE_INTERVAL=15 PILOT=0 SKIP_DONE=false FINALIZE=true FIN_MEM="16G" FIN_TIME="04:00:00"
JAVA_TOOL_OPTS="" DRY_RUN=false SINGLE_JOB=false ESTIMATES="" SINGLE_OPTS_GIVEN="" WAVE_SIZE=0
SBATCH_EXTRA=()
STAGE_OVERRIDES=()
PIPELINE_ARGS=()

# stage table: name, last step (--stop-after; empty = to the end), CPUs
STAGES=(trim prep align post)
declare -A ST_STOP=([trim]=03 [prep]=07 [align]=08 [post]="")
declare -A ST_CPUS=([trim]=32 [prep]=4 [align]=32 [post]=4)
declare -A ST_MEM=() ST_TIME=() ST_SRC=()

die()  { printf '[submit] ERROR: %s\n' "$*" >&2; exit 1; }
warn() { printf '[submit] WARNING: %s\n' "$*" >&2; }
info() { printf '[submit] %s\n' "$*"; }
usage() { awk 'NR > 2 && /^# ====/ { exit } NR > 2 { sub(/^# ?/, ""); print }' "${BASH_SOURCE[0]}"; }
need_val() { [[ $# -ge 2 && -n "$2" ]] || die "option $1 needs a value"; }

[[ $# -gt 0 ]] || { usage; exit 0; }
while [[ $# -gt 0 ]]; do
    case "$1" in
        --run-dir)            need_val "$@"; RUN_DIR="$2";           shift 2 ;;
        --sample-sheet)       need_val "$@"; SAMPLE_SHEET="$2";      shift 2 ;;
        --pipeline)           need_val "$@"; PIPELINE="$2";          shift 2 ;;
        --estimates)          need_val "$@"; ESTIMATES="$2";         shift 2 ;;
        --stage)              need_val "$@"; STAGE_OVERRIDES+=("$2"); shift 2 ;;
        --single-job)         SINGLE_JOB=true;                       shift   ;;
        --wave-size)          need_val "$@"; WAVE_SIZE="$2";         shift 2 ;;
        --cpus)               need_val "$@"; CPUS="$2"; SINGLE_OPTS_GIVEN+=" --cpus"; shift 2 ;;
        --mem)                need_val "$@"; MEM="$2";  SINGLE_OPTS_GIVEN+=" --mem";  shift 2 ;;
        --time)               need_val "$@"; TIME="$2"; SINGLE_OPTS_GIVEN+=" --time"; shift 2 ;;
        --java-mem)           need_val "$@"; JAVA_MEM="$2";          shift 2 ;;
        --partition)          need_val "$@"; PARTITION="$2";         shift 2 ;;
        --max-running)        need_val "$@"; MAX_RUNNING="$2";       shift 2 ;;
        --job-name)           need_val "$@"; JOB_NAME="$2";          shift 2 ;;
        --no-profile)         PROFILE=false;                         shift   ;;
        --profile-interval)   need_val "$@"; PROFILE_INTERVAL="$2";  shift 2 ;;
        --pilot)              need_val "$@"; PILOT="$2";             shift 2 ;;
        --skip-done)          SKIP_DONE=true;                        shift   ;;
        --no-finalize)        FINALIZE=false;                        shift   ;;
        --finalize-mem)       need_val "$@"; FIN_MEM="$2";           shift 2 ;;
        --finalize-time)      need_val "$@"; FIN_TIME="$2";          shift 2 ;;
        --sbatch-arg)         need_val "$@"; SBATCH_EXTRA+=("$2");   shift 2 ;;
        --sbatch-arg=*)       SBATCH_EXTRA+=("${1#--sbatch-arg=}");  shift   ;;
        --java-tool-options)  need_val "$@"; JAVA_TOOL_OPTS="$2";    shift 2 ;;
        --dry-run)            DRY_RUN=true;                          shift   ;;
        -h|--help)            usage; exit 0 ;;
        --)                   shift; PIPELINE_ARGS=("$@"); break ;;
        *) die "unknown option '$1' (pipeline arguments go after '--'; see --help)" ;;
    esac
done

# ------------------------------------------------------------------------------ checks
[[ -n "$RUN_DIR" ]]      || die "--run-dir is required"
[[ -n "$SAMPLE_SHEET" ]] || die "--sample-sheet is required"
[[ -f "$SAMPLE_SHEET" ]] || die "sample sheet not found: ${SAMPLE_SHEET}"
[[ -f "$PIPELINE" ]]     || die "pipeline script not found: ${PIPELINE}"
bash -n "$PIPELINE"      || die "pipeline script has a syntax error: ${PIPELINE}"
[[ "$CPUS" =~ ^[1-9][0-9]*$ ]]             || die "--cpus must be a positive whole number"
[[ "$MAX_RUNNING" =~ ^[0-9]+$ ]]           || die "--max-running must be a whole number"
[[ "$PROFILE_INTERVAL" =~ ^[1-9][0-9]*$ ]] || die "--profile-interval must be a positive whole number"
[[ "$PILOT" =~ ^[0-9]+$ ]]                 || die "--pilot must be a whole number"
[[ "$WAVE_SIZE" =~ ^[0-9]+$ ]]             || die "--wave-size must be a whole number"
[[ "$MEM" =~ ^[0-9]+[KMGT]?$ ]]            || die "--mem must look like 48G or 49152M"
[[ "$JAVA_MEM" =~ ^[0-9]+[kmgKMG]$ ]]      || die "--java-mem must look like 8g"
[[ -z "$ESTIMATES" || -r "$ESTIMATES" ]]   || die "--estimates file not readable: ${ESTIMATES}"
(( ${#PIPELINE_ARGS[@]} > 0 )) || die "no pipeline arguments: put them after '--' (at least --input-dir, --reference, --target-bed)"

for a in "${PIPELINE_ARGS[@]}"; do
    case "$a" in
        --output-dir|--output-dir=*|--sample-sheet|--sample-sheet=*|--parallel-samples|--parallel-samples=*|--threads|--threads=*|--java-mem|--java-mem=*)
            die "'${a%%=*}' is set per task by this script; leave it out of the pipeline arguments (use --stage / --cpus / --java-mem here)" ;;
        --no-run-files|--run-files-only)
            die "'${a}' is set by this script (tasks: --no-run-files; finalize job: --run-files-only); leave it out of the pipeline arguments" ;;
        --stop-after|--stop-after=*)
            die "'--stop-after' is set per stage by this script; leave it out of the pipeline arguments (use --single-job to run all steps in one job)" ;;
    esac
done

case "$RUN_DIR" in /*) ;; *) RUN_DIR="$(pwd)/${RUN_DIR}" ;; esac
RUN_DIR="${RUN_DIR%/}"
case "$RUN_DIR" in
    /groups/*/tmp*/*) ;;
    *) warn "run dir is not under /groups/<group>/tmp*/: Nibbler's sbatch rejects jobs whose working directory or log files lie elsewhere" ;;
esac
[[ -n "$JOB_NAME" ]] || JOB_NAME="twist_$(basename "$RUN_DIR")"

# pipeline argument value (last occurrence), e.g. --input-dir
arg_value() {
    local want="$1" i v=""
    for (( i = 0; i < ${#PIPELINE_ARGS[@]}; i++ )); do
        [[ "${PIPELINE_ARGS[$i]}" == "$want" && $(( i + 1 )) -lt ${#PIPELINE_ARGS[@]} ]] && v="${PIPELINE_ARGS[$((i + 1))]}"
        [[ "${PIPELINE_ARGS[$i]}" == "${want}="* ]] && v="${PIPELINE_ARGS[$i]#*=}"
    done
    printf '%s' "$v"
}

# ------------------------------------------------------------------------------ samples
# Same rules as the pipeline: CR removed, blank lines and lines starting with # skipped.
mapfile -t ALL_SAMPLES < <(tr -d '\r' < "$SAMPLE_SHEET" | grep -v '^[[:space:]]*$' | grep -v '^[[:space:]]*#' || true)
(( ${#ALL_SAMPLES[@]} > 0 )) || die "no samples in ${SAMPLE_SHEET}"
declare -A _seen=()
for s in "${ALL_SAMPLES[@]}"; do
    [[ "$s" =~ ^[A-Za-z0-9._+-]+$ ]] || die "sample ID '${s}' has characters other than letters, digits and . _ + - (it becomes a directory name)"
    [[ -z "${_seen[$s]:-}" ]] || die "sample ID '${s}' occurs twice in ${SAMPLE_SHEET}"
    _seen[$s]=1
done
info "samples in sheet: ${#ALL_SAMPLES[@]}"

# FASTQ pre-flight (same matching rule as find_fastqs() in the pipeline): *_<SAMPLE>_*_R1/R2.fastq.gz
INPUT_DIR="$(arg_value --input-dir)"
declare -A FQ_BYTES=() FQ_R1=()
if [[ -n "$INPUT_DIR" && -d "$INPUT_DIR" ]]; then
    _fq_list="$(find "$INPUT_DIR" -maxdepth 1 -type f -name '*.fastq.gz' -printf '%s\t%f\n' 2>/dev/null || true)"
    for s in "${ALL_SAMPLES[@]}"; do
        read -r _b _n1 < <(awk -F'\t' -v t="_${s}_" 'index($2, t) && $2 ~ /_R[12]\.fastq\.gz$/ { b += $1; if ($2 ~ /_R1\.fastq\.gz$/) n1++ } END { printf "%.0f %d\n", b, n1 }' <<< "$_fq_list")
        FQ_BYTES[$s]="$_b"; FQ_R1[$s]="$_n1"
    done
    _missing=(); for s in "${ALL_SAMPLES[@]}"; do (( ${FQ_R1[$s]} > 0 )) || _missing+=("$s"); done
    if (( ${#_missing[@]} > 0 )); then
        warn "${#_missing[@]} sample(s) have no *_<SAMPLE>_*_R1.fastq.gz in ${INPUT_DIR}: ${_missing[*]}"
        warn "  they fail unless an earlier run in this run dir already finished their steps 01-06"
    fi
    read -r _min _med _max < <(for s in "${ALL_SAMPLES[@]}"; do printf '%s\n' "${FQ_BYTES[$s]}"; done | sort -n \
        | awk '{ v[NR] = $1 } END { if (NR) printf "%.1f %.1f %.1f\n", v[1] / 2^30, v[int((NR + 1) / 2)] / 2^30, v[NR] / 2^30 }')
    info "FASTQ size per sample (R1+R2): min ${_min} GB, median ${_med} GB, max ${_max} GB"
elif [[ -n "$INPUT_DIR" ]]; then
    warn "--input-dir ${INPUT_DIR} not found (fine only when every sample already finished steps 01-06 in this run dir)"
fi

# ------------------------------------------------------------------------------ signature
_sha() { if command -v sha256sum >/dev/null 2>&1; then sha256sum | cut -c1-16; else cksum | tr ' ' '-'; fi; }
RUN_SIGNATURE="$( { cat "$PIPELINE"; printf '\0'; printf '%q ' "${PIPELINE_ARGS[@]}"; } | _sha )"

# v2.0.18 pipelines make the run files (flowchart, MultiQC config) once, in the finalize job; older ones per sample
RUN_FILES_ONCE=false
grep -q -e '--run-files-only)' "$PIPELINE" && RUN_FILES_ONCE=true
[[ "$RUN_FILES_ONCE" == true ]] \
    || warn "this pipeline has no --no-run-files / --run-files-only (older than v2.0.18): every sample makes its own flowchart and MultiQC report"

# v2.0.19 pipelines can stop after a step (--stop-after): one job array per stage; older ones: one job per sample
if [[ "$SINGLE_JOB" != true ]] && ! grep -q -e '--stop-after)' "$PIPELINE"; then
    warn "this pipeline has no --stop-after (older than v2.0.19): one job per sample (--single-job)"
    SINGLE_JOB=true
fi
if [[ "$SINGLE_JOB" == true ]]; then
    (( ${#STAGE_OVERRIDES[@]} == 0 )) || die "--stage needs the staged mode; with --single-job use --cpus / --mem / --time"
    (( WAVE_SIZE == 0 )) || die "--wave-size needs the staged mode; with --single-job, --max-running limits the samples in progress"
    [[ -z "$ESTIMATES" ]] || warn "--estimates is used by the staged mode only; ignored with --single-job"
else
    [[ -z "$SINGLE_OPTS_GIVEN" ]] || die "${SINGLE_OPTS_GIVEN# } apply to --single-job only; in the staged mode use --stage NAME,CPUS[,MEM[,TIME]] (see --help)"
fi

# ------------------------------------------------------------------------------ selection
# A sample is done when its last task line is OK for all steps (stage "all" or "post", or no stage column:
# written before v2.0.19) with the same signature.
SELECTED=("${ALL_SAMPLES[@]}")
if [[ "$SKIP_DONE" == true ]]; then
    _keep=() _skipped=0
    for s in "${SELECTED[@]}"; do
        _st="${RUN_DIR}/samples/${s}/wrapper_status.tsv"
        if [[ -s "$_st" ]] && tail -n 1 "$_st" | awk -F'\t' -v sig="$RUN_SIGNATURE" '$3 == "OK" && $11 == sig && ($12 == "" || $12 == "all" || $12 == "post") { ok = 1 } END { exit !ok }'; then
            _skipped=$(( _skipped + 1 ))
        else
            _keep+=("$s")
        fi
    done
    info "--skip-done: ${_skipped} sample(s) already finished OK with this pipeline and these arguments"
    SELECTED=("${_keep[@]+"${_keep[@]}"}")
fi
if (( PILOT > 0 )); then
    (( ${#FQ_BYTES[@]} > 0 )) || die "--pilot needs the FASTQ sizes: give an existing --input-dir in the pipeline arguments"
    # only samples whose FASTQs are there: a pilot is about measuring a full run
    mapfile -t _by_size < <(for s in "${SELECTED[@]}"; do (( ${FQ_R1[$s]:-0} > 0 )) && printf '%s\t%s\n' "${FQ_BYTES[$s]}" "$s"; done | sort -n -k1,1 | cut -f2)
    _n=${#_by_size[@]}
    (( _n > 0 )) || die "--pilot: none of the selected samples has FASTQs in ${INPUT_DIR}"
    if (( PILOT >= _n )); then
        SELECTED=("${_by_size[@]}")
    else
        _pick=(); declare -A _used=()
        for (( i = 0; i < PILOT; i++ )); do
            if (( PILOT == 1 )); then j=$(( (_n - 1) / 2 )); else j=$(( (i * (_n - 1) + (PILOT - 1) / 2) / (PILOT - 1) )); fi
            [[ -n "${_used[$j]:-}" ]] && continue
            _used[$j]=1; _pick+=("${_by_size[$j]}")
        done
        SELECTED=("${_pick[@]}")
    fi
    info "--pilot ${PILOT}: $(for s in "${SELECTED[@]}"; do printf '%s (%.2f GB) ' "$s" "$(awk -v b="${FQ_BYTES[$s]:-0}" 'BEGIN{print b/2^30}')"; done)"
fi
N=${#SELECTED[@]}
(( N > 0 )) || { info "nothing to submit"; exit 0; }

# ------------------------------------------------------------------------------ stage resources
# java-mem in whole GB (rounded up), for the memory defaults
JAVA_GB="$(awk -v m="$JAVA_MEM" 'BEGIN { u = tolower(substr(m, length(m))); v = substr(m, 1, length(m) - 1) + 0
    g = (u == "g") ? v : (u == "m") ? v / 1024 : v / 1048576; printf "%d", (g == int(g)) ? g : int(g) + 1 }')"
# largest FASTQ (R1+R2, GB) of this submission: the time limit of a stage array covers its largest sample
MAX_GB="$(for s in "${SELECTED[@]}"; do printf '%s\n' "${FQ_BYTES[$s]:-0}"; done | sort -n | tail -n 1 | awk '{ printf "%.3f", $1 / 2^30 }')"
# hours -> sbatch time, rounded up to 15 minutes, at least 1 hour (D-HH:MM:00 from 24 hours on)
fmt_time() { awk -v h="$1" 'BEGIN { m = int(h * 60 / 15 + 0.999) * 15; if (m < 60) m = 60
    d = int(m / 1440); m -= d * 1440; if (d > 0) printf "%d-%02d:%02d:00", d, int(m / 60), m % 60; else printf "%02d:%02d:00", int(m / 60), m % 60 }'; }
# memory floor per stage (GB): what the stage starts with whatever an estimate says (assumptions)
mem_floor() {
    case "$1" in
        trim)  echo 2 ;;
        prep)  echo $(( JAVA_GB + 2 )) ;;
        align) local st=$(( ${ST_CPUS[align]} / 2 )); (( st > 10 )) && st=10; (( st < 1 )) && st=1; echo $(( 8 + st )) ;;
        post)  echo $(( JAVA_GB + 4 )) ;;
    esac
}
if [[ "$SINGLE_JOB" != true ]]; then
    # --stage overrides: CPUs first (the memory floor of align depends on them)
    declare -A OV_MEM=() OV_TIME=()
    for ov in "${STAGE_OVERRIDES[@]+"${STAGE_OVERRIDES[@]}"}"; do
        IFS=',' read -r _n _c _m _t _rest <<< "$ov"
        [[ -n "${ST_CPUS[$_n]+x}" ]] || die "--stage ${ov}: unknown stage '${_n}' (trim, prep, align, post)"
        [[ -z "${_rest:-}" ]] || die "--stage ${ov}: expected NAME,CPUS[,MEM[,TIME]]"
        if [[ -n "$_c" ]]; then [[ "$_c" =~ ^[1-9][0-9]*$ ]] || die "--stage ${ov}: CPUS must be a positive whole number"; ST_CPUS[$_n]="$_c"; fi
        if [[ -n "${_m:-}" ]]; then [[ "$_m" =~ ^[0-9]+[KMGT]?$ ]] || die "--stage ${ov}: MEM must look like 40G"; OV_MEM[$_n]="$_m"; fi
        if [[ -n "${_t:-}" ]]; then OV_TIME[$_n]="$_t"; fi
    done
    # defaults (assumptions, not measurements)
    ST_MEM=([trim]="8G" [prep]="$(( JAVA_GB + 6 ))G" [align]="32G" [post]="$(( 2 * JAVA_GB + 8 ))G")
    ST_TIME=([trim]="24:00:00" [prep]="24:00:00" [align]="24:00:00" [post]="24:00:00")
    for st in "${STAGES[@]}"; do ST_SRC[$st]="default"; done
    if [[ -n "$ESTIMATES" ]]; then
        if [[ "$MAX_GB" == "0.000" ]]; then
            warn "--estimates: no FASTQ sizes for the selected samples (no --input-dir?): the default time limits are used"
        fi
        for st in "${STAGES[@]}"; do
            # stage  hours_per_gb  cpus  peak_mem_gb  samples
            read -r _hpg _ecpu _peak < <(awk -F'\t' -v s="$st" '!/^#/ && $1 == s { print $2, $3, $4; f = 1; exit } END { if (!f) print "", "", "" }' "$ESTIMATES") || true
            if [[ -z "${_hpg:-}" ]]; then warn "--estimates: no line for stage '${st}': default kept"; continue; fi
            # An estimate measured with a different number of CPUs is used on the safe side:
            #   fewer CPUs now: the time grows in proportion (as if every step used all CPUs);
            #   more CPUs now:  the memory is not lowered below the default (cutadapt starts a worker per core,
            #                   samtools sort takes 768 MB per thread, the aligner needs memory per thread).
            ST_SRC[$st]="estimate"
            _ecpu="${_ecpu:-0}"; [[ "$_ecpu" =~ ^[0-9]+$ ]] || _ecpu=0
            # memory: measured peak + 25 % + 1 GB, not below the floor
            _mfloor="$(mem_floor "$st")"
            if (( _ecpu > 0 && _ecpu < ${ST_CPUS[$st]} )); then
                _mdef="${ST_MEM[$st]%G}"; (( _mdef > _mfloor )) && _mfloor="$_mdef"
                ST_SRC[$st]+="; measured with ${_ecpu} CPUs: memory not below the default"
            fi
            ST_MEM[$st]="$(awk -v p="$_peak" -v f="$_mfloor" 'BEGIN { m = p * 1.25 + 1; m = (m == int(m)) ? m : int(m) + 1; if (m < f) m = f; printf "%dG", m }')"
            # time: hours/GB x largest GB x CPU factor x 1.5 + 30 min
            if [[ "$MAX_GB" != "0.000" ]]; then
                _scale="$(awk -v e="$_ecpu" -v c="${ST_CPUS[$st]}" 'BEGIN { r = (e > c) ? e / c : 1; print r }')"
                ST_TIME[$st]="$(fmt_time "$(awk -v h="$_hpg" -v g="$MAX_GB" -v r="$_scale" 'BEGIN { print h * g * r * 1.5 + 0.5 }')")"
                if (( _ecpu > ${ST_CPUS[$st]} )); then
                    ST_SRC[$st]+="; measured with ${_ecpu} CPUs: time x $(awk -v r="$_scale" 'BEGIN { printf "%.2f", r }')"
                fi
            fi
        done
    fi
    if (( ${#OV_MEM[@]} > 0 ));  then for st in "${!OV_MEM[@]}";  do ST_MEM[$st]="${OV_MEM[$st]}";   ST_SRC[$st]="--stage"; done; fi
    if (( ${#OV_TIME[@]} > 0 )); then for st in "${!OV_TIME[@]}"; do ST_TIME[$st]="${OV_TIME[$st]}"; ST_SRC[$st]="--stage"; done; fi
fi

# ------------------------------------------------------------------------------ submission directory
STAMP="$(date '+%Y%m%d_%H%M%S')"
SUB="${RUN_DIR}/submissions/${STAMP}"
_k=1; while [[ -e "$SUB" ]]; do _k=$(( _k + 1 )); SUB="${RUN_DIR}/submissions/${STAMP}_${_k}"; done
mkdir -p "${SUB}/bin" "${RUN_DIR}/samples" "${RUN_DIR}/slurm_logs"
cp "$PIPELINE" "${SUB}/bin/$(basename "$PIPELINE")"
for f in twist_array_task.sh twist_array_finalize.sh profile_monitor.sh profile_summary.sh sacct_report.sh stage_estimates.sh; do
    cp "${HERE}/${f}" "${SUB}/bin/${f}"
done
printf '%s\n' "${SELECTED[@]}" > "${SUB}/samples.list"
cp "$SAMPLE_SHEET" "${SUB}/sample_sheet.original.txt"
# FASTQ size per sample, for stage_estimates.sh after the run (hours per GB)
for s in "${SELECTED[@]}"; do [[ -n "${FQ_BYTES[$s]:-}" ]] && printf '%s\t%s\n' "$s" "${FQ_BYTES[$s]}"; done > "${SUB}/fastq_sizes.tsv"

if [[ "$SINGLE_JOB" == true ]]; then
    RUN_STAGES=(all); FINAL_STAGE="all"
else
    RUN_STAGES=("${STAGES[@]}"); FINAL_STAGE="post"
fi
{
    printf '# submit_twist_array.sh  %s  (sourced by twist_array_task.sh and twist_array_finalize.sh)\n' "$STAMP"
    printf 'RUN_DIR=%q\n'          "$RUN_DIR"
    printf 'SUB_DIR=%q\n'          "$SUB"
    printf 'PIPELINE=%q\n'         "${SUB}/bin/$(basename "$PIPELINE")"
    printf 'PIPELINE_SOURCE=%q\n'  "$PIPELINE"
    printf 'BIN_DIR=%q\n'          "${SUB}/bin"
    printf 'SAMPLES_FILE=%q\n'     "${SUB}/samples.list"
    printf 'CPUS=%q\n'             "$( [[ "$SINGLE_JOB" == true ]] && echo "$CPUS" || echo "${ST_CPUS[post]}" )"
    printf 'MEM=%q\n'              "$MEM"
    printf 'TIME_LIMIT=%q\n'       "$TIME"
    printf 'JAVA_MEM=%q\n'         "$JAVA_MEM"
    printf 'PROFILE=%q\n'          "$PROFILE"
    printf 'PROFILE_INTERVAL=%q\n' "$PROFILE_INTERVAL"
    printf 'JAVA_TOOL_OPTS=%q\n'   "$JAVA_TOOL_OPTS"
    printf 'RUN_SIGNATURE=%q\n'    "$RUN_SIGNATURE"
    printf 'RUN_FILES_ONCE=%q\n'   "$RUN_FILES_ONCE"
    printf 'RUN_STAGES=('; printf ' %q' "${RUN_STAGES[@]}"; printf ' )\n'
    printf 'FINAL_STAGE=%q\n'      "$FINAL_STAGE"
    printf 'STAGE_STOP_trim=03\nSTAGE_STOP_prep=07\nSTAGE_STOP_align=08\nSTAGE_STOP_post=\nSTAGE_STOP_all=\n'
    printf 'PIPELINE_ARGS=('; printf ' %q' "${PIPELINE_ARGS[@]}"; printf ' )\n'
} > "${SUB}/config.bash"
bash -n "${SUB}/config.bash" || die "internal error: ${SUB}/config.bash is not valid bash"

# ------------------------------------------------------------------------------ sbatch
# waves (staged): equal sizes, task index = line in samples.list, so a wave is a range of array indices
WAVES=1
if [[ "$SINGLE_JOB" != true ]] && (( WAVE_SIZE > 0 && WAVE_SIZE < N )); then WAVES=$(( (N + WAVE_SIZE - 1) / WAVE_SIZE )); fi
WAVE_FIRST=() WAVE_LAST=()
_base=$(( N / WAVES )) _rem=$(( N % WAVES )) _i=0
for (( w = 0; w < WAVES; w++ )); do
    _n=$(( _base + (w < _rem ? 1 : 0) ))
    WAVE_FIRST+=("$_i"); WAVE_LAST+=("$(( _i + _n - 1 ))"); _i=$(( _i + _n ))
done
array_spec() { local a="${WAVE_FIRST[$1]}-${WAVE_LAST[$1]}"; (( MAX_RUNNING > 0 )) && a+="%${MAX_RUNNING}"; printf '%s' "$a"; }
ARRAY_SPEC="$(array_spec 0)"
show() { printf '%q ' "$@"; printf '\n'; }
# stage_cmd STAGE CPUS MEM TIME DEPENDENCY ARRAY_SPEC  -> STAGE_CMD   (DEPENDENCY e.g. aftercorr:123, or empty)
stage_cmd() {
    local name="$JOB_NAME"; [[ "$1" != all ]] && name="${JOB_NAME}_$1"
    STAGE_CMD=(sbatch --parsable --array="$6" --job-name="$name" --partition="$PARTITION"
               --nodes=1 --ntasks=1 --cpus-per-task="$2" --mem="$3" --time="$4")
    [[ -n "$5" ]] && STAGE_CMD+=(--dependency="$5" --kill-on-invalid-dep=yes)
    STAGE_CMD+=(--chdir="$RUN_DIR" --output="${RUN_DIR}/slurm_logs/%x_%A_%a.out" --error="${RUN_DIR}/slurm_logs/%x_%A_%a.err"
                "${SBATCH_EXTRA[@]+"${SBATCH_EXTRA[@]}"}"
                "${SUB}/bin/twist_array_task.sh" "${SUB}/config.bash" "$1")
}
fin_cmd() {   # fin_cmd ID[:ID...]  (the finalize job gets them comma-separated)
    FIN_CMD=(sbatch --parsable --dependency="afterany:$1" --kill-on-invalid-dep=yes --job-name="${JOB_NAME}_finalize"
             --partition="$PARTITION" --nodes=1 --ntasks=1 --cpus-per-task=2 --mem="$FIN_MEM" --time="$FIN_TIME"
             --chdir="$RUN_DIR" --output="${RUN_DIR}/slurm_logs/%x_%j.out" --error="${RUN_DIR}/slurm_logs/%x_%j.err"
             "${SBATCH_EXTRA[@]+"${SBATCH_EXTRA[@]}"}"
             "${SUB}/bin/twist_array_finalize.sh" "${SUB}/config.bash" "${1//:/,}")
}

info "submission dir : ${SUB}"
if [[ "$SINGLE_JOB" == true ]]; then
    info "mode           : one job per sample (--single-job)"
    info "tasks          : ${N} (array ${ARRAY_SPEC}); per task ${CPUS} CPUs, ${MEM}, ${TIME}, java-mem ${JAVA_MEM}; profile=${PROFILE}"
    info "reserved       : $(( N * CPUS )) CPU slots in total, at most $(( (MAX_RUNNING > 0 && MAX_RUNNING < N ? MAX_RUNNING : N) * CPUS )) at the same time"
else
    if (( WAVES == 1 )); then
        info "mode           : staged, ${#STAGES[@]} job arrays of ${N} task(s) (array ${ARRAY_SPEC}); java-mem ${JAVA_MEM}; profile=${PROFILE}"
    else
        info "mode           : staged in ${WAVES} waves, ${#STAGES[@]} job arrays per wave; java-mem ${JAVA_MEM}; profile=${PROFILE}"
        info "waves          : $(for (( w = 0; w < WAVES; w++ )); do printf '%d: tasks %s (%d)  ' "$(( w + 1 ))" "${WAVE_FIRST[$w]}-${WAVE_LAST[$w]}" "$(( WAVE_LAST[w] - WAVE_FIRST[w] + 1 ))"; done)"
        info "                 the trim of wave k waits for the align of wave k-1 and the post of wave k-2"
    fi
    info "largest FASTQ  : ${MAX_GB} GB (time limits cover it)${ESTIMATES:+; estimates: ${ESTIMATES}}"
    for st in "${STAGES[@]}"; do
        info "$(printf '  %-6s steps %-6s %3s CPUs  %6s  %11s  (%s)' "$st" \
            "$(case "$st" in trim) echo 01-03 ;; prep) echo 04-07 ;; align) echo 08 ;; post) echo 09-24 ;; esac)" \
            "${ST_CPUS[$st]}" "${ST_MEM[$st]}" "${ST_TIME[$st]}" "${ST_SRC[$st]}")"
    done
fi

# stage_dep STAGE WAVE PREV_ID  -> the --dependency of that stage array (ALIGN_OF / POST_OF: IDs per wave)
declare -A ALIGN_OF=() POST_OF=()
stage_dep() {
    if [[ "$1" != trim ]]; then printf 'aftercorr:%s' "$3"; return; fi
    local d=""
    (( $2 >= 1 )) && d+=":${ALIGN_OF[$(( $2 - 1 ))]}"
    (( $2 >= 2 )) && d+=":${POST_OF[$(( $2 - 2 ))]}"
    [[ -n "$d" ]] && printf 'afterany%s' "$d"
    return 0
}

if [[ "$DRY_RUN" == true ]]; then
    {
        if [[ "$SINGLE_JOB" == true ]]; then
            stage_cmd all "$CPUS" "$MEM" "$TIME" "" "$ARRAY_SPEC"; show "${STAGE_CMD[@]}"; ids="<ARRAY_JOB_ID>"
        else
            ids=""
            for (( w = 0; w < WAVES; w++ )); do
                prev=""; tag=""; (( WAVES > 1 )) && tag="_W$(( w + 1 ))"
                for st in "${STAGES[@]}"; do
                    stage_cmd "$st" "${ST_CPUS[$st]}" "${ST_MEM[$st]}" "${ST_TIME[$st]}" "$(stage_dep "$st" "$w" "$prev")" "$(array_spec "$w")"
                    show "${STAGE_CMD[@]}"
                    prev="<${st^^}${tag}_JOB_ID>"; ids+="${ids:+:}${prev}"
                    [[ "$st" == align ]] && ALIGN_OF[$w]="$prev"
                    [[ "$st" == post ]] && POST_OF[$w]="$prev"
                done
            done
        fi
        if [[ "$FINALIZE" == true ]]; then fin_cmd "$ids"; show "${FIN_CMD[@]}"; fi
    } | tee "${SUB}/sbatch_commands.txt"
    info "--dry-run: nothing submitted (the submission directory was written so you can inspect it)"
    exit 0
fi
command -v sbatch >/dev/null 2>&1 || die "sbatch not found (run this on the cluster login node)"

: > "${SUB}/sbatch_commands.txt"
IDS=()
for (( w = 0; w < WAVES; w++ )); do
    prev=""
    for st in "${RUN_STAGES[@]}"; do
        if [[ "$st" == all ]]; then stage_cmd all "$CPUS" "$MEM" "$TIME" "" "$ARRAY_SPEC"
        else stage_cmd "$st" "${ST_CPUS[$st]}" "${ST_MEM[$st]}" "${ST_TIME[$st]}" "$(stage_dep "$st" "$w" "$prev")" "$(array_spec "$w")"; fi
        _id="$("${STAGE_CMD[@]}")" || die "sbatch (${st}, wave $(( w + 1 ))) failed$( (( ${#IDS[@]} > 0 )) && printf '; already submitted, cancel with: scancel %s' "${IDS[*]}" )"
        _id="${_id%%;*}"
        show "${STAGE_CMD[@]}" >> "${SUB}/sbatch_commands.txt"
        printf '%s\t%s\t%s\n' "$st" "$_id" "$(( w + 1 ))" >> "${SUB}/array_job_ids.tsv"
        info "$(printf 'array %-6s: %s' "$st" "$_id")$( (( WAVES > 1 )) && printf '  (wave %d, tasks %s)' "$(( w + 1 ))" "${WAVE_FIRST[$w]}-${WAVE_LAST[$w]}" )"
        IDS+=("$_id"); prev="$_id"
        [[ "$st" == align ]] && ALIGN_OF[$w]="$_id"
        [[ "$st" == post ]] && POST_OF[$w]="$_id"
    done
done
ARRAY_ID="${IDS[0]}"
_all_ids="$(IFS=:; echo "${IDS[*]}")"
if [[ "$FINALIZE" == true ]]; then
    fin_cmd "$_all_ids"
    FIN_ID="$("${FIN_CMD[@]}")" || die "sbatch (finalize) failed; the array job(s) ${IDS[*]} ARE submitted"
    FIN_ID="${FIN_ID%%;*}"
    show "${FIN_CMD[@]}" >> "${SUB}/sbatch_commands.txt"
    info "finalize job   : ${FIN_ID} (starts when all tasks have ended, whatever their state)"
fi
# a separate file: tasks may already be sourcing config.bash, so it is never appended to
printf '%s\n' "$ARRAY_ID" > "${SUB}/array_job_id"

cat <<EOF

Follow the run:
  squeue -u \$USER -r                                       # one line per task (staged: per stage)
  tail -f ${RUN_DIR}/slurm_logs/<job name>_<array job>_<task>.out
  bash ${SUB}/bin/sacct_report.sh ${IDS[*]}                 # CPU / memory efficiency per task (also while running)
Per sample: ${RUN_DIR}/samples/<SAMPLE>/   (BAMs, qc/, logs/, wrapper_status.tsv, resources/)
Resume or retry failed samples: run the SAME command again with --skip-done (checkpoints skip finished steps).
EOF
