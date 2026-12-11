#!/usr/bin/env bash
# ==============================================================================
# submit_twist_array.sh -- run twist_umi_preprocess.sh as a SLURM job array: one task per sample
#
#   bash slurm/submit_twist_array.sh --run-dir DIR --sample-sheet FILE [options] -- PIPELINE ARGUMENTS
#
# Run it on the login node. It submits
#   1. an array job: task i = sample i, each with its own --output-dir DIR/samples/<SAMPLE>,
#      --parallel-samples 1, --threads = --cpus, and (by default) a resource profile of the run;
#   2. a small finalize job (afterany): run status table, final_bams/ symlinks, the run files (flowchart and
#      MultiQC config, made once in DIR/run_info/ with --run-files-only), ONE MultiQC report over all samples
#      in DIR, the cross-sample resource summary and a sacct efficiency report.
# With a pipeline of v2.0.18 or later every task gets --no-run-files, so no sample makes its own flowchart or
# MultiQC report. An older pipeline (--pipeline) has no such options: then every sample makes them, as before.
# The pipeline script itself is not changed; a copy is frozen per submission (DIR/submissions/<stamp>/bin)
# so editing the repo while tasks are queued does not affect them.
#
# Options (defaults in brackets)
#   --run-dir DIR            run directory; on Nibbler it must lie under /groups/<group>/tmp*/  [required]
#   --sample-sheet FILE      one sample ID per line, as for the pipeline                           [required]
#   --pipeline FILE          pipeline script                              [<repo>/twist_umi_preprocess.sh]
#   --cpus N                 CPUs per sample task                                                   [8]
#   --mem SIZE               memory per sample task (sbatch --mem)                                  [48G]
#   --time TIME              time limit per sample task (sbatch --time)                             [24:00:00]
#   --java-mem SIZE          JVM heap per Java tool (pipeline --java-mem)                           [8g]
#   --partition NAME         SLURM partition                                                        [cpu_r6515]
#   --max-running N          at most N tasks at the same time (array throttle %N; 0 = no limit)      [32]
#   --job-name NAME          SLURM job name                                       [twist_<run-dir name>]
#   --no-profile             do not run profile_monitor.sh next to the pipeline
#   --profile-interval SEC   seconds between profile samples                                        [15]
#   --pilot N                submit only N samples spread over the FASTQ size range (smallest ... largest)
#   --skip-done              leave out samples whose last task finished OK with the SAME pipeline script
#                            and the SAME pipeline arguments (resources may differ)
#   --no-finalize            do not submit the finalize job
#   --finalize-mem SIZE      memory of the finalize job (MultiQC over all samples)                  [16G]
#   --finalize-time TIME     time limit of the finalize job                                         [04:00:00]
#   --sbatch-arg ARG         extra sbatch argument for both jobs, repeatable (e.g. --sbatch-arg=--qos=regular)
#   --java-tool-options STR  experimental: export JAVA_TOOL_OPTIONS=STR in every task
#                            (e.g. "-XX:ParallelGCThreads=2"); every JVM then logs "Picked up ..."
#   --dry-run                write the submission directory and print the sbatch commands; submit nothing
#
# Owned by this script, so NOT allowed after '--':
#   --output-dir --sample-sheet --parallel-samples --threads --java-mem --no-run-files --run-files-only
#
# Example
#   bash slurm/submit_twist_array.sh --run-dir /groups/umcg-xxx/tmp02/projects/run42 \
#        --sample-sheet samples.txt --cpus 8 --mem 48G --time 12:00:00 --java-mem 8g -- \
#        --input-dir /groups/.../fastq --reference /groups/.../hg38.fa --target-bed /groups/.../panel.bed \
#        --mode dedup --vcr --bg-qc --cleanup-intermediate
# ==============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"

RUN_DIR="" SAMPLE_SHEET="" PIPELINE="${REPO}/twist_umi_preprocess.sh"
CPUS=8 MEM="48G" TIME="24:00:00" JAVA_MEM="8g" PARTITION="cpu_r6515" MAX_RUNNING=32 JOB_NAME=""
PROFILE=true PROFILE_INTERVAL=15 PILOT=0 SKIP_DONE=false FINALIZE=true FIN_MEM="16G" FIN_TIME="04:00:00"
JAVA_TOOL_OPTS="" DRY_RUN=false
SBATCH_EXTRA=()
PIPELINE_ARGS=()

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
        --cpus)               need_val "$@"; CPUS="$2";              shift 2 ;;
        --mem)                need_val "$@"; MEM="$2";               shift 2 ;;
        --time)               need_val "$@"; TIME="$2";              shift 2 ;;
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
[[ "$MEM" =~ ^[0-9]+[KMGT]?$ ]]            || die "--mem must look like 48G or 49152M"
[[ "$JAVA_MEM" =~ ^[0-9]+[kmgKMG]$ ]]      || die "--java-mem must look like 8g"
(( ${#PIPELINE_ARGS[@]} > 0 )) || die "no pipeline arguments: put them after '--' (at least --input-dir, --reference, --target-bed)"

for a in "${PIPELINE_ARGS[@]}"; do
    case "$a" in
        --output-dir|--output-dir=*|--sample-sheet|--sample-sheet=*|--parallel-samples|--parallel-samples=*|--threads|--threads=*|--java-mem|--java-mem=*)
            die "'${a%%=*}' is set per task by this script; leave it out of the pipeline arguments (use --cpus / --java-mem here)" ;;
        --no-run-files|--run-files-only)
            die "'${a}' is set by this script (tasks: --no-run-files; finalize job: --run-files-only); leave it out of the pipeline arguments" ;;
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

# ------------------------------------------------------------------------------ selection
SELECTED=("${ALL_SAMPLES[@]}")
if [[ "$SKIP_DONE" == true ]]; then
    _keep=() _skipped=0
    for s in "${SELECTED[@]}"; do
        _st="${RUN_DIR}/samples/${s}/wrapper_status.tsv"
        if [[ -s "$_st" ]] && tail -n 1 "$_st" | awk -F'\t' -v sig="$RUN_SIGNATURE" '$3 == "OK" && $11 == sig { ok = 1 } END { exit !ok }'; then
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

# ------------------------------------------------------------------------------ submission directory
STAMP="$(date '+%Y%m%d_%H%M%S')"
SUB="${RUN_DIR}/submissions/${STAMP}"
_k=1; while [[ -e "$SUB" ]]; do _k=$(( _k + 1 )); SUB="${RUN_DIR}/submissions/${STAMP}_${_k}"; done
mkdir -p "${SUB}/bin" "${RUN_DIR}/samples" "${RUN_DIR}/slurm_logs"
cp "$PIPELINE" "${SUB}/bin/$(basename "$PIPELINE")"
for f in twist_array_task.sh twist_array_finalize.sh profile_monitor.sh profile_summary.sh sacct_report.sh; do
    cp "${HERE}/${f}" "${SUB}/bin/${f}"
done
printf '%s\n' "${SELECTED[@]}" > "${SUB}/samples.list"
cp "$SAMPLE_SHEET" "${SUB}/sample_sheet.original.txt"

{
    printf '# submit_twist_array.sh  %s  (sourced by twist_array_task.sh and twist_array_finalize.sh)\n' "$STAMP"
    printf 'RUN_DIR=%q\n'          "$RUN_DIR"
    printf 'SUB_DIR=%q\n'          "$SUB"
    printf 'PIPELINE=%q\n'         "${SUB}/bin/$(basename "$PIPELINE")"
    printf 'PIPELINE_SOURCE=%q\n'  "$PIPELINE"
    printf 'BIN_DIR=%q\n'          "${SUB}/bin"
    printf 'SAMPLES_FILE=%q\n'     "${SUB}/samples.list"
    printf 'CPUS=%q\n'             "$CPUS"
    printf 'MEM=%q\n'              "$MEM"
    printf 'TIME_LIMIT=%q\n'       "$TIME"
    printf 'JAVA_MEM=%q\n'         "$JAVA_MEM"
    printf 'PROFILE=%q\n'          "$PROFILE"
    printf 'PROFILE_INTERVAL=%q\n' "$PROFILE_INTERVAL"
    printf 'JAVA_TOOL_OPTS=%q\n'   "$JAVA_TOOL_OPTS"
    printf 'RUN_SIGNATURE=%q\n'    "$RUN_SIGNATURE"
    printf 'RUN_FILES_ONCE=%q\n'   "$RUN_FILES_ONCE"
    printf 'PIPELINE_ARGS=('; printf ' %q' "${PIPELINE_ARGS[@]}"; printf ' )\n'
} > "${SUB}/config.bash"
bash -n "${SUB}/config.bash" || die "internal error: ${SUB}/config.bash is not valid bash"

# ------------------------------------------------------------------------------ sbatch
ARRAY_SPEC="0-$(( N - 1 ))"; (( MAX_RUNNING > 0 )) && ARRAY_SPEC+="%${MAX_RUNNING}"
ARRAY_CMD=(sbatch --parsable --array="$ARRAY_SPEC" --job-name="$JOB_NAME" --partition="$PARTITION"
           --nodes=1 --ntasks=1 --cpus-per-task="$CPUS" --mem="$MEM" --time="$TIME"
           --chdir="$RUN_DIR" --output="${RUN_DIR}/slurm_logs/%x_%A_%a.out" --error="${RUN_DIR}/slurm_logs/%x_%A_%a.err"
           "${SBATCH_EXTRA[@]+"${SBATCH_EXTRA[@]}"}"
           "${SUB}/bin/twist_array_task.sh" "${SUB}/config.bash")
fin_cmd() {   # fin_cmd ARRAY_ID
    FIN_CMD=(sbatch --parsable --dependency="afterany:$1" --kill-on-invalid-dep=yes --job-name="${JOB_NAME}_finalize"
             --partition="$PARTITION" --nodes=1 --ntasks=1 --cpus-per-task=2 --mem="$FIN_MEM" --time="$FIN_TIME"
             --chdir="$RUN_DIR" --output="${RUN_DIR}/slurm_logs/%x_%j.out" --error="${RUN_DIR}/slurm_logs/%x_%j.err"
             "${SBATCH_EXTRA[@]+"${SBATCH_EXTRA[@]}"}"
             "${SUB}/bin/twist_array_finalize.sh" "${SUB}/config.bash" "$1")
}
show() { printf '%q ' "$@"; printf '\n'; }

info "submission dir : ${SUB}"
info "tasks          : ${N} (array ${ARRAY_SPEC}); per task ${CPUS} CPUs, ${MEM}, ${TIME}, java-mem ${JAVA_MEM}; profile=${PROFILE}"
info "reserved       : $(( N * CPUS )) CPU slots in total, at most $(( (MAX_RUNNING > 0 && MAX_RUNNING < N ? MAX_RUNNING : N) * CPUS )) at the same time"

if [[ "$DRY_RUN" == true ]]; then
    fin_cmd "<ARRAY_JOB_ID>"
    { show "${ARRAY_CMD[@]}"; [[ "$FINALIZE" == true ]] && show "${FIN_CMD[@]}"; } | tee "${SUB}/sbatch_commands.txt"
    info "--dry-run: nothing submitted (the submission directory was written so you can inspect it)"
    exit 0
fi
command -v sbatch >/dev/null 2>&1 || die "sbatch not found (run this on the cluster login node)"

ARRAY_ID="$("${ARRAY_CMD[@]}")" || die "sbatch (array) failed"
ARRAY_ID="${ARRAY_ID%%;*}"
show "${ARRAY_CMD[@]}" > "${SUB}/sbatch_commands.txt"
info "array job      : ${ARRAY_ID}"
if [[ "$FINALIZE" == true ]]; then
    fin_cmd "$ARRAY_ID"
    FIN_ID="$("${FIN_CMD[@]}")" || die "sbatch (finalize) failed; the array job ${ARRAY_ID} IS submitted"
    FIN_ID="${FIN_ID%%;*}"
    show "${FIN_CMD[@]}" >> "${SUB}/sbatch_commands.txt"
    info "finalize job   : ${FIN_ID} (starts when all tasks have ended, whatever their state)"
fi
# a separate file: tasks may already be sourcing config.bash, so it is never appended to
printf '%s\n' "$ARRAY_ID" > "${SUB}/array_job_id"

cat <<EOF

Follow the run:
  squeue -u \$USER -r -j ${ARRAY_ID}                      # one line per task
  tail -f ${RUN_DIR}/slurm_logs/${JOB_NAME}_${ARRAY_ID}_<task>.out
  bash ${SUB}/bin/sacct_report.sh ${ARRAY_ID}               # CPU / memory efficiency per task (also while running)
Per sample: ${RUN_DIR}/samples/<SAMPLE>/   (BAMs, qc/, logs/, wrapper_status.tsv, resources/)
Resume or retry failed samples: run the SAME command again with --skip-done (checkpoints skip finished steps).
EOF
