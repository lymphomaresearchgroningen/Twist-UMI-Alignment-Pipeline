#!/usr/bin/env bash
# ==============================================================================
# twist_array_task.sh -- one SLURM array task = ONE sample through twist_umi_preprocess.sh
#
#   Submitted by submit_twist_array.sh; do not sbatch it by hand:
#     sbatch --array=0-N%M ... twist_array_task.sh SUBMISSION_DIR/config.bash [STAGE]
#
# STAGE: all (default: every step in one job) or, in the staged mode (v2.0.19 pipelines), trim / prep / align /
# post: the task then runs the pipeline with --stop-after 03 / 07 / 08 / (nothing): the steps up to and including
# that one, continuing from the checkpoints of the previous stage.
# Task i takes line i+1 of the submission's samples.list and runs the (unchanged) pipeline with
#   --output-dir RUN_DIR/samples/SAMPLE   one directory per sample: array tasks never share tmp/,
#                                         .checkpoints/, logs/ or the self-test files the pipeline
#                                         writes into {output-dir}/tmp at every start
#   --sample-sheet <that one sample>  --parallel-samples 1  --threads <allocated CPUs>  --java-mem <submission>
#   --no-run-files                    (v2.0.18 pipelines) no flowchart / MultiQC per sample; the finalize job
#                                     makes them once for the run
# plus the pipeline arguments given to submit_twist_array.sh after '--'.
# With profiling on, profile_monitor.sh samples CPU / memory / I/O of the pipeline's process tree.
# Result: one line in RUN_DIR/samples/SAMPLE/wrapper_status.tsv (OK / FAILED / TERMINATED, exit code,
# run signature = pipeline script + pipeline arguments, used by --skip-done; stage, since v2.0.19).
# ==============================================================================
set -uo pipefail

CONFIG="${1:?usage: twist_array_task.sh SUBMISSION_DIR/config.bash [STAGE]}"
STAGE="${2:-all}"
# shellcheck source=/dev/null
source "$CONFIG" || { echo "[twist-array] cannot read ${CONFIG}" >&2; exit 2; }
: "${RUN_DIR:?}" "${PIPELINE:?}" "${SAMPLES_FILE:?}" "${BIN_DIR:?}" "${JAVA_MEM:?}" "${RUN_SIGNATURE:?}"
case "$STAGE" in
    all|trim|prep|align|post) ;;
    *) echo "[twist-array] unknown stage '${STAGE}' (all, trim, prep, align, post)" >&2; exit 2 ;;
esac
_stop_var="STAGE_STOP_${STAGE}"
STOP_AFTER="${!_stop_var:-}"

idx="${SLURM_ARRAY_TASK_ID:?twist_array_task.sh must run as a SLURM array task}"
mapfile -t _SAMPLES < "$SAMPLES_FILE"
if (( idx < 0 || idx >= ${#_SAMPLES[@]} )); then
    echo "[twist-array] task index ${idx} is outside samples.list (${#_SAMPLES[@]} samples)" >&2; exit 2
fi
SAMPLE="${_SAMPLES[$idx]}"
OUT="${RUN_DIR}/samples/${SAMPLE}"
mkdir -p "${OUT}/resources" || { echo "[twist-array] cannot create ${OUT}" >&2; exit 2; }
SHEET="${OUT}/sample_sheet.txt"
printf '%s\n' "$SAMPLE" > "$SHEET"
CPUS="${SLURM_CPUS_PER_TASK:-${CPUS:-8}}"
STATUS="${OUT}/wrapper_status.tsv"
JOBTAG="${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}"

cmd=(bash "$PIPELINE"
     --output-dir "$OUT" --sample-sheet "$SHEET"
     --parallel-samples 1 --threads "$CPUS" --java-mem "$JAVA_MEM")
# v2.0.18: the flowchart and the MultiQC config/report are made once for the run, by the finalize job
[[ "${RUN_FILES_ONCE:-false}" == true ]] && cmd+=(--no-run-files)
# v2.0.19: one stage of the staged mode
[[ -n "$STOP_AFTER" ]] && cmd+=(--stop-after "$STOP_AFTER")
cmd+=("${PIPELINE_ARGS[@]+"${PIPELINE_ARGS[@]}"}")
if [[ -n "${JAVA_TOOL_OPTS:-}" ]]; then export JAVA_TOOL_OPTIONS="$JAVA_TOOL_OPTS"; fi

printf '[twist-array] sample      : %s  (task %s of submission %s)\n' "$SAMPLE" "$idx" "$(basename "$(dirname "$CONFIG")")"
printf '[twist-array] stage       : %s%s\n' "$STAGE" "${STOP_AFTER:+ (--stop-after ${STOP_AFTER})}"
printf '[twist-array] host / job  : %s / %s  (cpus=%s, mem=%s MB, java-mem=%s)\n' \
       "$(hostname 2>/dev/null || echo '?')" "$JOBTAG" "$CPUS" "${SLURM_MEM_PER_NODE:-?}" "$JAVA_MEM"
printf '[twist-array] output dir  : %s\n' "$OUT"
printf '[twist-array] command     :'; printf ' %q' "${cmd[@]}"; printf '\n'
[[ -n "${JAVA_TOOL_OPTIONS:-}" ]] && printf '[twist-array] JAVA_TOOL_OPTIONS=%s\n' "$JAVA_TOOL_OPTIONS"

t0="$(date +%s)"
"${cmd[@]}" &
PIPE_PID=$!

MON_PID="" PROF=""
if [[ "${PROFILE:-false}" == true ]]; then
    PROF="${OUT}/resources/profile_${JOBTAG}.tsv"
    # staged: the profile is labelled SAMPLE@STAGE (stage_estimates.sh splits it again)
    _plabel="$SAMPLE"; [[ "$STAGE" != all ]] && _plabel="${SAMPLE}@${STAGE}"
    mon_args=(--pid "$PIPE_PID" --out "$PROF" --interval "${PROFILE_INTERVAL:-15}" --sample "$_plabel")
    # the task's stdout is the SLURM --output file; the pipeline prints its step headers there
    _stdout="$(readlink "/proc/$$/fd/1" 2>/dev/null || true)"
    [[ -n "$_stdout" && -f "$_stdout" ]] && mon_args+=(--log "$_stdout")
    bash "${BIN_DIR}/profile_monitor.sh" "${mon_args[@]}" &
    MON_PID=$!
    printf '[twist-array] profiling   : every %s s -> %s\n' "${PROFILE_INTERVAL:-15}" "$PROF"
fi

# SLURM sends SIGTERM at the time limit (and on scancel): pass it on, and still write the status line.
TERMINATED=false
_on_term() { TERMINATED=true; echo "[twist-array] termination signal received; stopping the pipeline" >&2; kill -TERM "$PIPE_PID" 2>/dev/null; }
trap _on_term TERM INT

rc=0
while :; do
    wait "$PIPE_PID"; rc=$?
    kill -0 "$PIPE_PID" 2>/dev/null || break      # still there: 'wait' was interrupted by the trap
done
t1="$(date +%s)"
if [[ -n "$MON_PID" ]]; then
    kill -TERM "$MON_PID" 2>/dev/null || true      # it stops by itself as well once the pipeline is gone
    wait "$MON_PID" 2>/dev/null || true
fi

if   [[ "$TERMINATED" == true ]]; then st="TERMINATED"
elif (( rc == 0 ));                then st="OK"
else                                    st="FAILED"; fi
if [[ ! -s "$STATUS" ]]; then
    printf 'end_time\tsample\tstatus\texit_code\telapsed_s\thost\tjob\tcpus\tmem_mb\tjava_mem\tsignature\tstage\n' > "$STATUS"
fi
# column 12 (stage) since v2.0.19; lines without it were written by one job for all steps
printf '%(%Y-%m-%dT%H:%M:%S)T\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' -1 "$SAMPLE" "$st" "$rc" "$(( t1 - t0 ))" \
       "$(hostname 2>/dev/null || echo '?')" "$JOBTAG" "$CPUS" "${SLURM_MEM_PER_NODE:--}" "$JAVA_MEM" "$RUN_SIGNATURE" "$STAGE" >> "$STATUS"
printf '[twist-array] %s  stage=%s  exit=%s  elapsed=%ss\n' "$st" "$STAGE" "$rc" "$(( t1 - t0 ))"

if [[ -n "$PROF" && -s "$PROF" ]]; then
    bash "${BIN_DIR}/profile_summary.sh" "$PROF" > "${PROF%.tsv}.summary.txt" 2>&1 \
        && cat "${PROF%.tsv}.summary.txt" \
        || echo "[twist-array] profile summary failed (non-fatal): ${PROF%.tsv}.summary.txt"
fi
exit "$rc"
