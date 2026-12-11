#!/usr/bin/env bash
# ==============================================================================
# twist_array_finalize.sh -- after all array tasks: status table, BAM links, one MultiQC, resource reports
#
#   Submitted by submit_twist_array.sh with --dependency=afterany:<array job(s)>:
#     twist_array_finalize.sh SUBMISSION_DIR/config.bash ARRAY_JOB_ID[,ARRAY_JOB_ID...]   (staged: one per stage)
#   Can also be run by hand on the login node (MultiQC needs the module system).
#
# Covers ALL samples under RUN_DIR/samples/ (a run dir can be filled by several submissions, e.g. a pilot
# first and the rest later), not only those of this submission.
#   RUN_DIR/run_status.tsv            last task result per sample (and its stage) + the final BAM(s); a sample
#                                     is OK when all its steps are done (stage all or post)
#   RUN_DIR/final_bams/               symlinks to every sample's final BAM / VCR BAM and their indexes
#   RUN_DIR/run_info/                 the run files, made once (v2.0.18 pipelines, --run-files-only):
#                                     pipeline_flowchart.md/.html, qc/multiqc_config.yaml, logs/
#   RUN_DIR/multiqc/multiqc_report.html   one report over all samples (older pipelines also leave a report per sample)
#   RUN_DIR/resources/                profile_summary.txt (+ TSV tables), sacct_<first array>.txt and
#                                     stage_estimates.tsv (memory and time per stage, for --estimates next time)
# Exit 1 when a sample of THIS submission did not finish OK.
# ==============================================================================
set -uo pipefail

CONFIG="${1:?usage: twist_array_finalize.sh SUBMISSION_DIR/config.bash [ARRAY_JOB_ID[,ARRAY_JOB_ID...]]}"
# shellcheck source=/dev/null
source "$CONFIG" || { echo "cannot read ${CONFIG}" >&2; exit 2; }
ARRAY_IDS="${2:-${ARRAY_JOB_ID:-}}"
ARRAY_ID="${ARRAY_IDS%%,*}"
: "${RUN_DIR:?}" "${PIPELINE:?}" "${SAMPLES_FILE:?}" "${BIN_DIR:?}"

log() { printf '[finalize %(%H:%M:%S)T] %s\n' -1 "$*"; }
mkdir -p "${RUN_DIR}/resources" "${RUN_DIR}/final_bams" "${RUN_DIR}/multiqc"

# ------------------------------------------------------------------------------ status table
mapfile -t THIS_SUB < "$SAMPLES_FILE"
declare -A IN_SUB=(); for s in "${THIS_SUB[@]}"; do IN_SUB[$s]=1; done
STATUS_TSV="${RUN_DIR}/run_status.tsv"
printf 'sample\tstatus\tstage\texit_code\telapsed_h\thost\tjob\tsame_signature\tin_this_submission\tfinal_bam\tvcr_bam\n' > "$STATUS_TSV"
n_ok=0 n_bad=0 bad_this=()
find "${RUN_DIR}/final_bams" -maxdepth 1 -type l -delete 2>/dev/null || true
shopt -s nullglob
for d in "${RUN_DIR}"/samples/*/; do
    s="$(basename "$d")"
    st="MISSING" rc="" el="" host="" job="" sig="" stage=""
    if [[ -s "${d}wrapper_status.tsv" ]]; then
        # '|' as separator: with IFS=tab, read would merge empty fields. Column 12 (stage) since v2.0.19.
        IFS='|' read -r _end _s st rc el host job _c _m _j sig stage < <(tail -n 1 "${d}wrapper_status.tsv" | awk -F'\t' -v OFS='|' '{ $1 = $1; $12 = $12; print }')
        # staged: elapsed = the last task of each stage, counted back from the last line (queue waits not included)
        el="$(awk -F'\t' 'NR > 1 { n++; e[n] = $5; g[n] = ($12 == "" ? "all" : $12) }
            END { for (i = n; i >= 1; i--) { if (g[i] in seen) break; seen[g[i]] = 1; t += e[i]; if (g[i] == "all" || g[i] == "trim") break }; print t + 0 }' "${d}wrapper_status.tsv")"
    fi
    [[ -n "$stage" ]] || stage="all"
    # OK means all steps done: the last task was OK and ran the last stage (or all steps in one job)
    if [[ "$st" == OK && "$stage" != all && "$stage" != post ]]; then st="STOPPED"; fi
    fb="" vb=""
    for f in "${d}${s}.dedup.bam" "${d}${s}.consensus.bam"; do [[ -s "$f" ]] && fb="$f"; done
    for f in "${d}${s}.dedup.vcr.bam" "${d}${s}.consensus.vcr.bam"; do [[ -s "$f" ]] && vb="$f"; done
    same="no"; [[ "$sig" == "${RUN_SIGNATURE:-}" ]] && same="yes"
    in_sub="no"; [[ -n "${IN_SUB[$s]:-}" ]] && in_sub="yes"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$st" "$( [[ "$st" == MISSING ]] || echo "$stage" )" "$rc" \
        "$( [[ "$el" =~ ^[0-9]+$ ]] && awk -v e="$el" 'BEGIN{printf "%.2f", e/3600}' )" "$host" "$job" "$same" "$in_sub" "$fb" "$vb" >> "$STATUS_TSV"
    if [[ "$st" == OK ]]; then
        n_ok=$(( n_ok + 1 ))
        for f in "${d}${s}".*.bam "${d}${s}".*.bai "${d}${s}".*.bam.bai; do
            [[ -e "$f" ]] && ln -sfn "../samples/${s}/$(basename "$f")" "${RUN_DIR}/final_bams/$(basename "$f")"
        done
    else
        n_bad=$(( n_bad + 1 ))
        [[ "$in_sub" == yes ]] && bad_this+=("$s")
    fi
done
for s in "${THIS_SUB[@]}"; do
    [[ -d "${RUN_DIR}/samples/${s}" ]] || { bad_this+=("$s"); printf '%s\tNOT_STARTED\t\t\t\t\t\t\tyes\t\t\n' "$s" >> "$STATUS_TSV"; }
done
log "samples OK: ${n_ok}, not OK: ${n_bad}; table: ${STATUS_TSV}"
(( ${#bad_this[@]} > 0 )) && log "not OK in this submission: ${bad_this[*]}"

# ------------------------------------------------------------------------------ run files (v2.0.18)
# The flowchart and the MultiQC config describe the whole run: made once here, with the same pipeline arguments
# as the tasks. Non-fatal: without them MultiQC still runs (with the config of a sample, if an older pipeline
# left one, or without a config).
RUN_INFO="${RUN_DIR}/run_info"
if [[ "${RUN_FILES_ONCE:-false}" == true ]]; then
    mkdir -p "$RUN_INFO"
    if bash "$PIPELINE" --run-files-only --output-dir "$RUN_INFO" \
            --sample-sheet "${SUB_DIR}/sample_sheet.original.txt" \
            --parallel-samples 1 --threads "${CPUS:-1}" --java-mem "${JAVA_MEM:-8g}" \
            "${PIPELINE_ARGS[@]+"${PIPELINE_ARGS[@]}"}" > "${RUN_INFO}/run_files.out" 2>&1; then
        log "run files: ${RUN_INFO}/pipeline_flowchart.html, ${RUN_INFO}/qc/multiqc_config.yaml"
    else
        log "run files failed (non-fatal): see ${RUN_INFO}/run_files.out"
    fi
fi

# ------------------------------------------------------------------------------ MultiQC over all samples
# The QC files of a sample are in samples/<S>/qc/<S>/; a per-sample report and its _data dir are left out.
qc_dirs=()
for d in "${RUN_DIR}"/samples/*/qc/*/; do
    case "$(basename "$d")" in multiqc*) continue ;; esac
    qc_dirs+=("$d")
done
cfg_src=""
if [[ -s "${RUN_INFO}/qc/multiqc_config.yaml" ]]; then
    cfg_src="${RUN_INFO}/qc/multiqc_config.yaml"
else
    for f in "${RUN_DIR}"/samples/*/qc/multiqc_config.yaml; do cfg_src="$f"; break; done
fi
if (( ${#qc_dirs[@]} == 0 )); then
    log "MultiQC skipped: no QC directories found"
else
    mod_multiqc="" base_modules=""
    for (( i = 0; i < ${#PIPELINE_ARGS[@]}; i++ )); do
        case "${PIPELINE_ARGS[$i]}" in
            --mod-multiqc)  mod_multiqc="${PIPELINE_ARGS[$((i + 1))]:-}" ;;
            --base-modules) base_modules="${PIPELINE_ARGS[$((i + 1))]:-}" ;;
        esac
    done
    [[ -n "$mod_multiqc" ]] || mod_multiqc="$(sed -n 's/^MOD_MULTIQC="\([^"]*\)".*/\1/p' "$PIPELINE" | head -n 1)"
    [[ -n "$base_modules" ]] || base_modules="$(sed -n 's/^BASE_MODULES="\([^"]*\)".*/\1/p' "$PIPELINE" | head -n 1)"
    if ! declare -f module >/dev/null 2>&1; then
        for _init in /apps/lmod/lmod/init/bash /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash /opt/ohpc/admin/lmod/lmod/init/bash; do
            # shellcheck source=/dev/null
            [[ -f "$_init" ]] && { source "$_init"; break; }
        done
    fi
    cfg="${RUN_DIR}/multiqc/multiqc_config.yaml"
    if [[ -n "$cfg_src" ]]; then
        # the run's MultiQC config (or a sample's, from an older pipeline), with a report_comment for the aggregate
        _rd="${RUN_DIR//\\/\\\\}"; _rd="${_rd//\"/\\\"}"
        awk -v c="report_comment: \"Aggregate of ${#qc_dirs[@]} sample QC folder(s) in ${_rd}; one pipeline run per sample (SLURM array ${ARRAY_ID:-?})\"" \
            '/^report_comment:/ { print c; next } { print }' "$cfg_src" > "$cfg"
    fi
    log "MultiQC over ${#qc_dirs[@]} sample QC folder(s) (module ${mod_multiqc:-?})"
    (
        module purge >/dev/null 2>&1 || true
        # shellcheck disable=SC2086
        [[ -n "$base_modules" ]] && module load $base_modules
        [[ -n "$mod_multiqc" ]] && module load "$mod_multiqc"
        mqc_args=(--outdir "${RUN_DIR}/multiqc" --filename multiqc_report --force)
        [[ -s "$cfg" ]] && mqc_args+=(--config "$cfg")
        multiqc "${mqc_args[@]}" "${qc_dirs[@]}"
    ) > "${RUN_DIR}/multiqc/multiqc.log" 2>&1 \
        && log "MultiQC: ${RUN_DIR}/multiqc/multiqc_report.html" \
        || log "MultiQC failed (non-fatal): see ${RUN_DIR}/multiqc/multiqc.log"
fi

# ------------------------------------------------------------------------------ resources
# The newest profile per sample and label (staged: one per stage, labelled SAMPLE@STAGE). The names are listed
# without a glob: with nullglob, an unmatched glob would leave 'ls' without arguments (it then lists the cwd).
profiles=()
for d in "${RUN_DIR}"/samples/*/; do
    unset _plab; declare -A _plab=()
    while IFS= read -r name; do
        [[ "$name" == profile_*.tsv ]] || continue
        p="${d}resources/${name}"
        lab="$(sed -n 's/^# sample=//p' "$p" | head -n 1)"
        [[ -n "$lab" && -z "${_plab[$lab]:-}" ]] || continue
        _plab[$lab]=1; profiles+=("$p")
    done < <(ls -t "${d}resources" 2>/dev/null || true)
done
if (( ${#profiles[@]} > 0 )); then
    if bash "${BIN_DIR}/profile_summary.sh" --out-dir "${RUN_DIR}/resources/profile_tables" "${profiles[@]}" \
            > "${RUN_DIR}/resources/profile_summary.txt" 2>&1; then
        log "resource profile of ${#profiles[@]} task(s): ${RUN_DIR}/resources/profile_summary.txt"
        # memory and time per stage per GB FASTQ, for --estimates of the next submission
        if bash "${BIN_DIR}/stage_estimates.sh" "$RUN_DIR" > "${RUN_DIR}/resources/stage_estimates.tsv" \
                2> "${RUN_DIR}/resources/stage_estimates.log"; then
            log "stage estimates: ${RUN_DIR}/resources/stage_estimates.tsv (submit_twist_array.sh --estimates)"
        else
            log "stage estimates failed (non-fatal): ${RUN_DIR}/resources/stage_estimates.log"
        fi
    else
        log "profile summary failed (non-fatal): ${RUN_DIR}/resources/profile_summary.txt"
    fi
fi
if [[ -n "$ARRAY_ID" ]] && command -v sacct >/dev/null 2>&1; then
    IFS=',' read -ra _ids <<< "$ARRAY_IDS"
    bash "${BIN_DIR}/sacct_report.sh" --tsv "${RUN_DIR}/resources/sacct_${ARRAY_ID}.tsv" "${_ids[@]}" \
        > "${RUN_DIR}/resources/sacct_${ARRAY_ID}.txt" 2>&1 \
        && log "sacct efficiency (${#_ids[@]} array job(s)): ${RUN_DIR}/resources/sacct_${ARRAY_ID}.txt" \
        || log "sacct report failed (non-fatal)"
fi

(( ${#bad_this[@]} == 0 ))
