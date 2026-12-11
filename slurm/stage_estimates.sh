#!/usr/bin/env bash
# ==============================================================================
# stage_estimates.sh -- memory and time per stage, per GB of FASTQ, from the resource profile of a finished run
#
#   stage_estimates.sh [--input-dir DIR] RUN_DIR > stage_estimates.tsv
#
# For submit_twist_array.sh --estimates. The finalize job writes RUN_DIR/resources/stage_estimates.tsv itself;
# run this by hand for a run made before v2.0.19 (one job per sample: its profile has the steps, which are
# grouped into the stages here).
#
# Reads RUN_DIR/resources/profile_tables/ (written by profile_summary.sh in the finalize job): samples.tsv and
# <label>.steps.tsv per profiled task. A label is SAMPLE (one job for all steps) or SAMPLE@STAGE (staged).
# FASTQ size per sample (R1+R2): RUN_DIR/submissions/*/fastq_sizes.tsv; for samples not listed there, the
# *_<SAMPLE>_*_R1/R2.fastq.gz in --input-dir (default: --input-dir of the newest submission's config.bash).
#
# Stages: trim = steps 01-03, prep = 04-07, align = 08, post = 09 and later. A staged task counts entirely for its
# stage (start-up included). In a one-job profile the steps are grouped by number; lines without a step number
# (start-up, MultiQC, the summary) are left out.
#
# Output (tab-separated, '#' lines are comments):
#   stage  hours_per_gb  cpus  peak_mem_gb  samples
#   hours_per_gb  highest over the samples of (wall time of the stage / GB of FASTQ)
#   cpus          highest number of CPUs a profiled task of that stage had (submit gives more time when fewer
#                 CPUs are requested, and no less memory than its default when more are requested)
#   peak_mem_gb   highest memory peak of the stage over the samples (page cache not included)
# Samples without a known FASTQ size are left out (listed on stderr).
# ==============================================================================
set -euo pipefail

INPUT_DIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-dir) INPUT_DIR="${2:?--input-dir needs a value}"; shift 2 ;;
        -h|--help)   awk 'NR > 2 && /^# ====/ { exit } NR > 2 { sub(/^# ?/, ""); print }' "$0"; exit 0 ;;
        -*)          echo "stage_estimates.sh: unknown option '$1'" >&2; exit 2 ;;
        *)           break ;;
    esac
done
RUN_DIR="${1:?usage: stage_estimates.sh [--input-dir DIR] RUN_DIR}"
TABLES="${RUN_DIR}/resources/profile_tables"
[[ -s "${TABLES}/samples.tsv" ]] || { echo "stage_estimates.sh: no ${TABLES}/samples.tsv (was the run profiled and finalized?)" >&2; exit 1; }

# ------------------------------------------------------------------------------ FASTQ sizes
SIZES="$(mktemp)"; trap 'rm -f "$SIZES"' EXIT
shopt -s nullglob
for f in "${RUN_DIR}"/submissions/*/fastq_sizes.tsv; do cat "$f"; done >> "$SIZES"
if [[ -z "$INPUT_DIR" ]]; then
    cfgs=("${RUN_DIR}"/submissions/*/config.bash)
    if (( ${#cfgs[@]} > 0 )); then
        INPUT_DIR="$(
            PIPELINE_ARGS=()
            # shellcheck source=/dev/null
            source "${cfgs[${#cfgs[@]}-1]}" >/dev/null 2>&1 || true
            v=""
            for (( i = 0; i < ${#PIPELINE_ARGS[@]}; i++ )); do
                [[ "${PIPELINE_ARGS[$i]}" == --input-dir ]] && v="${PIPELINE_ARGS[$((i + 1))]:-}"
                [[ "${PIPELINE_ARGS[$i]}" == --input-dir=* ]] && v="${PIPELINE_ARGS[$i]#*=}"
            done
            printf '%s' "$v"
        )"
    fi
fi
if [[ -n "$INPUT_DIR" && -d "$INPUT_DIR" ]]; then
    fq_list="$(find "$INPUT_DIR" -maxdepth 1 -type f -name '*.fastq.gz' -printf '%s\t%f\n' 2>/dev/null || true)"
    awk -F'\t' 'NR > 1 { n = $1; sub(/@.*/, "", n); print n }' "${TABLES}/samples.tsv" | sort -u | while IFS= read -r s; do
        b="$(awk -F'\t' -v t="_${s}_" 'index($2, t) && $2 ~ /_R[12]\.fastq\.gz$/ { b += $1 } END { printf "%.0f", b }' <<< "$fq_list")"
        if (( b > 0 )); then printf '%s\t%s\tinput\n' "$s" "$b"; fi
    done >> "$SIZES"
fi

# ------------------------------------------------------------------------------ per stage
awk -F'\t' -v tables="$TABLES" -v run="$RUN_DIR" '
function safe(s) { gsub(/[^A-Za-z0-9._+-]/, "_", s); return s }
function stage_of(step,   n) {
    if (step !~ /^Steps? [0-9][0-9]/) return ""
    n = substr(step, index(step, " ") + 1, 2) + 0
    return (n <= 3) ? "trim" : (n <= 7) ? "prep" : (n == 8) ? "align" : "post"
}
FILENAME == ARGV[1] {   # sizes: sample, bytes[, input]; the submissions win over --input-dir
    if ($3 == "input" && ($1 in bytes)) next
    bytes[$1] = $2; next
}
FNR == 1 { next }        # samples.tsv header
{
    lab = $1; cpus = $6 + 0; base = lab; tstage = ""
    if (index(lab, "@") > 0) { base = substr(lab, 1, index(lab, "@") - 1); tstage = substr(lab, index(lab, "@") + 1) }
    if (!(base in bytes) || bytes[base] <= 0) { nosize[base] = 1; next }
    gbs = bytes[base] / 2^30
    f = tables "/" safe(lab) ".steps.tsv"
    delete w; delete m
    while ((getline line < f) > 0) {
        split(line, c, "\t"); if (c[1] == "step") continue
        # a staged task does only its own stage (the headers of skipped earlier steps last seconds)
        st = (tstage != "" && tstage != "all") ? tstage : stage_of(c[1])
        if (st == "") continue
        w[st] += c[2]; if (c[6] + 0 > m[st]) m[st] = c[6] + 0
    }
    close(f)
    for (st in w) {
        h = w[st] / 3600 / gbs
        if (h > hpg[st]) hpg[st] = h
        if (m[st] / 1048576 > pk[st]) pk[st] = m[st] / 1048576
        if (cpus > cp[st]) cp[st] = cpus
        key = st SUBSEP base; if (!(key in seen)) { seen[key] = 1; ns[st]++ }
    }
}
END {
    for (s in nosize) printf "stage_estimates.sh: no FASTQ size for %s: left out\n", s > "/dev/stderr"
    printf "# twist stage estimates v1, from the profile of %s\n", run
    printf "# per GB of FASTQ (R1+R2); highest over the samples; for submit_twist_array.sh --estimates\n"
    printf "stage\thours_per_gb\tcpus\tpeak_mem_gb\tsamples\n"
    split("trim prep align post", order, " ")
    for (i = 1; i <= 4; i++) { st = order[i]
        if (st in hpg) printf "%s\t%.5f\t%d\t%.2f\t%d\n", st, hpg[st], cp[st], pk[st], ns[st]
    }
}' "$SIZES" "${TABLES}/samples.tsv"
