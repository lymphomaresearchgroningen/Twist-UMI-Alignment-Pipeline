#!/usr/bin/env bash
# ==============================================================================
# sacct_report.sh -- reserved versus used CPU and memory per SLURM job / array task (from sacct)
#
#   sacct_report.sh [--tsv FILE] JOBID [JOBID ...]
#
# Works for any job, including the 60-CPU batch jobs of earlier runs, so you can compare old and new.
#   cpu_eff = TotalCPU / (AllocCPUS x Elapsed)      (1.00 = every reserved core busy all the time)
#   mem_eff = MaxRSS / ReqMem                       (MaxRSS as SLURM samples it, highest over the job's steps)
# The TOTAL line sums the reserved and used core-hours over all listed jobs.
# ==============================================================================
set -euo pipefail

TSV=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --tsv) TSV="$2"; shift 2 ;;
        -h|--help) awk 'NR > 2 && /^# ====/ { exit } NR > 2 { sub(/^# ?/, ""); print }' "$0"; exit 0 ;;
        *) break ;;
    esac
done
[[ $# -ge 1 ]] || { echo "usage: sacct_report.sh [--tsv FILE] JOBID [JOBID ...]" >&2; exit 2; }
command -v sacct >/dev/null 2>&1 || { echo "sacct_report.sh: sacct not found (run on the cluster)" >&2; exit 1; }

ids="$(IFS=,; printf '%s' "$*")"
sacct -n -P -j "$ids" --format=JobID,JobName,State,AllocCPUS,ReqMem,ElapsedRaw,TotalCPU,MaxRSS,NodeList \
| awk -F'|' -v tsv="$TSV" '
function mb(s,   n, u) {               # "12345K" "1.5G" "48Gn" "2Gc" "0" -> MB (c = per CPU: multiplied later)
    if (s == "" || s == "0") return 0
    u = s; sub(/^[0-9.]+/, "", u); n = substr(s, 1, length(s) - length(u)) + 0
    u = substr(u, 1, 1)
    if (u == "K") return n / 1024
    if (u == "M" || u == "") return n
    if (u == "G") return n * 1024
    if (u == "T") return n * 1048576
    return n / 1048576                 # bytes
}
function secs(s,   d, p, k) {         # [D-]HH:MM:SS | MM:SS.mmm -> seconds
    d = 0
    if (index(s, "-")) { d = substr(s, 1, index(s, "-") - 1) + 0; s = substr(s, index(s, "-") + 1) }
    k = split(s, p, ":")
    if (k == 3) return d * 86400 + p[1] * 3600 + p[2] * 60 + p[3]
    if (k == 2) return d * 86400 + p[1] * 60 + p[2]
    return d * 86400 + p[1]
}
{
    id = $1; base = id; dot = index(id, "."); if (dot) base = substr(id, 1, dot - 1)
    rss = mb($8); if (rss > maxrss[base] + 0) maxrss[base] = rss
    if (dot) next
    order[++n] = base
    name[base] = $2; state[base] = $3; cpus[base] = $4 + 0; el[base] = $6 + 0; tcpu[base] = secs($7); node[base] = $9
    rm = $5; per_cpu = (rm ~ /c$/); req[base] = mb(rm) * (per_cpu ? cpus[base] : 1)
}
END {
    printf "%-16s %-28s %-11s %8s %5s %9s %9s %8s %9s %9s %8s  %s\n", "job", "name", "state", "wall_h", "cpus", "cpu_h_res", "cpu_h_use", "cpu_eff", "mem_req_G", "maxrss_G", "mem_eff", "node"
    if (tsv != "") printf "job\tname\tstate\twall_s\tcpus\tcpu_s_reserved\tcpu_s_used\tcpu_eff\tmem_req_mb\tmaxrss_mb\tmem_eff\tnode\n" > tsv
    for (i = 1; i <= n; i++) {
        b = order[i]; res = cpus[b] * el[b]; ce = (res > 0) ? tcpu[b] / res : 0; me = (req[b] > 0) ? maxrss[b] / req[b] : 0
        printf "%-16s %-28s %-11s %8.2f %5d %9.1f %9.1f %8.2f %9.1f %9.1f %8.2f  %s\n", b, substr(name[b], 1, 28), substr(state[b], 1, 11),
               el[b] / 3600, cpus[b], res / 3600, tcpu[b] / 3600, ce, req[b] / 1024, maxrss[b] / 1024, me, node[b]
        if (tsv != "") printf "%s\t%s\t%s\t%d\t%d\t%.0f\t%.0f\t%.3f\t%.0f\t%.0f\t%.3f\t%s\n", b, name[b], state[b], el[b], cpus[b], res, tcpu[b], ce, req[b], maxrss[b], me, node[b] > tsv
        R += res; U += tcpu[b]; if (maxrss[b] > MX) MX = maxrss[b]
    }
    printf "%-16s %-28s %-11s %8s %5s %9.1f %9.1f %8.2f %9s %9.1f\n", "TOTAL", n " job(s)", "", "", "", R / 3600, U / 3600, (R > 0 ? U / R : 0), "", MX / 1024
}'
