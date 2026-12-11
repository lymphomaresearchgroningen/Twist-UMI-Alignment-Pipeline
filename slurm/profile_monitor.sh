#!/usr/bin/env bash
# ==============================================================================
# profile_monitor.sh -- sample CPU, memory and I/O of one process tree (and of its SLURM cgroup)
#
#   profile_monitor.sh --pid PID --out FILE.tsv [--interval SEC] [--log FILE] [--sample NAME]
#
# Runs next to the pipeline (started by twist_array_task.sh) and stops by itself when PID has exited.
# Every SEC seconds it writes one row per process in the tree below PID (kind P) and one row for the
# job's cgroup (kind J, when the cgroup files are readable). It changes nothing in the pipeline and
# reads only /proc, /sys/fs/cgroup and the log named by --log (to know which pipeline step is running).
#
# Columns (tab-separated; lines starting with '#' are metadata):
#   kind epoch step pid ppid tool rss_kb hwm_kb cpu threads rchar wchar
#   P rows: rss_kb = VmRSS, hwm_kb = VmHWM (peak RSS of the process so far, -1 if the kernel does not
#           report it), cpu = utime+stime in clock ticks (cumulative, see '# clk_tck'), threads =
#           number of threads, rchar/wchar = bytes read/written by the process so far (-1 if unreadable).
#   J rows: pid = 0, tool = _cgroup_, rss_kb = anonymous memory of the cgroup (what an OOM kill is about;
#           page cache is NOT included), hwm_kb = peak memory of the cgroup as the kernel reports it
#           (memory.peak / memory.max_usage_in_bytes, INCLUDES page cache; -1 if absent), cpu = CPU time
#           of the cgroup in microseconds (cumulative, includes processes too short-lived to be sampled),
#           threads = number of processes sampled, rchar/wchar = -1.
#   step: the last "======  ... ======" header the pipeline printed (e.g. "Step 08", "Steps 11+12+13D").
#
# Limits: everything is sampled. A process that starts and ends between two samples is missing from the
# P rows (its CPU is still in the J rows); a memory peak between two samples is missed (VmHWM catches it
# per process, not for the sum). Use a safety margin when you size --mem from these numbers.
# Needs bash >= 4.2 (bash 4.4+ reads argument lists exactly; older bash splits them on spaces).
# ==============================================================================
set -u
export LC_ALL=C

PID="" OUT="" INTERVAL=15 STEP_LOG="" SAMPLE=""
usage() { awk 'NR > 2 && /^# ====/ { exit } NR > 2 { sub(/^# ?/, ""); print }' "$0"; }
while [[ $# -gt 0 ]]; do
    case "$1" in
        --pid)      PID="$2";      shift 2 ;;
        --out)      OUT="$2";      shift 2 ;;
        --interval) INTERVAL="$2"; shift 2 ;;
        --log)      STEP_LOG="$2"; shift 2 ;;
        --sample)   SAMPLE="$2";   shift 2 ;;
        -h|--help)  usage; exit 0 ;;
        *) echo "profile_monitor.sh: unknown argument '$1'" >&2; exit 2 ;;
    esac
done
[[ "$PID" =~ ^[0-9]+$ && -n "$OUT" ]] || { usage >&2; exit 2; }
[[ "$INTERVAL" =~ ^[0-9]+$ ]] && (( INTERVAL >= 1 )) || { echo "profile_monitor.sh: --interval must be a whole number >= 1" >&2; exit 2; }
[[ -r "/proc/${PID}/stat" ]] || { echo "profile_monitor.sh: process ${PID} not found in /proc" >&2; exit 1; }

CLK_TCK="$(getconf CLK_TCK 2>/dev/null || echo 100)"
PAGE_KB=$(( $(getconf PAGESIZE 2>/dev/null || echo 4096) / 1024 ))
(( PAGE_KB > 0 )) || PAGE_KB=4
HAVE_MAPFILE_D=false
if (( BASH_VERSINFO[0] > 4 || ( BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] >= 4 ) )); then HAVE_MAPFILE_D=true; fi

# Without --log: the pipeline's stdout, if it is a file (in a SLURM job that is the job's --output file).
if [[ -z "$STEP_LOG" ]]; then
    _fd1="$(readlink "/proc/${PID}/fd/1" 2>/dev/null || true)"
    [[ -n "$_fd1" && -f "$_fd1" ]] && STEP_LOG="$_fd1"
fi

# ------------------------------------------------------------------------------
# cgroup of this job (v2 or v1). The directory is walked up to the job_<id> level when there is one,
# so every step of the job is included.
# ------------------------------------------------------------------------------
CG_MODE="none" CG_MEM_DIR="" CG_CPU_DIR=""
_cg_up_to_job() {
    local d="$1" x="$1"
    while [[ "$x" == /sys/fs/cgroup/* ]]; do
        [[ "${x##*/}" == job_* ]] && { printf '%s' "$x"; return; }
        x="${x%/*}"
    done
    printf '%s' "$d"
}
if [[ -f /sys/fs/cgroup/cgroup.controllers ]]; then
    _p="$(awk -F: '$1=="0"{print $3; exit}' /proc/self/cgroup 2>/dev/null)"
    if [[ -n "$_p" && -r "/sys/fs/cgroup${_p}/memory.current" ]]; then
        CG_MODE="v2"; CG_MEM_DIR="$(_cg_up_to_job "/sys/fs/cgroup${_p}")"; CG_CPU_DIR="$CG_MEM_DIR"
    fi
elif [[ -r /proc/self/cgroup ]]; then
    _pm="$(awk -F: '$2 ~ /(^|,)memory(,|$)/ {print $3; exit}' /proc/self/cgroup 2>/dev/null)"
    _pc="$(awk -F: '$2 ~ /(^|,)cpuacct(,|$)/ {print $2 "\t" $3; exit}' /proc/self/cgroup 2>/dev/null)"
    if [[ -n "$_pm" && -r "/sys/fs/cgroup/memory${_pm}/memory.usage_in_bytes" ]]; then
        CG_MODE="v1"; CG_MEM_DIR="$(_cg_up_to_job "/sys/fs/cgroup/memory${_pm}")"
        if [[ -n "$_pc" ]]; then
            _ctl="${_pc%%$'\t'*}"; _cpath="${_pc#*$'\t'}"
            for _d in "/sys/fs/cgroup/${_ctl}${_cpath}" "/sys/fs/cgroup/cpu,cpuacct${_cpath}" "/sys/fs/cgroup/cpuacct${_cpath}"; do
                [[ -r "${_d}/cpuacct.usage" ]] && { CG_CPU_DIR="$(_cg_up_to_job "$_d")"; break; }
            done
        fi
    fi
fi

# J-row values: CG_ANON_KB, CG_PEAK_KB, CG_CPU_US (-1 = unknown)
cg_read() {
    CG_ANON_KB=-1; CG_PEAK_KB=-1; CG_CPU_US=-1
    local k v _ f
    case "$CG_MODE" in
        v2)
            # (2>/dev/null before '<': a file that vanished must not print an error)
            while read -r k v _; do [[ "$k" == anon ]] && { CG_ANON_KB=$(( v / 1024 )); break; }; done 2>/dev/null < "${CG_MEM_DIR}/memory.stat"
            if [[ -r "${CG_MEM_DIR}/memory.peak" ]]; then read -r v 2>/dev/null < "${CG_MEM_DIR}/memory.peak" && [[ "$v" =~ ^[0-9]+$ ]] && CG_PEAK_KB=$(( v / 1024 )); fi
            while read -r k v _; do [[ "$k" == usage_usec ]] && { CG_CPU_US="$v"; break; }; done 2>/dev/null < "${CG_CPU_DIR}/cpu.stat"
            ;;
        v1)
            local rss=-1 trss=-1
            while read -r k v _; do
                case "$k" in total_rss) trss="$v" ;; rss) rss="$v" ;; esac
            done 2>/dev/null < "${CG_MEM_DIR}/memory.stat"
            if (( trss >= 0 )); then CG_ANON_KB=$(( trss / 1024 )); elif (( rss >= 0 )); then CG_ANON_KB=$(( rss / 1024 )); fi
            f="${CG_MEM_DIR}/memory.max_usage_in_bytes"
            if [[ -r "$f" ]]; then read -r v 2>/dev/null < "$f" && [[ "$v" =~ ^[0-9]+$ ]] && CG_PEAK_KB=$(( v / 1024 )); fi
            if [[ -n "$CG_CPU_DIR" ]]; then read -r v 2>/dev/null < "${CG_CPU_DIR}/cpuacct.usage" && [[ "$v" =~ ^[0-9]+$ ]] && CG_CPU_US=$(( v / 1000 )); fi
            ;;
    esac
}

# ------------------------------------------------------------------------------
# Step label: the last "======  ...  ======" header in STEP_LOG.
#   "======  [S1] Step 08 -- bwa-mem2 mem + samtools sort  ======"  ->  "Step 08"
#   "======  Twist UMI Preprocessing Pipeline  v2.0.16  ======"     ->  "setup"
#   "======  SAMPLE: S1  [mode=dedup ...]  ======"                   ->  "sample-start"
# ------------------------------------------------------------------------------
STEP="setup"
update_step() {
    [[ -n "$STEP_LOG" && -r "$STEP_LOG" ]] || return 0
    local h
    h="$(grep -a '^======  ' "$STEP_LOG" 2>/dev/null | tail -n 1)" || true
    [[ -n "$h" ]] || return 0
    h="${h#======  }"; h="${h%%  ======*}"
    if [[ "$h" == \[*\]\ * ]]; then h="${h#*\] }"; fi
    h="${h%% -- *}"
    case "$h" in
        "SAMPLE: "*)                        h="sample-start" ;;
        "Twist UMI Preprocessing Pipeline"*) h="setup" ;;
    esac
    h="${h//$'\t'/ }"
    STEP="$h"
}

# ------------------------------------------------------------------------------
# Tool label from the argument list in LA (sets TOOL)
# ------------------------------------------------------------------------------
LA=()
TOOL=""
_camel_after() {   # _camel_after INDEX : first CamelCase word (a tool name) after LA[INDEX]
    local i
    for (( i = $1 + 1; i < ${#LA[@]}; i++ )); do
        if [[ "${LA[$i]}" =~ ^[A-Z][A-Za-z0-9]+$ ]]; then printf '%s' "${LA[$i]}"; return; fi
    done
    printf '?'
}
label_args() {
    local a0="${LA[0]##*/}" a i n=${#LA[@]}
    case "$a0" in
        java|java.exe)
            for (( i = 1; i < n; i++ )); do
                a="${LA[$i]}"
                case "$a" in
                    *picard*.jar)                          TOOL="picard:$(_camel_after "$i")"; return ;;
                    *fgbio*.jar)                           TOOL="fgbio:$(_camel_after "$i")";  return ;;
                    *gatk*.jar|*GenomeAnalysisTK*.jar|org.broadinstitute.hellbender.Main)
                                                           TOOL="gatk:$(_camel_after "$i")";   return ;;
                    uk.ac.babraham.FastQC.*)               TOOL="fastqc"; return ;;
                esac
            done
            TOOL="java" ;;
        python*|perl*)
            TOOL="$a0"
            for (( i = 1; i < n; i++ )); do
                a="${LA[$i]}"
                [[ "$a" == -* ]] && continue
                a="${a##*/}"; a="${a%.py}"; a="${a%.pl}"
                TOOL="$a"; break
            done ;;
        samtools)               TOOL="samtools:${LA[1]:-}" ;;
        bwa-mem2*)              TOOL="bwa-mem2:${LA[1]:-}" ;;
        bwa)                    TOOL="bwa:${LA[1]:-}" ;;
        awk|gawk|mawk)
            TOOL="awk"
            for (( i = 1; i < n - 1; i++ )); do
                if [[ "${LA[$i]}" == "-f" ]]; then a="${LA[$((i + 1))]##*/}"; TOOL="awk:${a%.awk}"; break; fi
            done ;;
        bash|sh|-bash)          TOOL="shell" ;;
        "")                     TOOL="?" ;;
        *)                      TOOL="$a0" ;;
    esac
}

read_cmdline() {   # read_cmdline PID COMM -> LA
    LA=()
    if [[ "$HAVE_MAPFILE_D" == true ]]; then
        mapfile -d '' -t LA 2>/dev/null < "/proc/$1/cmdline" || LA=()
    else
        local s
        s="$(tr '\0' ' ' 2>/dev/null < "/proc/$1/cmdline")" || s=""
        local IFS=' '; set -f; LA=( $s ); set +f
    fi
    (( ${#LA[@]} > 0 )) || LA=("$2")
}

# ------------------------------------------------------------------------------
# One sample
# ------------------------------------------------------------------------------
declare -A TOOL_CACHE=()
NOW=0
tick() {
    printf -v NOW '%(%s)T' -1
    update_step
    local f line p rest pp comm
    local -A PPID_OF=() STAT_OF=() COMM_OF=() KIDS=()
    for f in /proc/[0-9]*/stat; do
        { read -r line < "$f"; } 2>/dev/null || continue
        p="${line%% *}"
        rest="${line##*) }"
        comm="${line#*\(}"; comm="${comm%\)*}"
        pp="${rest#* }"; pp="${pp%% *}"
        PPID_OF[$p]="$pp"; STAT_OF[$p]="$rest"; COMM_OF[$p]="$comm"
        KIDS[$pp]+=" $p"
    done
    [[ -n "${STAT_OF[$PID]:-}" ]] || return 1

    local -a queue=("$PID") tree=()
    local q k
    while (( ${#queue[@]} > 0 )); do
        q="${queue[0]}"; queue=("${queue[@]:1}")
        tree+=("$q")
        for k in ${KIDS[$q]:-}; do queue+=("$k"); done
    done

    local buf=""
    local -a F=()
    local cpu threads rss hwm rch wch start key kk vv _x
    for p in "${tree[@]}"; do
        set -f; F=( ${STAT_OF[$p]} ); set +f
        # after "pid (comm) ": 0 state, 1 ppid, ... 11 utime, 12 stime, 17 num_threads, 19 starttime, 21 rss(pages)
        cpu=$(( ${F[11]:-0} + ${F[12]:-0} )); threads="${F[17]:--1}"; start="${F[19]:-0}"
        rss=-1; hwm=-1
        while read -r kk vv _x; do
            case "$kk" in VmRSS:) rss="$vv" ;; VmHWM:) hwm="$vv" ;; esac
        done 2>/dev/null < "/proc/${p}/status"
        (( rss >= 0 )) || rss=$(( ${F[21]:-0} * PAGE_KB ))
        rch=-1; wch=-1
        if [[ -r "/proc/${p}/io" ]]; then
            while read -r kk vv; do
                case "$kk" in rchar:) rch="$vv" ;; wchar:) wch="$vv" ;; esac
            done 2>/dev/null < "/proc/${p}/io"
        fi
        key="${p}:${start}"
        TOOL="${TOOL_CACHE[$key]:-}"
        if [[ -z "$TOOL" ]]; then
            read_cmdline "$p" "${COMM_OF[$p]}"
            label_args
            TOOL="${TOOL//[$'\t\n\r']/ }"; TOOL="${TOOL:0:60}"
            # a forked shell may still exec into a tool: only cache what is not a shell
            [[ "$TOOL" != "shell" ]] && TOOL_CACHE[$key]="$TOOL"
        fi
        buf+="P	${NOW}	${STEP}	${p}	${PPID_OF[$p]}	${TOOL}	${rss}	${hwm}	${cpu}	${threads}	${rch}	${wch}"$'\n'
    done
    cg_read
    if [[ "$CG_MODE" != none ]]; then
        buf+="J	${NOW}	${STEP}	0	0	_cgroup_	${CG_ANON_KB}	${CG_PEAK_KB}	${CG_CPU_US}	${#tree[@]}	-1	-1"$'\n'
    fi
    printf '%s' "$buf" >> "$OUT"
    return 0
}

# ------------------------------------------------------------------------------
mkdir -p "$(dirname "$OUT")"
{
    printf '# twist_profile v1\n'
    printf '# sample=%s\n'        "$SAMPLE"
    printf '# host=%s\n'          "$(hostname 2>/dev/null || echo '?')"
    printf '# job_id=%s\n'        "${SLURM_JOB_ID:-}"
    printf '# array_job_id=%s\n'  "${SLURM_ARRAY_JOB_ID:-}"
    printf '# array_task_id=%s\n' "${SLURM_ARRAY_TASK_ID:-}"
    printf '# alloc_cpus=%s\n'    "${SLURM_CPUS_PER_TASK:-}"
    printf '# alloc_mem_mb=%s\n'  "${SLURM_MEM_PER_NODE:-}"
    printf '# interval_s=%s\n'    "$INTERVAL"
    printf '# clk_tck=%s\n'       "$CLK_TCK"
    printf '# cgroup=%s %s\n'     "$CG_MODE" "$CG_MEM_DIR"
    printf '# step_log=%s\n'      "$STEP_LOG"
    printf '# started=%(%Y-%m-%dT%H:%M:%S)T\n' -1
    printf 'kind\tepoch\tstep\tpid\tppid\ttool\trss_kb\thwm_kb\tcpu\tthreads\trchar\twchar\n'
} > "$OUT"

_stop=false
trap '_stop=true' TERM INT
while [[ "$_stop" == false ]] && kill -0 "$PID" 2>/dev/null; do
    tick || break
    sleep "$INTERVAL" & wait $! 2>/dev/null || true
done
# Final cgroup row: the cumulative CPU time of the whole job, short-lived processes included.
cg_read
if [[ "$CG_MODE" != none ]]; then
    printf -v NOW '%(%s)T' -1
    printf 'J\t%s\tend\t0\t0\t_cgroup_\t%s\t%s\t%s\t0\t-1\t-1\n' "$NOW" "$CG_ANON_KB" "$CG_PEAK_KB" "$CG_CPU_US" >> "$OUT"
fi
printf '# ended=%(%Y-%m-%dT%H:%M:%S)T\n' -1 >> "$OUT"
exit 0
