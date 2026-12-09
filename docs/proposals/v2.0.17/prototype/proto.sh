#!/usr/bin/env bash
# Prototype of the two proposed v2.0.17 changes, in isolation (NOT the pipeline).
# Sourced by run.sh / test_proto.sh. Same shell options and logging style as v2.0.16.
set -euo pipefail
IFS=$'\n\t'
LOGFILE="${LOGFILE:-/dev/null}"
_ts()  { date '+%H:%M:%S'; }
log()  { printf '[%s INFO ]  %s\n' "$(_ts)" "$*"; }
warn() { printf '[%s WARN ]  %s\n' "$(_ts)" "$*" >&2; }
error(){ printf '[%s ERROR]  %s\n' "$(_ts)" "$*" >&2; }
die()  { error "$*"; exit 1; }

# ---- v2.0.16 as it is --------------------------------------------------------
run_tool_old() {
    local label="$1"; shift
    log "  -> ${label}"
    if ! "$@" >> "${LOGFILE}" 2>&1; then
        local rc=$?
        error "  FAILED: ${label}  (exit ${rc}) -- see log: ${LOGFILE}"
        return $rc
    fi
}

# ---- FIX 1: keep the tool's exit status ---------------------------------------
run_tool() {
    local label="$1"; shift
    log "  -> ${label}"
    local rc=0
    "$@" >> "${LOGFILE}" 2>&1 || rc=$?
    if (( rc != 0 )); then
        error "  FAILED: ${label}  (exit ${rc}) -- see log: ${LOGFILE}"
        return "$rc"
    fi
}

# ---- FIX 2: one run per output directory --------------------------------------
LOCK_DIR=""
LOCK_PID=""
BREAK_LOCK="${BREAK_LOCK:-false}"

lock_field() { awk -F'\t' -v k="$2" '$1 == k { v = $2 } END { print v }' "$1/owner" 2>/dev/null || true; }

# Prints "alive|reason", "dead|reason" or "unknown|reason" for the run that holds lock dir $1.
lock_owner_state() {
    local d="$1" o_host o_pid o_job st=""
    o_host="$(lock_field "$d" host)"; o_pid="$(lock_field "$d" pid)"; o_job="$(lock_field "$d" job)"
    if [[ -z "$o_host" || -z "$o_pid" ]]; then
        echo "unknown|the lock has no owner information (a run may be starting right now)"; return
    fi
    local who="PID ${o_pid} on ${o_host}${o_job:+, SLURM job ${o_job}}"
    if [[ -n "$o_job" && "$o_job" == "${SLURM_JOB_ID:-}" ]]; then
        echo "dead|${who}: this is the same SLURM job, restarted"; return
    fi
    if [[ -n "$o_job" ]] && command -v sacct >/dev/null 2>&1; then
        st="$(sacct -n -X -P -j "$o_job" -o State 2>/dev/null | awk 'NR == 1 { s = $1 } END { print s }')" || st=""
        case "$st" in
            "") ;;
            PENDING|RUNNING|REQUEUED|RESIZING|SUSPENDED|COMPLETING|CONFIGURING|STOPPED|SIGNALING|STAGE_OUT)
                echo "alive|${who}: sacct says ${st}"; return ;;
            *)  echo "dead|${who}: sacct says ${st}"; return ;;
        esac
    fi
    if [[ "$o_host" == "$(hostname)" ]]; then
        if kill -0 "$o_pid" 2>/dev/null; then echo "alive|${who}: the process is running"
        else echo "dead|${who}: the process no longer exists"; fi
        return
    fi
    echo "unknown|${who}: cannot be checked from $(hostname)"
}

release_output_lock() {
    [[ -n "$LOCK_PID" && "$BASHPID" == "$LOCK_PID" ]] || return 0
    local p; p="$(lock_field "$LOCK_DIR" pid)"
    [[ -z "$p" || "$p" == "$$" ]] && rm -rf "$LOCK_DIR"
    return 0
}

acquire_output_lock() {
    LOCK_DIR="${OUTPUT_DIR}/.pipeline.lock"
    local try state reason
    trap release_output_lock EXIT
    trap 'exit 129' HUP; trap 'exit 130' INT; trap 'exit 143' TERM
    for try in 1 2 3; do
        if mkdir "$LOCK_DIR" 2>/dev/null; then
            LOCK_PID="$BASHPID"
            printf 'host\t%s\npid\t%s\njob\t%s\nstarted\t%s\n' \
                "$(hostname)" "$$" "${SLURM_JOB_ID:-}" "$(date '+%Y-%m-%dT%H:%M:%S')" > "${LOCK_DIR}/owner"
            log "Output directory locked: ${LOCK_DIR}"
            return 0
        fi
        IFS='|' read -r state reason <<< "$(lock_owner_state "$LOCK_DIR")"
        if [[ "$state" == dead || "$BREAK_LOCK" == true ]]; then
            local how=""
            [[ "$state" != dead ]] && how="; removed because --break-lock was given"
            warn "Removing the lock of an earlier run (${reason}${how})"
            BREAK_LOCK=false
            if mv "$LOCK_DIR" "${LOCK_DIR}.stale.$$" 2>/dev/null; then rm -rf "${LOCK_DIR}.stale.$$"; fi
            continue
        fi
        die "Another pipeline run is using ${OUTPUT_DIR} (${reason}). Two runs in one output directory overwrite each other's files. Wait for it to finish, use another --output-dir, or, only if you are sure it is not running, add --break-lock."
    done
    die "Could not lock ${OUTPUT_DIR} after 3 attempts"
}
