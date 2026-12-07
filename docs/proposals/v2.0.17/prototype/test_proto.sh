#!/usr/bin/env bash
# Tests for proto.sh. No 'set -e' here on purpose: the tests look at exit codes.
H="$(cd "$(dirname "$0")" && pwd)"
P="$H/proto.sh"; R="$H/run.sh"
W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT
pass=0; fail=0
check() { if [[ "$2" == "$3" ]]; then echo "PASS  $1"; pass=$((pass+1)); else echo "FAIL  $1: expected [$3], got [$2]"; fail=$((fail+1)); fi; }
has()   { if grep -qF -- "$3" <<< "$2"; then echo "PASS  $1"; pass=$((pass+1)); else echo "FAIL  $1: [$3] not in output:"; sed 's/^/        /' <<< "$2"; fail=$((fail+1)); fi; }
lockstate() { [[ -d "$1/.pipeline.lock" ]] && echo present || echo gone; }
# wait until a run has written its owner file (Git Bash starts processes slowly; a fixed sleep was not enough)
wait_owner() { local i; for i in $(seq 1 150); do grep -q '^pid' "$1/.pipeline.lock/owner" 2>/dev/null && return 0; sleep 0.1; done; return 1; }
wait_lockdir() { local i; for i in $(seq 1 150); do [[ -d "$1/.pipeline.lock" ]] && return 0; sleep 0.1; done; return 1; }

echo "== FIX 1: run_tool =="
out=$(bash -c "source '$P'; run_tool_old 'BaseRecalibrator' false; echo CONTINUED" 2>&1); rc=$?
has   "v2.0.16 run_tool: the sample continues after a failed tool" "$out" "CONTINUED"
has   "v2.0.16 run_tool: reports exit 0" "$out" "(exit 0)"
check "v2.0.16 run_tool: shell ends with 0" "$rc" "0"
out=$(bash -c "source '$P'; run_tool 'BaseRecalibrator' false; echo CONTINUED" 2>&1); rc=$?
check "new run_tool: the sample stops (no CONTINUED)" "$(grep -c CONTINUED <<< "$out")" "0"
has   "new run_tool: reports exit 1" "$out" "(exit 1)"
check "new run_tool: shell ends with the tool's status" "$rc" "1"
out=$(bash -c "source '$P'; run_tool 'tool' bash -c 'exit 3'; echo CONTINUED" 2>&1); rc=$?
check "new run_tool: keeps exit code 3" "$rc" "3"
has   "new run_tool: reports exit 3" "$out" "(exit 3)"
out=$(bash -c "source '$P'; if run_tool 'FastQC' false; then echo MARKED; else warn 'FastQC failed -- will retry on re-run'; fi; echo AFTER" 2>&1); rc=$?
has   "new run_tool, non-fatal call site: the sample continues" "$out" "AFTER"
check "new run_tool, non-fatal call site: no checkpoint" "$(grep -c MARKED <<< "$out")" "0"
out=$(bash -c "source '$P'; run_tool 'tool' true; echo CONTINUED" 2>&1); rc=$?
has   "new run_tool: success path unchanged" "$out" "CONTINUED"
check "new run_tool: success returns 0" "$rc" "0"

echo "== FIX 2: output-directory lock =="
D="$W/out1"
bash "$R" "$D" hold 3 > "$W/a.log" 2>&1 & A=$!
sleep 1
out=$(bash "$R" "$D" ok 2>&1); rc=$?
check "a second run in the same output dir is refused" "$rc" "1"
has   "the refusal says the first run is still running" "$out" "the process is running"
wait "$A"; rcA=$?
check "the first run ends normally" "$rcA" "0"
check "lock removed at a normal exit" "$(lockstate "$D")" "gone"
out=$(bash "$R" "$D" ok 2>&1); rc=$?
check "a new run after the first one has finished is accepted" "$rc" "0"

D="$W/out2"
out=$(bash "$R" "$D" subshell 2>&1)
has   "sample subshells that exit do not remove the lock" "$out" "LOCK_AFTER_SUBSHELLS=present"
check "lock removed after the run" "$(lockstate "$D")" "gone"

D="$W/out3"
out=$(bash "$R" "$D" die 2>&1); rc=$?
check "die: exit status 1" "$rc" "1"
check "die: lock removed" "$(lockstate "$D")" "gone"

D="$W/out4"
bash "$R" "$D" hold 30 > "$W/term.log" 2>&1 & A=$!
wait_owner "$D"; kill -TERM "$A"; wait "$A"; rcA=$?
check "SIGTERM (scancel, time limit): exit status 143" "$rcA" "143"
check "SIGTERM: lock removed" "$(lockstate "$D")" "gone"

# SIGTERM after mkdir but before the owner file is written (hostname made slow to open that window)
D="$W/out4b"
( hostname() { sleep 4; command hostname; }; export -f hostname; exec bash "$R" "$D" hold 30 ) > "$W/term2.log" 2>&1 & A=$!
wait_lockdir "$D"; owner_then="$( [[ -s "$D/.pipeline.lock/owner" ]] && echo written || echo "not written" )"
kill -TERM "$A"; wait "$A"; rcA=$?
check "SIGTERM before the owner file exists: the window was hit" "$owner_then" "not written"
check "SIGTERM before the owner file exists: exit status 143" "$rcA" "143"
check "SIGTERM before the owner file exists: lock removed" "$(lockstate "$D")" "gone"

D="$W/out5"
bash "$R" "$D" hold 30 > "$W/kill.log" 2>&1 & A=$!
wait_owner "$D"; kill -KILL "$A"; wait "$A" 2>/dev/null
check "SIGKILL: the lock stays behind (no trap can run)" "$(lockstate "$D")" "present"
out=$(bash "$R" "$D" ok 2>&1); rc=$?
check "lock of a process that no longer exists (same host): removed, run accepted" "$rc" "0"
has   "... with a warning that names the reason" "$out" "the process no longer exists"

S="$W/stub"; mkdir -p "$S"
printf '#!/usr/bin/env bash\ncat "$(dirname "$0")/sacct_state" 2>/dev/null\n' > "$S/sacct"; chmod +x "$S/sacct"
mk_lock() { mkdir -p "$1/.pipeline.lock"; printf 'host\t%s\npid\t%s\njob\t%s\nstarted\t%s\n' "$2" "$3" "$4" "2026-12-05T08:00:00" > "$1/.pipeline.lock/owner"; }

D="$W/out6"; mk_lock "$D" nb-node-a03 4242 9258116
echo RUNNING > "$S/sacct_state"
out=$(PATH="$S:$PATH" SLURM_JOB_ID=9258124 bash "$R" "$D" ok 2>&1); rc=$?
check "owner job RUNNING (sacct), other node: refused" "$rc" "1"
has   "... reason shown" "$out" "sacct says RUNNING"
echo "CANCELLED by 12345" > "$S/sacct_state"
out=$(PATH="$S:$PATH" SLURM_JOB_ID=9258124 bash "$R" "$D" ok 2>&1); rc=$?
check "owner job CANCELLED (sacct): lock removed, run accepted" "$rc" "0"
has   "... reason shown" "$out" "sacct says CANCELLED"

D="$W/out7"; mk_lock "$D" nb-node-a03 4242 9258116
: > "$S/sacct_state"
out=$(PATH="$S:$PATH" SLURM_JOB_ID=9258124 bash "$R" "$D" ok 2>&1); rc=$?
check "sacct gives nothing, owner on another node: refused" "$rc" "1"
has   "... reason shown" "$out" "cannot be checked"
out=$(PATH="$S:$PATH" SLURM_JOB_ID=9258124 BREAK_LOCK=true bash "$R" "$D" ok 2>&1); rc=$?
check "--break-lock: lock removed, run accepted" "$rc" "0"
has   "... says so" "$out" "--break-lock"

D="$W/out8"; mk_lock "$D" nb-node-a03 4242 9258116
out=$(PATH="$S:$PATH" SLURM_JOB_ID=9258116 bash "$R" "$D" ok 2>&1); rc=$?
check "same SLURM job id (job requeued): accepted" "$rc" "0"

D="$W/out9"; mkdir -p "$D/.pipeline.lock"
out=$(bash "$R" "$D" ok 2>&1); rc=$?
check "lock without owner file (a run is just starting): refused" "$rc" "1"

D="$W/out10"; mkdir -p "$D"; pids=()
for i in 1 2 3 4 5 6 7 8; do bash "$R" "$D" hold 10 > "$W/race$i.log" 2>&1 & pids+=($!); done
ok=0; for p in "${pids[@]}"; do wait "$p" && ok=$((ok+1)); done
check "8 runs started at the same moment: exactly one gets the lock" "$ok" "1"

echo "passed: $pass  failed: $fail"
