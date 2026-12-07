# Proposal v2.0.17: stop a sample when a tool fails, and one run per output directory

**Status: built in `twist_umi_preprocess.sh` v2.0.17 (7 December 2026, on Nick's go-ahead). Not run on
Nibbler yet.** The script header (CHANGES IN v2.0.17) is the reference from now on; this file keeps the
reasoning. One change against the proposal, found while testing: the traps are set BEFORE `mkdir`, and the
`EXIT` trap also removes a lock whose `owner` file this run had not written yet. Without that, a SIGTERM
between `mkdir` and writing `owner` left a lock without owner information that only `--break-lock` removed (on
a slow Git Bash start that window was wide enough to hit in the tests).

Neither fix changes records. A run that succeeds in v2.0.16 produces the same BAMs and metrics. What changes is
what happens when something goes wrong.

## WHY

### 1. `run_tool()` loses the exit status of the tool

```bash
run_tool() {
    local label="$1"; shift
    log "  -> ${label}"
    if ! "$@" >> "${LOGFILE}" 2>&1; then
        local rc=$?          # status of '! "$@"', which is 0 here
        error "  FAILED: ${label}  (exit ${rc}) -- see log: ${LOGFILE}"
        return $rc           # returns 0
    fi
}
```

Inside the `then` branch `$?` is the status of the negated command, which is 0. Every failure is therefore
logged as `(exit 0)` and `run_tool` returns 0, so under `set -e` the sample simply goes on to the next line.
Whether it stops depends on a later `check_output` that happens to look for the missing file. Reproduced in
isolation (prototype test: "v2.0.16 run_tool: the sample continues after a failed tool").

Seen on Nibbler in the runs of 4 to 6 December 2026:

- **Batch 4, two samples:** BaseRecalibrator failed (GATK could not start `java`); ApplyBQSR still ran;
  `check_output` on the recalibrated BAM then stopped the sample. The outcome was right, but the log said
  `exit 0` twice and pointed at the wrong step.
- **Batch 5 (two runs in one output directory, see 2):** in four samples a failed BaseRecalibrator/ApplyBQSR or
  `samtools index` was followed by more steps, because a file with the expected name existed (written by the
  other run). Two of them ended with `VCR BAM contains no records`. None of the four is in the list of failed
  samples at the end of the run.

25 calls use `run_tool`. Where they stand today:

| Call sites | Today, when the tool fails | After FIX 1 |
|---|---|---|
| 19 calls followed by `check_output` (cutadapt, FastqToSam, UMI extraction, SamToFastq, MergeBamAlignment, ApplyBQSR, GroupReadsByUmi, metrics in sequential mode, the consensus branch, BedToIntervalList) | continues until the check; passes if a stale or foreign file with that name exists | stops at the failing tool, with its exit status |
| BaseRecalibrator | its recalibration table is never checked; ApplyBQSR runs anyway | stops at BaseRecalibrator |
| `samtools index` of the recalibrated BAM, of the final dedup BAM and of the consensus dedup BAM (3) | not checked: the step's checkpoint is set without an index | stops at the failed index |
| FastQC raw / trimmed without `--bg-qc` (2) | not checked: the checkpoint is set, so FastQC is never retried | non-fatal, as with `--bg-qc`: warning, no checkpoint, retried on the next run |

### 2. Nothing stops a second run in the same output directory

Every pipeline start rewrites shared files in `{output-dir}/tmp` (`umi_canon.awk`, the end-sweep awk
programs, the self-test files, `rm -rf tmp/end_sweep_selftest`). Per sample the temporary names are fixed
(`tmp/<S>/<S>_umi_sort.NNNN.bam`, `tmp/<S>/bg_metrics.log`, the intermediate BAMs), and a sample that finishes
removes its whole `tmp/<S>` directory.

In batch 5 a second job was started by accident on the same output directory while the first was still
running (on another node). In the logs:

- one run removed `tmp/<S>` when its sample finished; 17 s later MarkDuplicates of the other run lost its
  temporary files (`CSPI.tmp…/6.tmp not found`);
- one run's FastqToSam rewrote the unaligned BAM while the other run's CopyUmiFromReadName was reading it
  (`OutOfMemoryError` while parsing it as SAM text);
- samtools sort temporary files collided (`File exists`); `bg_metrics.log` contains picard lines from both
  nodes;
- 14 samples failed; at least 5 more finished with signs of mixed data (13E "templates had no mate record",
  empty VCR BAM, failed index). The whole batch has to be redone.

## FIX 1: `run_tool()` keeps the exit status

```bash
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
```

- A failing tool now ends the sample subshell (`set -e`) with the tool's own status. The sample is reported
  FAILED by the pool as before, no checkpoint is written for that step, and a re-run with the same command and
  `--output-dir` restarts at that step.
- At start-up (BedToIntervalList) a failure stops the whole run, as `check_output` already does today.
- The two sequential FastQC calls become explicitly non-fatal, matching the `--bg-qc` path
  (`bg_wait_all --nonfatal`):

```bash
if run_tool "FastQC (raw)" fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"; then
    ckpt_mark "$SAMPLE" "02_fastqc_raw"
else
    warn "[${SAMPLE}] FastQC raw failed -- will retry on re-run"
fi
```

## FIX 2: one run per output directory

`acquire_output_lock`, called in `main()` right after `mkdir -p "${OUTPUT_DIR}" …` and `LOGFILE=…`, i.e. before
anything is written to `{output-dir}/tmp`, `.checkpoints` or `qc`.

- **Lock:** `mkdir {output-dir}/.pipeline.lock` (atomic, also on shared file systems), with a file `owner`:
  host, PID, `SLURM_JOB_ID`, start time.
- **Release:** an `EXIT` trap in the main shell removes the lock only if this process owns it (`BASHPID` and the
  PID in `owner`), so the sample subshells exiting do not remove it. `TERM`, `INT` and `HUP` traps
  (`exit 143/130/129`, the same statuses as today) make sure the `EXIT` trap also runs on `scancel` and on the
  time limit.
- **Lock already there:** the run checks whether the owner is still alive.
  - alive: `sacct` says the owner's job is PENDING/RUNNING/…, or the owner PID runs on this host → **refuse**:
    `Another pipeline run is using <dir> (PID … on <host>, SLURM job …: sacct says RUNNING). Two runs in one
    output directory overwrite each other's files. Wait for it to finish, use another --output-dir, or, only
    if you are sure it is not running, add --break-lock.`
  - gone: `sacct` says COMPLETED/FAILED/CANCELLED/TIMEOUT/OUT_OF_MEMORY/NODE_FAIL, or the PID no longer exists
    on this host, or the owner is this same SLURM job (requeued) → warning, the old lock is removed, the run
    continues.
  - cannot tell (owner on another node and `sacct` gives nothing; or no `owner` file yet) → refuse.
- **New option `--break-lock`:** remove the existing lock without checking. Only for a lock left by a run that
  is known to be gone.

## UNCHANGED ON PURPOSE

- Records, tools, tool options and step order. A run that succeeds in v2.0.16 gives the same output.
- Checkpoint names, resume behaviour and `--force`.
- Failure handling of the background QC (`--bg-qc`) groups.
- No `--no-lock` switch: two runs in one output directory are not safe in v2.0.16 either (the shared files in
  `tmp/` are rewritten at every start), so there is no working behaviour to switch back to. Runs with
  different output directories, and the SLURM array wrapper (one output directory per sample), are not
  affected.

## KNOWN LIMITS

- A run killed with SIGKILL (node failure, kill after the grace period) cannot remove its lock. The next run
  removes it automatically when it can prove the owner is gone (see above); otherwise it refuses and names
  `--break-lock`.
- Without `sacct`, a lock held by a run on another node can only be removed with `--break-lock`.
- If two new runs find the same stale lock in the same moment, both could remove it and both continue. This
  needs a crashed run plus two starts within about a second; it can be closed by comparing the `owner` file
  before and after removal if it is ever seen.
- A recycled PID on the same host is treated as alive (refuse): the safe side.
- The lock only guards against other pipeline runs, not against files being changed or removed by hand.
- `logs/pipeline_<timestamp>.log` has one-second resolution: a refused run started in the same second as the
  running one writes its refusal into the same log file.

## TESTS

Done on the prototype (`prototype/test_proto.sh`, Windows Git Bash 5, NTFS). Before the build: 37 of 37 checks.
After the build: 40 of 40, run with the functions copied out of `twist_umi_preprocess.sh` v2.0.17 (identical to
`prototype/proto.sh` apart from one comment). The three new checks cover a SIGTERM between `mkdir` and the
`owner` file. The kill tests now wait for the `owner` file instead of a fixed `sleep 1`, and the race test holds
the lock 10 s instead of 2 s: on a slow start the old timings failed for test reasons.

- `run_tool`: the v2.0.16 version continues after a failure and reports `exit 0`; the new version stops the
  sample with the tool's status (1 and 3 tested), reports it, leaves success unchanged, and the non-fatal
  FastQC pattern continues without a checkpoint.
- Lock: a second run is refused while the first runs; the lock is removed at a normal exit, at `die` and at
  SIGTERM (exit 143); exiting sample subshells do not remove it; after SIGKILL it stays and the next run removes
  it (PID gone); with a stub `sacct`: RUNNING → refused, `CANCELLED by …` → removed, no output on another node →
  refused, `--break-lock` → removed, same SLURM job id → accepted; a lock without `owner` → refused; 8 runs
  started at the same moment → exactly one gets the lock.

Status of the to-do list:

1. Done: `bash -n` on the new script. `shellcheck` is not installed locally, so it did not run.
2. Done: the prototype tests against the real functions of the new script (40 of 40).
   Also done: the whole script with inputs that do not exist, so it stops at input validation:
   - no lock: locked, stopped, lock removed;
   - a lock of a live process: refused, nothing written in `tmp/`, `qc/` or `.checkpoints/`, that lock untouched;
   - the same with `--break-lock`: removed with a warning, locked, removed at the exit;
   - a lock of a PID that is gone: removed with a warning.
3. **Not done:** a stub-tool run of the pipeline: a fake `gatk` that exits 1 → the sample stops at step 10
   with `exit 1` and no `10_bqsr` checkpoint; a fake `fastqc` that fails without `--bg-qc` → warning, no
   checkpoint, the sample finishes.
4. **Not done:** on Nibbler: submit the same command twice → the second job stops before writing anything to
   `tmp/`; `scancel` the first → its lock is gone; the next run starts normally.

## What these fixes would have done in December 2026

- Batch 5: the accidental second job would have stopped at start-up, before touching any file, and the first
  run would have finished undisturbed.
- Batch 4: the two samples would have stopped at BaseRecalibrator with GATK's real exit status instead of
  `exit 0` after ApplyBQSR. The outcome (resume from step 10) is the same.

## Seen in the same logs, not part of this proposal

- With `--bg-qc`, loading the R module for the insert-size histogram swaps Java 15 for Java 11 (Lmod:
  "reloaded with a version change"), so CollectInsertSizeMetrics runs on Java 11. It finished in every log
  seen; no change proposed.
