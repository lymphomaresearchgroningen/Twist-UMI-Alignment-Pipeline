# Running the pipeline as SLURM job arrays (one task per sample, one array per stage)

The scripts in `slurm/` run `twist_umi_preprocess.sh` as one array task per sample, each with its own output
directory, plus a profile of CPU, memory and I/O per pipeline step. Since v2.0.19 a sample runs in four stages,
each a job array with its own resources: many cores only where a tool uses them (cutadapt, the aligner), few
cores and more memory for the Java steps. The memory and time per stage can be learned from the profile of an
earlier run. This replaces one 60-CPU / 230 GB job per batch of 24 samples.

## Why one batch job is expensive

These points come from reading the v2.0.16 code. The numbers come from the script's own formulas; they were not
measured on Nibbler.

1. **Most steps use one or two cores.** Only cutadapt (step 03) and the aligner (steps 08 and 16) use all the
   threads of a sample. FastqToSam, ExtractUmis/CopyUmi, SamToFastq, MergeBamAlignment, GroupReadsByUmi,
   MarkDuplicates, the end sweep and the metrics tools are single-threaded or close to it. With
   `--parallel-samples 8` on 60 CPUs each sample gets 7 threads (`60 / 8`), and most of them sit idle outside the
   alignment.
2. **The batch tail.** 24 samples at 8 at a time is three waves. The job keeps all 60 CPUs and 230 GB until its
   last sample finishes, also while fewer than 8 samples are still running.
3. **Large requests wait longer.** The scheduler has to find 60 free cores and 230 GB on one node. Small jobs with
   a realistic `--time` fit into gaps (backfill).
4. **JVM heap.** Without `--java-mem` the heap is derived as `0.6 x (230 GB / 8)` = **17g per JVM**. With
   `--bg-qc` up to four JVMs of one sample run at the same time (post-final metrics). The script's own RAM check
   then estimates about 46 GB per sample, or 368 GB for 8 samples, and warns that 230 GB may not be enough. This
   is an estimate: a JVM only grows to its maximum heap when it needs to (or when garbage collection lets it).
5. **Shared files in `{output-dir}/tmp`.** Every pipeline start rewrites `tmp/umi_canon.awk` and
   `tmp/end_sweep_*.awk`, and runs its self-tests in fixed paths (`rm -rf tmp/end_sweep_selftest`). Two pipeline
   processes in ONE output directory can therefore break each other. This is why the wrapper gives every sample
   its own output directory. The pipeline itself does not have to change for that. Since v2.0.17 the pipeline
   locks its output directory (`{output-dir}/.pipeline.lock`): a second run on the same directory stops at
   start-up. Array tasks are not affected, each has its own directory and therefore its own lock.

## Quick start on Nibbler

```bash
# 0. optional: memory and time per stage from the profile of a run made before v2.0.19
bash slurm/stage_estimates.sh /groups/<group>/tmp02/projects/<old run> > stage_estimates_old.tsv

# 1. pilot: 2-4 samples spread over the FASTQ size range, in stages (the default), with profiling
bash slurm/submit_twist_array.sh \
  --run-dir /groups/<group>/tmp02/projects/<run> --sample-sheet samples.txt --pilot 4 --java-mem 8g \
  [--estimates stage_estimates_old.tsv] -- \
  --input-dir /groups/<group>/.../fastq --reference /groups/<group>/.../hg38.fa \
  --target-bed /groups/<group>/.../panel.bed --mode dedup --vcr --bg-qc --cleanup-intermediate

# 2. when the pilot has finished, read the measurements
less /groups/<group>/tmp02/projects/<run>/resources/profile_summary.txt
cat  /groups/<group>/tmp02/projects/<run>/resources/stage_estimates.tsv

# 3. full run, same run dir and same pipeline arguments; --skip-done leaves out the pilot samples
bash slurm/submit_twist_array.sh \
  --run-dir /groups/<group>/tmp02/projects/<run> --sample-sheet samples.txt --skip-done --java-mem 8g \
  --estimates /groups/<group>/tmp02/projects/<run>/resources/stage_estimates.tsv --max-running 32 \
  -- <same pipeline arguments>
```

- Everything after `--` goes to the pipeline unchanged. The wrapper sets `--output-dir`, `--sample-sheet`,
  `--parallel-samples 1`, `--threads` (= the CPUs of the stage), `--java-mem` and `--stop-after` itself and
  refuses them after `--`.
- `--dry-run` writes the submission directory and prints the `sbatch` commands without submitting.
- `--max-running N` limits how many tasks of ONE array run at the same time (array throttle `%N`). The four
  stage arrays run side by side for different samples, so up to 4 x N tasks can run at once.
- `--single-job` runs every sample as one job with `--cpus` / `--mem` / `--time`, as before v2.0.19. A pipeline
  older than v2.0.19 (`--pipeline`) has no `--stop-after`; the wrapper then switches to `--single-job` itself.
- The run directory must lie under `/groups/<group>/tmp*/`: Nibbler's sbatch rejects jobs whose working
  directory or log files lie elsewhere. The script warns when it does not.
- `--java-mem` sets the heap of every JVM. It should change memory use and spilling to disk, not the records.
  That was not tested here: compare `samtools flagstat` of one pilot sample with an earlier run if you want to
  be sure.

## Stages

| stage | steps | pipeline | CPUs | memory (default) |
| --- | --- | --- | --- | --- |
| trim | 01-03 | `--stop-after 03` | 32 | 8G |
| prep | 04-07 | `--stop-after 07` | 4 | java-mem + 6G |
| align | 08 | `--stop-after 08` | 32 | 32G |
| post | 09-24 | all remaining steps | 4 | 2 x java-mem + 8G |

- The cut points are the places where no background job of the pipeline is running: after the 02+03 block,
  after step 07 (before its background FastQC) and after step 08 (before its background `samtools stats`).
  Every stage is a normal pipeline run in the same output directory: it skips the steps that have a checkpoint
  and stops after its last step. A run without `--stop-after` continues from the checkpoints, so the stages
  together do exactly what one run does.
- Each stage array waits per task for the previous one (`--dependency=aftercorr`): sample *i* starts its next
  stage as soon as its own previous stage ended OK, independent of the other samples. When a stage of a sample
  fails, its later stages do not run (`--kill-on-invalid-dep=yes`). This per-task behaviour is how SLURM
  documents `aftercorr`; it was not tried out with a failing task for this pipeline.
- Each stage waits in the queue again and starts the pipeline again (module loads and start-up self-tests).
- Consensus mode (`--mode consensus`) aligns a second time in steps 14-18, which fall in the post stage with
  4 CPUs. Give that stage more with `--stage post,16`.

### Waves: disk space of a large submission

Between the stages a sample keeps its large intermediate files on disk until step 09, at the start of post:
after prep the unaligned BAM with the UMIs (fgbio writes it with `--compression=1`) and the FASTQs for the
aligner, after align that BAM and the aligned BAM. With `--cleanup-intermediate` each file is removed as soon
as the next step has used it, but only the sample's own stage can do that. Trim and prep are fast and post is
slow, so without a limit nearly every sample of a large submission can be waiting with those files at the same
time. In a batch job at most `--parallel-samples` samples were in progress.

`--wave-size N` splits the samples into waves of about N (equal sizes; a wave is a range of task indices). The
trim of wave k waits until the align of wave k-1 and the post of wave k-2 have ended (`afterany`: also when
tasks failed). At most two waves are in progress, and only one of them before post. Choose N so that two waves
of intermediate files fit on the disk. The sizes of those files are in the "Removed:" lines that
`--cleanup-intermediate` writes in the sample logs of an earlier run (relate them to the FASTQ size of the
sample). A smaller N uses less disk and takes longer.

### Resources per stage

The defaults are assumptions, not measurements: 24:00:00 per stage, memory as in the table. With
`--estimates FILE` (a `stage_estimates.tsv`) the submit script computes memory and time per stage instead:

- memory = highest peak of that stage x 1.25 + 1 GB, at least a floor per stage (trim 2G, prep java-mem + 2G,
  align 8G + 1G per 2 CPUs (at most 18G), post java-mem + 4G);
- time = hours per GB FASTQ x the FASTQ size (R1+R2) of the largest sample of this submission x 1.5 + 0.5 h,
  rounded up to 15 minutes, at least 1 hour.
- an estimate made with a different number of CPUs than requested now is used on the safe side. Made with more
  CPUs: the time grows in proportion (as if every step used all CPUs). Made with fewer CPUs: the memory is not
  lowered below the default, because the threaded tools need more memory with more threads (cutadapt starts a
  worker per core, `samtools sort` takes 768 MB per thread, the aligner needs memory per thread). The time is
  not lowered either. An estimate from a staged run with the same CPUs needs neither correction.

`--stage NAME,CPUS[,MEM[,TIME]]` overrides one stage, e.g. `--stage align,16` or
`--stage post,,40G,12:00:00` (empty fields keep the estimate or default). The submit script prints each value
with its source: default, estimate or `--stage`.

`stage_estimates.tsv` (tab-separated, `#` lines are comments) has one line per stage: `stage`, `hours_per_gb`,
`cpus`, `peak_mem_gb`, `samples`. The finalize job writes it from the profiles of the run
(`<run>/resources/stage_estimates.tsv`); `slurm/stage_estimates.sh RUN_DIR` makes it by hand, also for a run
made before v2.0.19 (one job per sample: the steps of its profile are grouped into the stages). The values are
the highest over the profiled samples, per GB of FASTQ. A run needs profiling (the default) for it.

## What is created

```
<run>/
  samples/<SAMPLE>/            --output-dir of that sample's pipeline run: BAMs, qc/, logs/, tmp/, .checkpoints/
                               (since v2.0.18 no flowchart or MultiQC report per sample: --no-run-files)
  run_info/                    made once by the finalize job (pipeline --run-files-only): pipeline_flowchart.*,
                               qc/multiqc_config.yaml, logs/, run_files.out
  samples/<SAMPLE>/wrapper_status.tsv      one line per task: OK / FAILED / TERMINATED, exit code, run signature,
                                           stage
  samples/<SAMPLE>/resources/profile_<arrayjob>_<task>.tsv (+ .summary.txt); staged: one per stage
  final_bams/                  symlinks to every OK sample's final BAM, VCR BAM and indexes
  multiqc/multiqc_report.html  ONE report over all samples (made by the finalize job)
  resources/                   profile_summary.txt, profile_tables/*.tsv, sacct_<first arrayjob>.txt/.tsv
                               (all stage arrays), stage_estimates.tsv (for --estimates next time)
  run_status.tsv               last result per sample and its stage: OK only when all steps are done; STOPPED
                               when the last task ended OK in an earlier stage (its later stages did not run)
  slurm_logs/                  <job>_<stage>_<arrayjob>_<task>.out/.err and the finalize log
  submissions/<stamp>/         config.bash, samples.list, fastq_sizes.tsv, the sbatch commands,
                               array_job_ids.tsv (stage, job ID, wave), and frozen copies of the pipeline
                               and helper scripts
                               (editing the repo does not affect queued tasks)
```

The final BAM of a sample is `<run>/samples/<SAMPLE>/<SAMPLE>.dedup.bam`; `final_bams/` collects them in one
place for downstream tools.

## Resume and retry

Run the same command again with `--skip-done`. Samples whose last task finished OK with all steps done (stage
post, or one job) and with the **same pipeline script and the same pipeline arguments** are left out (resources
may differ). A sample that stopped in an earlier stage is resubmitted and starts with the stage it had not
finished (the earlier stages find all their checkpoints and end after the start-up checks). Every other sample is
resubmitted, and its checkpoints skip the steps it already finished. If you change a pipeline argument (for
example add `--vcr`), nothing is skipped and every sample brings itself up to date, as with a re-run of the
batch script.

## The profile

`profile_monitor.sh` runs next to each pipeline run (default every 15 s; `--no-profile` switches it off). It
reads only `/proc`, the job's cgroup and the task log, and records per process: tool (e.g.
`picard:MarkDuplicates`, `fgbio:GroupReadsByUmi`, `bwa-mem2:mem`, `samtools:sort`, `awk:umi_canon`), pipeline
step (from the step headers), RSS and peak RSS, CPU time, threads and bytes read and written. It adds a row with
the cgroup's anonymous memory and CPU time when the cgroup files are readable.

`profile_summary.sh` turns one or more profiles into:

- per sample: wall time, CPU hours, average cores, CPU efficiency, the share of time at least half the cores
  were busy, and the memory peak against the request;
- per step and per tool: wall time, CPU, average and peak cores, memory peak, I/O, median and max over samples;
- advice: `--mem` = highest peak + 20 % + 1 GB, `--time` = longest wall time x 1.5.

What it cannot tell you is how much longer a step takes with fewer threads. To decide between, say, 16 and 32
CPUs for the align stage, run the same pilot sample with each (separate run dirs, `--stage align,16`) and
compare the step 08 times. In a staged run each stage has its own profile, labelled `<SAMPLE>@<stage>`.

Limits: everything is sampled, so a process shorter than the interval is missing from the per-tool table (its
CPU time is still in the cgroup total) and a memory peak between two samples can be missed. Page cache is not
counted as memory use (the kernel can drop it). Hence the margin.

## Not built: pipeline changes that would help further (need a go-ahead)

None of these change records; each one would need the usual header block and tests. v2.0.17 fixed `run_tool()`
and added the output-directory lock; v2.0.18 makes the run files (flowchart, MultiQC config and report) once per
run instead of once per sample (`--no-run-files` / `--run-files-only`); v2.0.19 adds `--stop-after` for the
stages above.

1. **One shared output directory for parallel processes**: write the awk programs, the self-test files and the
   interval lists under per-process names. Array tasks could then share one output
   directory like the batch jobs do now. The v2.0.17 lock (one run per output directory) would then have to
   become a lock per sample.
2. **BQSR in parallel per chromosome** (step 10, `--bqsr`): BaseRecalibrator and ApplyBQSR are single-threaded;
   split by interval and merge.
3. **JVM per tool**: a small heap for the metrics tools (2-4g) and the full `--java-mem` only for
   MergeBamAlignment, MarkDuplicates and GroupReadsByUmi; a limit on GC threads (`-XX:ParallelGCThreads`).
4. **Node-local temporary files**: sort spills and `TMP_DIR` on `$TMPDIR` of the node; checkpointed files stay
   on shared storage, so resuming keeps working.
5. **Step timings in the pipeline itself** (start, end, peak memory per step in a MultiQC table), which would
   replace the external profiler.
6. Larger and separate: fewer intermediate files (FastqToSam, UMI extraction and SamToFastq as one stream). That
   changes the structure of the Twist workflow and needs an equivalence test on real data.
