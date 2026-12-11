# Running the pipeline as a SLURM job array (one task per sample)

The scripts in `slurm/` run `twist_umi_preprocess.sh` **unchanged**: one array task per sample, each with its
own output directory, plus a profile of CPU, memory and I/O per pipeline step. Use them to measure what a sample
really needs, and then request that, instead of one 60-CPU / 230 GB job per batch of 24 samples.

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
# 0. baseline: how efficient were the batch jobs of an earlier run? (job IDs from sacct / your SLURM logs)
bash slurm/sacct_report.sh 1234567 1234568

# 1. pilot: 4 samples spread over the FASTQ size range, with generous resources and profiling
bash slurm/submit_twist_array.sh \
  --run-dir /groups/<group>/tmp02/projects/<run> --sample-sheet samples.txt --pilot 4 \
  --cpus 8 --mem 64G --time 24:00:00 --java-mem 8g -- \
  --input-dir /groups/<group>/.../fastq --reference /groups/<group>/.../hg38.fa \
  --target-bed /groups/<group>/.../panel.bed --mode dedup --vcr --bg-qc --cleanup-intermediate

# 2. when the pilot has finished, read the measurements
less /groups/<group>/tmp02/projects/<run>/resources/profile_summary.txt
less /groups/<group>/tmp02/projects/<run>/resources/sacct_<arrayjob>.txt

# 3. full run, same run dir and same pipeline arguments; --skip-done leaves out the pilot samples
bash slurm/submit_twist_array.sh \
  --run-dir /groups/<group>/tmp02/projects/<run> --sample-sheet samples.txt --skip-done \
  --cpus 8 --mem <advice>G --time <advice> --java-mem 8g --max-running 32 -- <same pipeline arguments>
```

- Everything after `--` goes to the pipeline unchanged. The wrapper sets `--output-dir`, `--sample-sheet`,
  `--parallel-samples 1`, `--threads` (= `--cpus`) and `--java-mem` itself and refuses them after `--`.
- `--dry-run` writes the submission directory and prints the two `sbatch` commands without submitting.
- `--max-running N` limits how many tasks run at the same time (array throttle `%N`). With 8 CPUs per task,
  `--max-running 32` uses at most 256 cores.
- The run directory must lie under `/groups/<group>/tmp*/`: Nibbler's sbatch rejects jobs whose working
  directory or log files lie elsewhere. The script warns when it does not.
- `--java-mem` sets the heap of every JVM. It should change memory use and spilling to disk, not the records.
  That was not tested here: compare `samtools flagstat` of one pilot sample with an earlier run if you want to
  be sure.

## What is created

```
<run>/
  samples/<SAMPLE>/            --output-dir of that sample's pipeline run: BAMs, qc/, logs/, tmp/, .checkpoints/
                               (since v2.0.18 no flowchart or MultiQC report per sample: --no-run-files)
  run_info/                    made once by the finalize job (pipeline --run-files-only): pipeline_flowchart.*,
                               qc/multiqc_config.yaml, logs/, run_files.out
  samples/<SAMPLE>/wrapper_status.tsv      one line per task: OK / FAILED / TERMINATED, exit code, run signature
  samples/<SAMPLE>/resources/profile_<arrayjob>_<task>.tsv (+ .summary.txt)
  final_bams/                  symlinks to every OK sample's final BAM, VCR BAM and indexes
  multiqc/multiqc_report.html  ONE report over all samples (made by the finalize job)
  resources/                   profile_summary.txt, profile_tables/*.tsv, sacct_<arrayjob>.txt/.tsv
  run_status.tsv               last result per sample
  slurm_logs/                  <job>_<arrayjob>_<task>.out/.err and the finalize log
  submissions/<stamp>/         config.bash, samples.list, the sbatch commands, and frozen copies of the pipeline
                               and helper scripts (editing the repo does not affect queued tasks)
```

The final BAM of a sample is `<run>/samples/<SAMPLE>/<SAMPLE>.dedup.bam`; `final_bams/` collects them in one
place for downstream tools.

## Resume and retry

Run the same command again with `--skip-done`. Samples whose last task finished OK with the **same pipeline
script and the same pipeline arguments** are left out (resources may differ). Every other sample is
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

What it cannot tell you is how much longer a step takes with fewer threads. To decide between, say, 4, 8 and
16 CPUs per sample, run the same pilot sample with each (separate run dirs) and compare the step 08 times.

Limits: everything is sampled, so a process shorter than the interval is missing from the per-tool table (its
CPU time is still in the cgroup total) and a memory peak between two samples can be missed. Page cache is not
counted as memory use (the kernel can drop it). Hence the margin.

## Not built: pipeline changes that would help further (need a go-ahead)

None of these change records; each one would need the usual header block and tests. v2.0.17 fixed `run_tool()`
and added the output-directory lock; v2.0.18 makes the run files (flowchart, MultiQC config and report) once per
run instead of once per sample (`--no-run-files` / `--run-files-only`).

1. **One shared output directory for parallel processes**: write the awk programs, the self-test files and the
   interval lists under per-process names. Array tasks could then share one output
   directory like the batch jobs do now. The v2.0.17 lock (one run per output directory) would then have to
   become a lock per sample.
2. **Stages with their own resources**: `--stop-after 09` / `--resume-after 09`, so steps 01-09 (cutadapt and the
   aligner: many cores) and 10-24 (Java and QC: few cores, more memory) become two arrays linked with
   `--dependency=aftercorr`. Worth it only if the profile shows that step 08 is a large share of the wall time.
3. **JVM per tool**: a small heap for the metrics tools (2-4g) and the full `--java-mem` only for
   MergeBamAlignment, MarkDuplicates and GroupReadsByUmi; a limit on GC threads (`-XX:ParallelGCThreads`).
4. **Node-local temporary files**: sort spills and `TMP_DIR` on `$TMPDIR` of the node; checkpointed files stay
   on shared storage, so resuming keeps working.
5. **Step timings in the pipeline itself** (start, end, peak memory per step in a MultiQC table), which would
   replace the external profiler.
6. Larger and separate: fewer intermediate files (FastqToSam, UMI extraction and SamToFastq as one stream). That
   changes the structure of the Twist workflow and needs an equivalence test on real data.
