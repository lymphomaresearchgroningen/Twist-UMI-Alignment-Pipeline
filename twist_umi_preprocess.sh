#!/usr/bin/env bash
# ==============================================================================
# twist_umi_preprocess.sh                                              v2.0.19
#
# FASTQ (demultiplexed, PE150) -> consensus OR UMI-aware-deduplicated BAM
# BACKBONE: Twist Bioscience Tech Note DOC-001337 REV 1.0
# AUTHOR:   Nick Veltmaat
#
# CHANGES IN v2.0.19:
#
#   WHY
#     The tools of one sample need very different resources. cutadapt (step 03) and the aligner (step 08) use all the
#     threads they get; FastQC, FastqToSam, the UMI extraction and SamToFastq (steps 04-07) use one or two; 09-24 are
#     mostly single-threaded Java, with several JVMs at the same time under --bg-qc. A job that runs all steps of a
#     sample has to request the most cores and the most memory for its whole wall time, so most of its cores sit
#     idle outside steps 03 and 08. Split into stages, each stage can request what its own tools use.
#
#   CHANGE 1: --stop-after STEP   (new; STEP = 03, 07 or 08)
#     Every sample stops after that step; the run then ends as usual (summary, lock released, exit 0). A later run
#     without --stop-after (or with a later one) skips the finished steps by their checkpoints and goes on, in the
#     same --output-dir. The three points are the places where no background job of the sample is running: after the
#     02+03 block, after step 07 (before the step-07b FastQC starts) and after step 08 (before the background
#     samtools stats of step 08b starts). Any other value stops the run before the output directory is touched.
#
#   CHANGE 2: the UMI mode of step 06 is kept in its checkpoint   (fix)
#     Step 13D gives MarkDuplicates READ_NAME_REGEX=null when the sample's UMIs are in the read header. That mode
#     was set only when step 06 ran in the same run, so a run that resumed after step 06 (a restart, and now every
#     later stage) always used "header": for inline-UMI samples optical-duplicate detection was then switched off.
#     That changes READ_PAIR_OPTICAL_DUPLICATES and ESTIMATED_LIBRARY_SIZE in the markdup metrics, not the records
#     (REMOVE_DUPLICATES=true removes optical and other duplicates alike). Step 06 now writes the mode into its
#     checkpoint file; a resumed run reads it back. A checkpoint of an older version has no mode: then an explicit
#     --umi-mode header/inline is used, and with --umi-mode auto "header" as before, with a warning.
#
#   CHANGE 3: slurm/ runs a sample in four stages   (wrapper, not the pipeline)
#     trim (01-03, --stop-after 03, 32 CPUs), prep (04-07, --stop-after 07, 4 CPUs), align (08, --stop-after 08,
#     32 CPUs), post (09-24, 4 CPUs, more memory): one job array per stage, task i of each stage waiting for task i
#     of the previous one (--dependency=aftercorr). Memory and time per stage come from the profile of an earlier
#     run (stage_estimates.tsv, per GB of FASTQ; --estimates) or from defaults that are assumptions. An estimate
#     made with more CPUs than requested gets proportionally more time; one made with fewer CPUs does not lower
#     the memory below the default (cutadapt, samtools sort and the aligner need more memory with more threads).
#     --wave-size N limits the disk space of a large submission: between the stages a sample keeps its large
#     intermediate files until step 09, so the samples go in waves, and the trim of wave k waits for the align of
#     wave k-1 and the post of wave k-2. --single-job keeps the one-job-per-sample mode. The finalize job reads
#     the stage of every sample's last task: OK means all steps are done. It now picks the newest profile per task
#     label instead of 'ls -t' on a glob, which with nullglob listed the current directory for a sample without a
#     profile.
#
#   UNCHANGED ON PURPOSE
#     Without --stop-after the pipeline runs all steps as in v2.0.18. Records, tools, tool options, step order and
#     the checkpoints themselves (only the content of the step-06 checkpoint file is new). The stages together run
#     the same steps with the same options as one run; only --threads differs per stage, as it can between runs.
#
#   KNOWN LIMITS
#     - Only 03, 07 and 08. Stopping elsewhere would leave a background job running or split a block of steps.
#     - Every stage starts the pipeline again: module loads, input checks and the start-up self-tests per stage.
#     - Without --no-run-files a run with --stop-after makes its MultiQC report over the QC made so far.
#     - Consensus mode aligns a second time in steps 14-18, which fall in the post stage with 4 CPUs (slurm/:
#       --stage post,16).
#     - slurm/: that a failing task cancels only the later stages of its own sample is how SLURM documents
#       aftercorr with --kill-on-invalid-dep; it was not tried out with a failing task here.
#
#   TESTS  (Windows 11, Git Bash, bash 5.3; shellcheck not available)
#     bash -n on this script and the slurm/ scripts. With a stub 'module', fake reference, index, BED and FASTQ files
#     and stub sbatch / sacct / multiqc (102 new checks, all passed; one check corrected for Git Bash, where ln -s
#     makes a copy):
#     - --stop-after 05: stops before the output directory exists. --help lists the option.
#     - a copy of this script with the tools and node checks stubbed, one sample through --stop-after 03, 07, 08 and
#       then a run without it: each stage runs only its own steps, exits 0 and releases the lock; the step-07b and
#       08b background jobs do not start in the stage that stops before them; the aligner runs once; the last run
#       completes. Step 13D gets the UMI mode of step 06 (inline). With a step-06 checkpoint without the mode:
#       --umi-mode auto gives "header" with a warning, --umi-mode inline gives inline. A run without --stop-after
#       runs all steps as before.
#     - slurm/: a staged dry run makes four arrays (32 / 4 / 32 / 4 CPUs) linked with aftercorr and a finalize job
#       with afterany on all four; --cpus in the staged mode, --stop-after after '--', an unknown --stage and --stage
#       with --single-job are refused; --single-job makes one array as before; --estimates (fake values) and --stage
#       give the expected memory and time, also when the estimate was made with other CPU counts; tasks pass
#       --stop-after per stage and record the stage; finalize marks a sample OK only after the post stage (STOPPED
#       and no final_bams link otherwise), runs sacct over all four arrays and makes no profile summary when there
#       are no profiles; --skip-done resubmits a stopped sample. --wave-size: 5 samples in waves of 2 give three
#       waves of 2, 2 and 1 tasks, each trim waiting for the align of the wave before and the post of the wave
#       before that, and a finalize job waiting for all 12 arrays (dry run and with the stub sbatch); a wave size
#       of at least the sample count gives one wave; with --single-job or a non-number it is refused.
#     - stage_estimates.sh on fake profile tables of a staged run and of a one-job run: the expected hours per GB,
#       CPUs and memory peaks; a sample without a FASTQ size is left out; submit accepts its output.
#     - the 66 checks of v2.0.18 pass on this version (version strings updated, staged mode as the default).
#     Not tested: a real run (the tools, Nibbler's module system, records unchanged), SLURM's aftercorr and
#     --kill-on-invalid-dep, and the time limits --estimates computes for real samples.
#
# CHANGES IN v2.0.18:
#
#   WHY
#     A run that is one part of a larger run (the job-array wrapper in slurm/ gives every sample its own --output-dir)
#     made its own copy of the files that describe the whole run: pipeline_flowchart.md/.html, qc/multiqc_config.yaml
#     and a MultiQC report over its own QC. None of them depends on the sample; they are built from the options, the
#     module names and the resolved aligner. The wrapper's finalize job already makes one MultiQC report over all
#     samples. Splitting a sample into jobs per stage (planned) would multiply these copies again.
#
#   CHANGE: --no-run-files and --run-files-only   (new)
#     --no-run-files skips generate_flowchart, generate_multiqc_config and the MultiQC step; everything else runs.
#     --run-files-only runs the start-up up to resolve_aligner (lock, input checks, modules, aligner), writes the
#     flowchart and the MultiQC config into --output-dir and stops: no samples, no interval lists, no self-tests, no
#     MultiQC. The two options exclude each other.
#     slurm/: every array task gets --no-run-files; the finalize job runs --run-files-only once into <run>/run_info/
#     and uses that MultiQC config for the report over all samples.
#
#   UNCHANGED ON PURPOSE
#     Without the new options the pipeline behaves as v2.0.17: a batch run makes its flowchart and MultiQC report.
#     Records, tools, step order, checkpoints and resume. The start-up checks, self-tests and interval lists stay in
#     every run: they test the node the run is on, and array tasks are scheduled independently of each other.
#
#   KNOWN LIMITS
#     - With --run-files-only, "Started" in the flowchart is the moment the run files were made, and the aligner is
#       the one resolved on that node. Every sample log keeps its own start time and aligner.
#     - --run-files-only stops when --input-dir no longer exists: validate_inputs then checks whether samples still
#       need their raw FASTQs, and that output directory has no checkpoints. The finalize job treats it as non-fatal.
#
#   TESTS  (Windows 11, Git Bash, bash 5.3; shellcheck not available)
#     bash -n on this script and the slurm/ scripts. With a stub 'module' and fake reference, index, BED and FASTQ
#     files (66 checks, all passed):
#     - this script with --run-files-only: exit 0; pipeline_flowchart.md/.html and qc/multiqc_config.yaml written, with
#       the given threads and Java heap; no checkpoint files, no interval lists, no RAM check or self-test, no sample,
#       no MultiQC report; lock removed. Both options together: stops before the output directory exists. Without
#       --input-dir: stops at input validation (the known limit), lock removed. --help lists both options.
#     - a copy of this script with the node checks, process_sample and multiqc stubbed: by default the flowchart and
#       the MultiQC config are written and MultiQC is called with that config; with --no-run-files none of the three,
#       both samples still processed.
#     - slurm/: submit refuses both options after '--'; a dry run records that the pipeline supports them (a v2.0.17
#       pipeline: not, with a warning); tasks get --no-run-files only then; finalize writes run_info/ with the tasks'
#       threads and Java heap and gives MultiQC the run's config with the aggregate report_comment; with a v2.0.17
#       pipeline it behaves as before; when --run-files-only fails, finalize logs it and MultiQC runs without a config.
#     Not tested: a real run (the tools, Nibbler's module system, records unchanged).
#
# CHANGES IN v2.0.17:
#
#   WHY
#     1. run_tool() lost the exit status of the tool. Inside 'if ! cmd; then' the value of '$?' is the status of the
#        negation, which is 0, so every failure was logged as "(exit 0)" and run_tool returned 0: under set -e the
#        sample went on to the next line, and whether it stopped depended on a later check_output that happened to
#        look for the missing file. If a file with the expected name already existed (left by an earlier or another
#        run), the check passed and the sample could finish without being listed as failed.
#        Of the 25 run_tool calls, 19 are followed by check_output. BaseRecalibrator (its table), three samtools index
#        calls (recal, dedup final, consensus dedup) and the two FastQC calls without --bg-qc were not checked at all.
#     2. Nothing stopped a second run in the same --output-dir. Every start rewrites the shared files in tmp/ (the awk
#        programs, the self-tests), the per-sample temporary names are fixed, and a sample that finishes removes
#        tmp/{SAMPLE}. Two runs in one directory therefore remove or overwrite each other's temporary files and
#        intermediate BAMs.
#
#   FIX 1: run_tool() KEEPS THE TOOL'S EXIT STATUS
#     A failing tool now ends the sample with the tool's own exit status and "FAILED: <tool> (exit N)" in the sample
#     log. No checkpoint is written for that step, the sample is listed as FAILED at the end of the run, and re-running
#     the same command with the same --output-dir restarts at that step. At start-up (BedToIntervalList) a failure stops
#     the run, as check_output already did.
#     FastQC raw / trimmed without --bg-qc are non-fatal, as they already were with --bg-qc: a warning, no checkpoint,
#     retried on the next run. (Before, their checkpoint was set even when FastQC failed, so it was never retried.)
#
#   FIX 2: ONE RUN PER OUTPUT DIRECTORY                --break-lock   (new)
#     At start-up, before anything is written to tmp/, qc/ or .checkpoints/, the run takes the lock
#     {output-dir}/.pipeline.lock (mkdir is atomic, also on a shared file system) and writes host, PID, SLURM job id and
#     start time into .pipeline.lock/owner. The lock is removed when the run ends: normally, by an error (die), on
#     scancel or the time limit (SIGTERM; the exit status stays 143), on SIGINT and SIGHUP. Only the main shell removes
#     it; the sample subshells do not. The traps are set before mkdir, so a signal between mkdir and writing the owner
#     file also removes the lock (found while testing: without that, such a lock had no owner and needed --break-lock).
#     If the lock is already there:
#       the other run is alive (sacct says its job is PENDING/RUNNING/..., or its PID runs on this host)
#         -> the run stops: "Another pipeline run is using <dir> (...)", with the ways out. Nothing is written.
#       the other run is gone (sacct says COMPLETED/FAILED/CANCELLED/TIMEOUT/OUT_OF_MEMORY/NODE_FAIL/..., its PID no
#       longer exists on this host, or it is this same SLURM job after a requeue)
#         -> a warning, the old lock is removed and the run continues.
#       cannot tell (owner on another node and sacct gives nothing; no owner file yet) -> the run stops.
#     --break-lock removes an existing lock without checking. Only for a lock left by a run that is known to be gone.
#
#   UNCHANGED ON PURPOSE
#     Records, tools, tool options and step order: a run that succeeds in v2.0.16 gives the same output in v2.0.17.
#     Checkpoint names, resume behaviour, --force, and the failure handling of the --bg-qc groups.
#     No switch back: FIX 1 only changes what happens after a tool has already failed, and for FIX 2 there is no working
#     behaviour to return to (two runs in one output directory were never safe). Runs in different output directories,
#     and the SLURM array wrapper (one output directory per sample), are not affected.
#
#   KNOWN LIMITS
#     - SIGKILL (node failure, the kill after the grace period) leaves the lock behind. The next run removes it when
#       sacct or the PID shows the owner is gone; otherwise it stops and names --break-lock.
#     - Without sacct, a lock of a run on another node can only be removed with --break-lock.
#     - Two new runs that find the same stale lock in the same moment could both remove it and both continue (needs a
#       crashed run plus two starts within about a second).
#     - A recycled PID on the same host counts as alive (the run stops): the safe side.
#     - The lock guards against other runs of this script only, not against files changed or removed by hand.
#     - logs/pipeline_<timestamp>.log has one-second resolution: a run refused in the same second as the running one
#       started writes its refusal into that run's log file.
#
#   TESTS  (Windows 11, Git Bash, bash 5.3, NTFS; shellcheck not available)
#     bash -n. The run_tool and lock functions copied out of this script (identical to the prototype apart from one
#     comment) pass the 40 checks of docs/proposals/v2.0.17/prototype/test_proto.sh: the v2.0.16 run_tool continues
#     after a failure and reports "exit 0"; the new one stops with the tool's status (1 and 3), leaves success unchanged,
#     and the non-fatal FastQC pattern continues without a checkpoint. Lock: refused while the first run runs; removed at
#     a normal exit, at die, at SIGTERM (exit 143) and at a SIGTERM between mkdir and the owner file; kept when sample
#     subshells exit; left by SIGKILL and removed by the next run; stub sacct RUNNING -> refused, CANCELLED -> removed,
#     nothing for a run on another node -> refused; --break-lock; the same SLURM job id; no owner file -> refused;
#     8 runs started at the same moment -> exactly one runs.
#     The whole script with inputs that do not exist (it stops at input validation): no lock -> locked, stopped, lock
#     removed; a lock of a live process -> refused, nothing written in tmp/, qc/ or .checkpoints/, that lock untouched;
#     the same with --break-lock -> removed with a warning, locked, removed at the exit; a lock of a PID that is gone ->
#     removed with a warning.
#     Not tested: a run with stub tools (a failing GATK stopping the sample at step 10, a failing FastQC that does not),
#     Nibbler's shared file system across nodes, the real sacct.
#
# CHANGES IN v2.0.16:
#
#   WHY  (IGV dumps of the MNVs that were left after re-running the same samples from scratch with v2.0.15)
#     The proper-pair gate did what it was built for: the sites that were class C1 (mapped junk mate) are gone
#     (KMT2D p69, ARID5B p30). But the v2.0.15 header said "most of the remaining ones are class C1", and that was
#     true only for those two. The other sites:
#       class C2 = PCR copies of ONE molecule with a ragged 5' end (every copy has its own soft-clip, 5-26 bp in the dumps):
#         EP300 (1 UMI pair -> 8 families), CREBBP (3 UMI pairs -> 9 families), KMT2D p5 (1 UMI pair -> 6 families).
#         picard MarkDuplicates and fgbio GroupReadsByUmi key a duplicate set on the UNCLIPPED 5' positions of BOTH
#         reads plus the UMI, so every copy gets its own key and is counted as an independent molecule. The UMI is
#         the same, so no UMI tolerance can merge them: the keys differ in the POSITIONS.
#       not a duplicate problem: EBF1 (5 different UMI pairs = 5 independent molecules, in an A-stretch) and
#         KMT2C (MAPQ 4-57, NM 3-6: mismapping).
#       not decidable from the counts: MAP3K14.
#
#   FIX 1: END-TOLERANT DUPLICATE SWEEP, step 13E     --end-tolerance INT   (default 5 bp; 0 = off)
#                                                     --no-end-sweep        (= --end-tolerance 0)
#     Dedup mode with --umi-edits > 0 (the same condition as the proper-pair gate). After step 13D, on the final BAM:
#     read pairs with the SAME canonical UMI pair on the same contig whose two unclipped 5' ends are BOTH within T
#     bases of each other (single linkage: A-B and B-C merge A, B and C) are ONE molecule. The best pair is kept
#     (highest MAPQ, then fewest clipped 5' bases, then the smallest read name); the others are removed with both
#     mates. --dedup-strands collapse (default): the top and bottom strand of a duplex molecule share one key;
#     keep: one key per strand.
#     Counted but never merged: a mate on another contig, no MC tag, a pair that is not in FR orientation, an N in
#     the UMI, and records that are secondary, supplementary, unmapped or flagged duplicate.
#     How it runs: one pass over read 1 of every pair (the mate comes from PNEXT, flag 0x20 and the MC tag, so no
#     queryname sort is needed) -> sort by UMI pair and ends -> a clustering pass writes the read names to remove ->
#     a second pass writes the BAM without them. Everything is verified (samtools quickcheck, record counts from the
#     indexes) BEFORE the final BAM is replaced. The un-swept BAM is kept as tmp/{SAMPLE}/{SAMPLE}.dedup.pre_endsweep.bam
#     (removed by --cleanup-intermediate and --cleanup); an interrupted replacement is repaired on the next run.
#     The checkpoint 13E_end_sweep stores the settings: the same settings = skipped; other settings = the un-swept BAM
#     is put back first and the sweep is redone (the sample stops, with the ways out, when that BAM is gone).
#     When the BAM changes, the post-final QC (steps 19-22), step 24 and the VCR step (23) are recomputed on it (their
#     markers are cleared); the VCR BAM is made from the swept BAM and its marker records the sweep settings.
#     QC: the MultiQC table {SAMPLE}_endsweep (Templates_scanned, Not_eligible, Merged_molecules, Templates_removed,
#     Templates_removed_pct, Largest_merge, Clipped_5prime_pct_before, Templates_left) and the audit file
#     qc/{SAMPLE}_endsweep_merged_molecules.tsv.gz (every merged molecule: key, ends, kept and removed read names).
#     The flowchart shows steps 13E and 24.
#     What it costs: a real molecule is lost when it starts within T bp (at both ends) of another real molecule that
#     carries the SAME UMI pair: sensitivity only, never a false positive. Simulated for T = 5 with 1,024 UMI pairs,
#     uniform fragment ends and cfDNA-like lengths: 0.4 % of the unique molecules at 1,000x, 1.4 % at 3,000x, 2.5 % at
#     6,000x, 5.0 % at 12,000x of unique depth (about a third of that for FFPE-like lengths). T = 3 would cost 0.16 /
#     0.57 / 1.02 / 2.07 %.
#     Run time and memory: one scan, one sort (sort -S 1G, temporary files in tmp/) and one rewrite of the BAM. Timed on
#     2 million synthetic read pairs (a 92 MB BAM, 4 threads requested, 2 cores): 43 s. A real BAM is much larger to read
#     and to write, so expect minutes per sample; that was not measured at real scale.
#
#   FIX 2: TWO DIAGNOSTICS FOR THE NEXT IGV REPORT, step 24   (both modes; one read-only pass, never fatal)
#     MultiQC table {SAMPLE}_final (bam_diag): MAPQ 0 / 1-19 / 20-59 / 60 as % of the primary reads, and the % of
#     templates with a soft or hard clip of >= 3 bases at a 5' end (the fingerprint of class C2), measured on the final
#     BAM; and a bar graph of the MAPQ classes (bam_mapq). The % clipped BEFORE the sweep is in {SAMPLE}_endsweep. A high
#     clip % means class C2; reads with MAPQ 0-19 at a site mean mismapping (KMT2C-like). The sample names are
#     stage-tagged ({SAMPLE}_final, {SAMPLE}_endsweep), never bare.
#
#   FIX 3: A STALE CHECKPOINT  (a v2.0.15 bug, found while reading the resume code)
#     invalidate_post_dedup_checkpoints() did not clear 21_error_rate_post. When step 13D ran again (an output
#     directory re-used with another --umi-edits, or a v2.0.13 directory) the old post-dedup error-rate result could
#     stay in MultiQC next to the new BAM. The function now clears 13E_*, 19_* to 24_* and removes the old un-swept BAM.
#
#   WHY THE SWEEP (AND THE PROPER-PAIR GATE OF STEP 13D) EXIST IN DEDUP MODE ONLY
#     Both modes build their families from the same key (the unclipped 5' positions of both reads + the UMI), so in both
#     modes the copies of a molecule with ragged ends fall into separate families. What differs is what happens to a
#     family afterwards:
#     1. dedup mode: picard keeps ONE read pair per family, however small. A ragged copy is a family of its own and
#        survives, so one molecule is counted several times and a variant gets support it should not have. That is the
#        false-positive risk the sweep removes.
#        consensus mode: a ragged copy is a family of one read on ONE strand. CallDuplexConsensusReads needs reads from
#        BOTH strands (--min-reads "2 1 1"), so a lone copy gives no consensus read at all and is dropped. Ragged ends
#        cost SENSITIVITY there (molecules are lost); they do not add support. Measured on synthetic data (see TESTS):
#        195 molecules, each in its own 600 bp slot, through the SAME pipeline run in both modes (--umi-edits 1). Templates
#        (read pairs; consensus pairs in consensus mode) left in the final BAM, assigned to molecules by position:
#                       molecules   dedup v2.0.15   dedup v2.0.16   consensus
#          clean              50            50              50           50
#          ragged             50           208              56           17   (consensus: 15 of the 50 molecules left at all)
#          readjunk           40           179              77            0
#          wide               40           176             133           15   (15 of the 40)
#        In dedup mode (v2.0.15) a ragged molecule is counted 4.2 times and a read-junk one 4.5 times. In consensus mode
#        most of them are lost, and of the 15 ragged molecules that survive only 2 are counted twice. (The 15 'umierr'
#        molecules have top-strand copies only, so they cannot form a duplex: 0 in consensus mode by construction.)
#     2. A sweep is an exact selection of ORIGINAL read pairs. A consensus BAM holds computed sequences: merging families
#        after the fact would mean rewriting the MI tags BEFORE CallDuplexConsensusReads (a new sort by MI, the /A and
#        /B suffixes, a different duplex yield). That is another and riskier change, for a failure nobody has seen in
#        consensus mode.
#     3. Loosening the duplex requirement (--min-reads "1 1 0") would let the lone copies through, but it removes the
#        duplex protection, which is the point of consensus mode.
#     The proper-pair gate of step 13D is dedup-only for the same reason: a mapped junk mate (class C1) survives picard
#     MarkDuplicates, whereas consensus mode filters it with --group-min-mapq (GroupReadsByUmi --min-map-q) and needs
#     reads from both strands. What applies to BOTH modes: --umi-edits (consensus: fgbio GroupReadsByUmi --edits; dedup:
#     the step 13D chain), the VCR gate and the VCR step (23), and the step-24 diagnostics (they only read the final BAM).
#
#   UNCHANGED ON PURPOSE
#     Consensus mode and the --umi-edits 0 path (= v2.0.13): no sweep, no gate. --dedup-proper-pair, --vcr-proper-pair,
#     --max-insert and --vcr-min-mapq keep their v2.0.15 defaults. MNVista is not touched.
#     --no-end-sweep (or --end-tolerance 0) gives the v2.0.15 records again (tested, see TESTS).
#
#   KNOWN LIMITS
#     - The sweep merges what is close: the two unclipped ends of a copy must BOTH lie within T bp of the other copy's.
#       Copies that are further apart (wide jitter) stay apart: in the synthetic 'wide' kind 432 templates of 100
#       molecules became 363, not 100. Where the junk belongs to the READ and the top and bottom strand therefore end
#       0-17 bp apart, about one template per strand is left (synthetic 'readjunk' kind: 444 -> 175 templates for 100
#       molecules). A larger T would merge more, and costs more (see the cost estimate above).
#     - Copies whose UMI carries a sequencing error are not merged: the sweep needs the UMI pair to match exactly (step
#       13D already merges UMIs within --umi-edits when the unclipped ends are identical). At 0.1 % error per base that
#       is of the order of 1 % of the copies (an assumption, not measured).
#     - Class B (both mates of one template counted by a read-based caller: count templates), independent molecules
#       (EBF1) and mismapping (KMT2C) are not duplicate problems and stay. CREBBP goes from 9 families to 3, not to 1:
#       three different UMI pairs look like three independent molecules.
#     - T = 5 is a judgment call. The three dumped C2 sites need T >= 3; 5 is a margin, because the dumps are a sparse,
#       hand-picked sample of the reads. Above 10 the run warns.
#     - Nothing was tested on real BAMs: the tests use synthetic reads through the real tools and the read geometry
#       dumped in the IGV report. Whether the sweep resolves a given site in your data can only be seen in your data:
#       compare the {SAMPLE}_endsweep table and re-dump the sites.
#     - Step 13E needs the FULL BAM: after --vcr-only it cannot run any more (use --no-end-sweep, or --force). A changed
#       --end-tolerance or --dedup-strands needs the un-swept BAM, which --cleanup-intermediate and --cleanup delete:
#       to compare tolerances, run once WITHOUT them (or use --force to recompute from the FASTQs).
#
#   TESTS  (samtools 1.17 and 1.19.2, mawk 1.3.4 and gawk 5.2.1, fgbio 2.2.1, picard 2.27.5, bwa 0.7.17; GATK is not
#           installed in the test environment, so BQSR ran as a stub there; synthetic reads only)
#     awk programs  : 144 checks on a hand-made SAM (every CIGAR operator, both strands, chains, a mate on another contig,
#                     no MC tag, an N in the UMI, flagged records), on both awks
#     the script    : 200 checks in three configurations (samtools 1.19.2 and 1.17, mawk and gawk): embedded awk = tested
#                     source, start-up self-test, options, resume rules, an interrupted replacement, a missing BAM, cleanup,
#                     a failing pipeline, step 24, the replay below; the 80 checks of v2.0.15 still pass
#     replay of the read geometry dumped in the IGV report, families left at T = 0 / 3 / 5 / 8:
#                        EP300    8 -> 8 / 1 / 1 / 1        KMT2D p5   6 -> 6 / 1 / 1 / 1
#                        CREBBP   9 -> 9 / 3 / 3 / 3        EBF1       8 -> 8 / 6 / 5 / 5  (5 different UMI pairs)
#                        KMT2C    4 -> 4 / 4 / 4 / 4
#     end to end through the real tools (bwa, fgbio, picard, samtools): dedup mode, --umi-edits 1, --dedup-strands collapse,
#     T = 5, 755 synthetic molecules = 2,089 templates; templates left per kind, v2.0.15 -> v2.0.16:
#                  molecules   templates         with exactly 1 template per molecule
#        clean           300     300 -> 300             300 -> 300
#        ragged          200     833 -> 214               0 -> 186      (junk per fragment END, jitter +-3 bp per copy: the
#                                                                         model of the three dumped C2 sites)
#        readjunk        100     444 -> 175               0 -> 34       (junk per READ: top and bottom strand stay apart, a LIMIT)
#        wide            100     432 -> 363               2 -> 2        (ends spread over ~24 bp: further apart than T, a LIMIT)
#        umierr           15      40 -> 26                0 -> 4        (the copy with the UMI error is not merged, a LIMIT)
#        twinN            20      20 -> 10               20 -> 10       (two REAL molecules, same UMI pair, ends 1-4 bp apart:
#                                                                         one of each pair is lost = the documented cost)
#        twinF            20      20 -> 20               20 -> 20       (same UMI pair, ends 9-14 bp apart: stay apart)
#     981 of the 2,089 templates were removed. A second, independent implementation of the rule (Python, written from the
#     documented rule, not from the awk) removes exactly the same 981 templates; every other record is the same line in
#     the same order.
#     --no-end-sweep: the records are identical to the v2.0.15 run of the same FASTQs. A finished v2.0.15 output directory
#     resumed with v2.0.16 gives the same records as a fresh v2.0.16 run. The VCR BAM is made from the swept BAM.
#     consensus mode: 164 consensus reads, the records of the final BAM and of the VCR BAM are identical in v2.0.15 and
#     v2.0.16 (md5 of the records); the new step-24 tables appear in MultiQC and the flowchart (checked in MultiQC 1.35).
#
# CHANGES IN v2.0.15:
#
#   WHY  (IGV dumps of suspicious MNVs after v2.0.14 + --vcr: the UMI tolerance and the VCR
#         filter removed part of the false MNVs, not all of them)
#     Most of the remaining ones are class C1, the MAPPED JUNK MATE: one read of a pair is poly-G
#     (a dark R2) or a 30-50 bp stub that maps with MAPQ 0 on another contig. The pair still counts
#     as "mapped, MAPQ >= 1", so it passes every v2.0.14 filter. picard and fgbio key a duplicate
#     set on the unclipped 5' positions of BOTH reads, so every PCR copy of ONE molecule gets a
#     different junk position and a different key: the copies are never collapsed, and one error
#     that sits on all copies is counted once per copy (a false MNV with "support").
#     Fingerprint (one FFPE batch, v2.0.14 output): pairs with the mate on another contig 1.0 %
#     before dedup -> 7.3 % after (plasma 1.9 % -> 7.6 %); properly paired 98.7 % -> 92.2 %.
#     Not fixed here (neither is a mate problem): class C2 (5' end jitter, chimeric 5' clips) and
#     class B (both mates of one template are counted by a read-based caller).
#
#   FIX 1: PROPER-PAIR GATE      --dedup-proper-pair on|off   (default on; step 13D)
#                                --vcr-proper-pair  on|off    (default on; step 23)
#                                --max-insert INT             (default 1000; 0 = flag 0x2 only)
#     Only pairs with flag 0x2 and |TLEN| <= --max-insert go on into duplicate marking (step 13D,
#     BEFORE fgbio GroupReadsByUmi; only with --umi-edits > 0, so --umi-edits 0 stays the v2.0.13
#     path) and into the VCR BAM (step 23: the same filter, so it removes nothing more when the
#     13D gate has run). The |TLEN| cap is needed: picard MergeBamAlignment (step 09,
#     ALIGNER_PROPER_PAIR_FLAGS=false) sets 0x2 for every same-contig FR pair, however far apart.
#     The numbers are logged and shown in MultiQC: {SAMPLE}_dedup_umi (Not_proper_pair_removed,
#     Not_proper_pair_pct) and {SAMPLE}_vcr (Not_proper_pair_removed). The flowchart shows the gate.
#     The TLEN expression is samtools view -e, which needs samtools >= 1.12: a start-up self-test
#     with the module the samples will use stops, with the remedies, if it is not understood.
#     The gate, the self-test and the VCR checkpoint were tested with samtools 1.17 (the Nibbler
#     module SAMtools/1.17-GCCcore-11.3.0, compiled from the 1.17 source) and with 1.19.2.
#     Cost: about 1.3 % of the pairs before dedup (FFPE batch), about 3 % in plasma.
#     Checked with real fgbio 2.2.1, picard 2.27.5, samtools 1.19.2 and bwa on simulated data
#     (14,517 pairs, 2,947 molecules after dedup of the clean data; 440 pairs got a junk mate:
#     220 on another contig and 220 on the same contig 50-70 kb away):
#                                    v2.0.14     v2.0.15 (default)   --max-insert 0
#       junk pairs removed           0           440                 299
#       molecules (unique pairs)     3,355       2,927               3,064
#       not properly paired          8.7 %       0.0 %               0.0 %
#       far same-contig pairs left   213         0                   133 (picard flags them 0x2)
#     Net 20 molecules fewer than on the clean data (2,947 -> 2,927): that is the price of the gate,
#     a real molecule is lost when every copy of it has a junk mate.
#     --no-dedup-proper-pair --no-vcr-proper-pair gives the v2.0.14 records again (the same records;
#     on clean data the gate removes 0 pairs).
#
#   FIX 2: THE VCR CHECKPOINT KNOWS ITS SETTINGS
#     The marker 23_vcr_bam.done now stores a signature (--vcr-drop, --vcr-min-mapq,
#     --vcr-proper-pair, --max-insert). Same settings: step 23 is skipped. Other settings, or a
#     marker from v2.0.13/14 (those runs had no gate): only step 23 (+ 23b/c/d and the filter
#     table) is redone from the full BAM, with a warning that says why. A v2.0.13/14 VCR BAM is
#     kept when the gate is off (that is what it holds). If the full BAM is gone (--vcr-only) the
#     sample stops and spells out the two ways out.
#     So a finished v2.0.14 run is brought up to date by re-running the SAME command: nothing
#     before step 23 is recomputed. (Gating the finished 13D BAM with -f 2 -F 2304 -q 1 gives the
#     same records as gating inside 13D, because a junk pair never shares a duplicate key with a
#     good one.)
#
#   FIX 3: THE RAW FASTQs ARE LOOKED UP ONLY WHEN SOMETHING STILL READS THEM
#     v2.0.14 searched --input-dir for the raw FASTQs of every sample first, so a finished run could
#     not be extended (e.g. with --vcr) once the FASTQs were moved or deleted ("No R1 FASTQ found").
#     They are read only by step 01, by the merged FASTQs made there (steps 02 and 03; for ONE lane
#     the merged file is a symlink) and by step 06 with --umi-mode auto. v2.0.15 asks for them only
#     in those cases:
#       step 01 not done, or --force                      -> needed (clear error when missing)
#       step 03 open and the merged FASTQs are gone       -> step 01 is redone, needs them
#       step 06 open with --umi-mode auto                 -> needed (hint: --umi-mode header)
#       step 02 (FastQC raw) open, merged FASTQs gone     -> FastQC skipped with a warning (QC only)
#       none of these                                     -> no lookup; a missing --input-dir is
#                                                            only a warning
#     At start-up this is checked for all samples at once: if one still needs the FASTQs and
#     --input-dir does not exist, the run stops BEFORE any work.
#
#   UNCHANGED ON PURPOSE
#     --vcr-min-mapq default 1; --umi-edits 0 = the v2.0.13 path (no gate); MNVista is not touched;
#     the UMI mode is still not remembered between runs (a re-run with --umi-mode auto and an open
#     step 06 needs a FASTQ, or use --umi-mode header).
#
#   KNOWN LIMITS
#     A junk mate that lands on the SAME contig within --max-insert in FR orientation looks like a
#     real pair and passes the gate (how often is not measured), and so do classes B and C2.
#
# CHANGES IN v2.0.14:
#
#   WHY  (dedup mode, v2.0.2 - v2.0.13)
#     picard MarkDuplicates compared the UMI (RX) as an EXACT string. The IGV screenshots
#     of the suspicious MNVs show three situations:
#       A. same start and end, UMI differs by 1-3 bases (or contains an N)
#          A sequencing error inside the 5+5 bp UMI makes a copy look like a NEW molecule,
#          so it is not marked as duplicate. One PCR/sequencing error that sits on all
#          copies is then counted as several independent molecules -> false MNV/SNV.
#       B. "other strand" reads are R1 and R2 of ONE pair (same read name), not a duplex
#          partner. Duplex collapsing can never merge them; overlapping mates simply show
#          the same molecule twice in a read-based caller (count templates, not records).
#       C. same UMI but start positions 20-36 bp apart: 5' soft-clip junk, chimeric reads,
#          mates on other contigs. The duplicate key (unclipped 5' positions) differs, so
#          NO UMI tolerance can merge these. Handle them at the variant-calling side
#          (support per molecule with end tolerance, SA / soft-clip / improper-pair flags).
#     Twist UMIs (DOC-001506): 32 x 32 UMI pairs, minimum Hamming distance 2 inside a set,
#     so a single error in a UMI is detectable and almost always correctable.
#
#   FIX (A): step 13D is UMI-tolerant   --umi-edits N  (default 1; 0 = exact, as v2.0.13)
#     1. fgbio GroupReadsByUmi --strategy paired --edits N --min-map-q 0
#        families = same unclipped 5' ends of both reads + UMIs within N edits;
#        every record gets MI = <family>/A or <family>/B
#     2. umi_canon.awk: ONE RX per family (the observed UMI closest to all members =
#        count-weighted medoid; bottom strand written swapped). The UMI as sequenced is
#        kept in the OX tag.
#     3. samtools sort, then picard MarkDuplicates exactly as before
#     Checked on 40,000 simulated molecules with known truth and the Nibbler module
#     versions (fgbio 2.2.1, picard 2.27.5). Copies of a molecule that survived
#     de-duplication ("ghosts", % of molecules): v2.0.13 38.3 % -> 12.0 % (normal error
#     rates); 90.0 % -> 16.4 % (roughly 3x the error rates). Wrongly merged molecules:
#     about 0.2 %. (--umi-edits 2: 11.7 % / 14.2 % ghosts but 0.6-0.7 % wrong merges.)
#     The remaining ghosts are almost all class C (5' junk soft-clips): not a UMI problem.
#
#   OTHER CHANGES
#     --umi-edits INT         also sets fgbio --edits in consensus mode (default 1 = unchanged)
#     --dedup-strands STR     collapse (default, DUPLEX_UMI=true) | keep (DUPLEX_UMI=false)
#     dedup BAM tags          MI = family (.../A, .../B)   RX = family UMI   OX = UMI as sequenced
#     dedup BAM content       primary alignments of fully mapped pairs only: secondary + supplementary
#                             alignments are left out (fgbio default; --include-supplementary makes
#                             fgbio 2.2.1 crash on chimeric reads), so are templates with an N in the
#                             UMI and pairs with an unmapped read or mate (a pair with an unmapped
#                             read has only one aligned end: a deliberate choice, not a crash guard;
#                             fgbio 2.2.1 would group them). Counts are logged and shown in the
#                             MultiQC table {SAMPLE}_dedup_umi. Step 23 (--vcr) therefore has
#                             nothing left to drop except MAPQ. --umi-edits 0 keeps all of them.
#     MultiQC                 {SAMPLE}_grouped.family_size_histogram (fgbio section) in both modes
#     capability probe        fgbio options are read from its help text (2.2.1: no --grouping-metrics)
#     awk self-test           umi_canon.awk is tested with the node's awk before any sample starts
#     checkpoint 13D_markdup -> 13D_umi_markdup so a v2.0.13 output directory is never taken
#                             for a UMI-tolerant one. Step 13D then re-runs from the merged BAM of
#                             step 09; that BAM is deleted by --cleanup-intermediate, so after such a
#                             run use a new --output-dir (or --force, which redoes everything)
#     stale-QC guard          whenever step 13D runs, the checkpoints of steps 19, 20, 22a-c and 23 are
#                             cleared, so post-dedup QC and the VCR BAM are recomputed on the NEW BAM
#                             instead of silently staying those of the old one
#     check_ram               dedup estimate includes the fgbio JVM; the advice now names
#                             --java-mem (Options A/B alone made the automatic heap grow again)
#
# CHANGES IN v2.0.13:
#
#   NEW — BWA-MEM2 as aligner for steps 08 and 16   (--aligner auto|bwa-mem2|bwa)
#
#     Is it a one-for-one replacement?  For the ALIGNMENTS: yes. bwa-mem2 is a
#     re-implementation of the same BWA-MEM algorithm. Checked with bwa 0.7.17
#     and bwa-mem2 2.2.1 using exactly the flags of this pipeline
#     (-Y -K -t -R | samtools sort) on three simulated data sets (single-end;
#     1,200 PE pairs; 1,660 PE pairs with chimeric pairs and exact repeats):
#     0 differing alignment records (flag, position, MAPQ, CIGAR, tags).
#     What is NOT identical, and how this version handles it:
#       1. INDEX. bwa-mem2 cannot read a bwa index. It needs two extra files,
#          <ref>.0123 and <ref>.bwt.2bit.64, built ONCE with:
#              bwa-mem2 index <reference.fasta>
#          The build needs ~28 GB RAM per Gbp of reference (~90 GB for hg38):
#          submit it with sbatch, do not run it on a login node. The files
#          .amb/.ann/.pac are shared with bwa; the old bwa index stays valid
#          next to it (used for --aligner bwa and for the auto fallback).
#       2. MEMORY. Every bwa-mem2 process loads the whole index (~10 GB for
#          hg38 vs ~4 GB for bwa). check_ram() now budgets ~12 GB + threads/4
#          per concurrent sample for bwa-mem2.
#       3. EXECUTABLE. New --mod-bwamem2 NAME and --bwamem2-bin FILE. Without
#          either, 'module avail' is searched for bwa-mem2 (best effort), then PATH.
#       4. LOG NOISE. bwa-mem2 prints a ~90-line banner/timing block that is not
#          [M::]-prefixed. The raw stderr of each alignment is kept in the
#          sample tmp dir; the sample log gets only what matters (SIMD mode,
#          main_mem time, warnings/errors). On a non-zero exit the last 300
#          raw lines are copied into the log.
#       5. 'auto' (default): bwa-mem2 if executable AND index are found, else
#          bwa with a warning. Because alignments are identical, the fallback
#          changes only speed, never results. --aligner bwa-mem2 is strict.
#     Why was it not used from the start?  The starting script (v1.7.0,
#     Twist DOC-001337) used bwa, the bwa index and module already existed,
#     and bwa-mem2 needs a one-time index rebuild plus a module/binary. It
#     should have been raised at the start instead of at v2.0.13.
#     Expected gain: README claims 1.3-3.1x; the large end needs AVX512. Nibbler's
#     cpu_r6515 nodes are AMD EPYC (AVX2, no AVX512): expect the lower-middle of
#     that range. The log prints the SIMD mode actually used. (Expectation, not measured.)
#
#   NEW — Step 23: optional variant-calling-ready BAM   (--vcr)
#     {SAMPLE}.{consensus|dedup}.vcr.bam = the FINAL BAM minus
#       * supplementary records  (flag 0x800)   --vcr-drop supplementary|secondary|both [both]
#       * secondary records      (flag 0x100)
#       * records with MAPQ < --vcr-min-mapq    [1 = drops only MAPQ-0 reads, i.e.
#                                                ambiguous multi-mappers; 0 = off]
#     One 'samtools view -F <mask> [-q N]' pass. The PRIMARY record of a chimeric
#     read stays (with its soft clip and SA tag); only the second half is removed.
#     --vcr-only : after the VCR BAM is written, indexed and verified, AND all
#                  post-final QC on the full BAM has finished, the full BAM and
#                  its index are deleted. Default (without --vcr-only): keep both.
#     QC of the VCR BAM (non-fatal): {SAMPLE}_vcr.flagstat.txt,
#     {SAMPLE}_vcr.samtools_stats.txt, {SAMPLE}_vcr.hs_metrics.txt -> MultiQC
#     shows {SAMPLE}_final next to {SAMPLE}_vcr, so lost coverage is visible.
#     The log states how many records each filter removed.
#
#   VERIFIED — "do we discard multi-mappers?"
#     consensus mode: only at step 13, GroupReadsByUmi --min-map-q 10. The
#                     consensus reads are re-aligned at step 16 and NOT filtered again.
#     dedup mode:     NO mapping-quality filter anywhere. MAPQ-0 reads and
#                     supplementary records reach {SAMPLE}.dedup.bam.
#     -> With --vcr they are now removed in one explicit, reported place.
#     bwa mem writes NO secondary (0x100) records unless run with -a, which this
#     pipeline never does; ambiguity shows up as MAPQ 0 (+ XA tag) on a primary
#     record. '--vcr-drop secondary' is therefore harmless but a no-op here.
#     New: --group-min-mapq INT (default 10, behaviour unchanged).
#
#   NOTE — The MNV question (why the defaults are what they are)
#     Simulated PE150 data show: MNVs in unique sequence do NOT lower MAPQ and do
#     NOT create supplementary records (those come from chimeric reads). The real
#     risks to MNV evidence are (a) soft-clipping near read ends and (b) dense MNVs
#     re-represented as insertion+deletion pairs by BWA-MEM. See the accompanying
#     explanation for the numbers. Default --vcr-min-mapq is 1, not 20, for that reason.
#
# CHANGES IN v2.0.12:
#
#   FIX — Bare (suffix-less) sample names in MultiQC Picard and Cutadapt sections
#
#   Root cause (picard — all tools: HsMetrics, AlignmentSummaryMetrics,
#               InsertSizeMetrics, MarkDuplicates):
#     MultiQC picard modules extract sample names from the SAMPLE column
#     INSIDE the metrics file. This column is populated from the BAM read
#     group SM tag, which is set to the bare {SAMPLE} ID for every BAM.
#     Filename-based naming was therefore never used, regardless of how files
#     were named.
#     Previous fix attempt: "use_filename_as_sample_name: true" was placed
#     INSIDE "picard_config:" in the YAML. This is a TOP-LEVEL MultiQC global
#     option; inside a module-config block it is an unknown key and is silently
#     ignored. The option never took effect.
#
#   Root cause (cutadapt):
#     MultiQC's cutadapt module reads the input filename from INSIDE the JSON
#     (the path that was fed to cutadapt, e.g. {SAMPLE}_R1.fastq.gz).
#     After clean_s_name strips _R1, .fastq, .gz etc., the result is bare
#     {SAMPLE}. The JSON's own filename on disk was never consulted.
#     Same fix applies.
#
#   Fix:
#     "use_filename_as_sample_name: true" moved to the TOP LEVEL of
#     multiqc_config.yaml (before any module-specific sections).
#     When set at top level, MultiQC uses the physical file path for sample
#     name extraction for ALL modules, including picard and cutadapt.
#     With our naming convention {SAMPLE}_{stage}.{type}.{ext} and
#     extra_fn_clean_exts stripping the .{type} suffix, every sample name
#     in MultiQC becomes {SAMPLE}_{stage} — never bare.
#
#   Expected MultiQC sample names after this fix:
#     Picard HsMetrics:           {SAMPLE}_pre  /  {SAMPLE}_post
#     Picard AlignmentSummary:    {SAMPLE}_pre  /  {SAMPLE}_final
#     Picard InsertSize:          {SAMPLE}_pre  /  {SAMPLE}_final
#     Picard MarkDuplicates:      {SAMPLE}_dedup
#     Cutadapt:                   {SAMPLE}_trim
#     samtools stats:             {SAMPLE}_aligned  /  {SAMPLE}_final
#     samtools flagstat/idxstats: {SAMPLE}_final
#     FastQC:                     uses filename natively (already correct)
#
# CHANGES IN v2.0.11:
#
#   NOTE — Version corrected: should be 2.0.11 (not 2.1.0)
#
#   FIX — ".err: No such file or directory" error from backticks in Markdown heredoc
#     Root cause: the Markdown pipeline_flowchart.md table contained:
#       | Command | \`${_PIPELINE_CMD}\` |
#     Inside an unquoted <<HEREDOC, backticks `` ` `` are COMMAND SUBSTITUTION,
#     identical to $(...). Bash expanded ${_PIPELINE_CMD} to the full command
#     string "slurm_script --input-dir ..." and tried to execute it, resulting
#     in "No such file or directory". Fix: escape as \` so the heredoc emits
#     literal backticks (Markdown code span) without any execution.
#
#   FIX — SLURM log naming: mv instead of symlinks
#     Previous approach (ln -sf) created ADDITIONAL symlink files alongside
#     the original %x_%j.out/err, giving double entries. New approach: mv
#     renames the actual .out/.err files in-place. On Linux, mv uses the
#     rename() syscall which changes the directory entry but not the inode;
#     SLURM's open file descriptor continues writing to the same inode under
#     the new name. No extra files; only one renamed file per log stream.
#
#   FIX — Cutadapt bare sample name in MultiQC
#     {SAMPLE}.cutadapt.json  → MultiQC strips .json → {SAMPLE}.cutadapt →
#     strips .cutadapt → bare {SAMPLE}. Fix: renamed to
#     {SAMPLE}_trim.cutadapt.json → after stripping .cutadapt → {SAMPLE}_trim.
#
#   FIX — Picard bare sample names (AlignmentSummaryMetrics, HsMetrics, etc.)
#     Root cause: MultiQC reads the SAMPLE column from INSIDE picard metrics
#     files (populated from the BAM read group SM tag = bare {SAMPLE}),
#     ignoring the filename entirely. This is why AlignmentSummaryMetrics and
#     HsMetrics showed suffix-less names despite our filename renaming.
#     Fix: use_filename_as_sample_name: true in picard_config in MultiQC YAML.
#     MultiQC then derives sample names from filenames exclusively, giving
#     {SAMPLE}_pre, {SAMPLE}_final, {SAMPLE}_post, {SAMPLE}_dedup, etc.
#
#   FIX — MarkDuplicates showing "_recalibrated" instead of "_dedup"
#     Root cause: picard writes the INPUT BAM path in a header comment inside
#     the metrics file (INPUT=[.../{SAMPLE}_recalibrated.bam]). MultiQC's
#     picard MarkDuplicates parser extracts this basename as the sample name.
#     Fix: same use_filename_as_sample_name: true — MultiQC then uses
#     {SAMPLE}_dedup.markdup_metrics.txt → {SAMPLE}_dedup. ✓
#
#   EXPLANATION — Samtools bare names (suffix-less in MultiQC samtools section)
#     samtools stats, flagstat, and idxstats files are correctly named with
#     stage suffixes (_aligned, _final) since v2.1.0. If suffix-less names
#     still appear, they are OLD files from a previous run in the same output
#     directory (QC files are never deleted; checkpoints skip regeneration).
#     To fully refresh: run with --force, or use a fresh output directory.
#
# CHANGES IN v2.1.0 (= v2.0.10, retroactively corrected):
#
#   FIX — MultiQC sample names: all QC files renamed to {SAMPLE}_{stage}.{type}.txt
#     Root cause: MultiQC extra_fn_clean_exts removes strings from the END of
#     filenames. Files named {SAMPLE}.{type}_{stage}.txt (e.g. hs_metrics_pre.txt)
#     have the stage AFTER the type, so the type was NOT at the end and was NOT
#     stripped, leaving MultiQC unable to parse clean sample names.
#     Fix: all QC output files renamed to {SAMPLE}_{stage}.{type}.{ext}
#     so the type descriptor is always at the end (before the extension).
#     Example: hs_metrics_pre.txt -> _pre.hs_metrics.txt
#     After stripping ".hs_metrics" MultiQC shows "105689-001-001_1_pre". ✓
#     Additional bare-name sources (flagstat, idxstats, markdup, family_size)
#     also get stage suffixes (_final, _dedup, _grouped).
#
#   FIX — HTML flowchart: "Author = Nick Veltmaat" label
#     Changed from bare name to labelled "Author = Nick Veltmaat".
#
#   NEW — HTML flowchart: full configuration table with ALL parameters
#     Expanded from 10 rows to all parsed options: input/output dirs, modes,
#     threads, memory, BQSR/error-rate/UMI settings, VCF files, all modules,
#     SLURM allocation info, min-reads, bwa-K, cleanup flags, force, etc.
#
#   NEW — SLURM log symlinks named with output folder
#     After parse_args, if SLURM_JOB_ID is set, the script creates named
#     symlinks: {jobname}_{outputdirname}_{jobid}.out/.err pointing to the
#     actual SLURM log files. Makes it immediately clear which run each log
#     belongs to without opening the file.
#
#   FIX — picard MarkDuplicates READ_NAME_REGEX warning for header-UMI samples
#     When fastp appends UMI to the read name (e.g. "...:14237:CTTGG+CACTG"),
#     picard's default regex expects the last colon-delimited field to be
#     numeric (the y-coordinate), causing a WARNING for every read.
#     The warning is non-fatal but floods logs and indicates optical duplicate
#     detection is silently disabled anyway.
#     Fix: effective UMI mode is now stored in _SAMPLE_UMI_MODE (sample-scoped
#     variable set in step 06, read in step 13D). For header mode, MarkDuplicates
#     is called with READ_NAME_REGEX=null to explicitly disable optical duplicate
#     detection cleanly, suppressing the warning.
#
# CHANGES IN v2.0.9:
#
#   FIX — YAML parse error in multiqc_config.yaml (MultiQC not produced)
#     Root cause A: _PIPELINE_CMD was captured as "$(basename $0) $*".
#     The script sets IFS=$'\n\t', so $* joins arguments with newlines.
#     The YAML block scalar "report_comment: >" requires all continuation
#     lines to be indented; unindented lines at column 1 break the parser.
#     Fix: command is now captured with printf '%s ' "$@" which always
#     joins with spaces, producing a single-line string independent of IFS.
#     The YAML report_comment field uses a plain quoted single-line string.
#
#   FIX — Sample names in MultiQC lost step information
#     Root cause B: extra_fn_clean_exts contained "_pre", "_post",
#     "_aligned", "_final" — exactly the suffixes that identify which
#     pipeline step a file belongs to. Stripping them caused MultiQC to
#     display every metric under the bare sample ID, making it impossible
#     to distinguish pre/post/aligned/final. Those stage suffixes must
#     be KEPT in the sample name.
#     Fix: removed all stage suffixes from extra_fn_clean_exts. Only
#     file-type descriptors (.hs_metrics, .samtools_stats, etc.) that do
#     not convey step information are stripped. Stage suffixes (_pre,
#     _aligned, _final) are intentionally preserved so MultiQC shows e.g.
#     "105689-001-001_1_pre" vs "105689-001-001_1_final" as distinct rows,
#     making it immediately clear at which step each metric was collected.
#
# CHANGES IN v2.0.8:
#
#   FIX — COVERAGE_CAP: median target coverage always reported as 200.0X
#     picard CollectHsMetrics defaults COVERAGE_CAP=200.  All base counts
#     above 200x are capped at 200 before computing per-base statistics,
#     so median/mean coverage is always <= 200x regardless of actual depth.
#     For a targeted panel (often 300-1000x) this produces a constant 200.0X.
#     Fix: COVERAGE_CAP=100000 added to every CollectHsMetrics call.
#
#   NEW — Author: Nick Veltmaat
#     Added to script header, config log, HTML flowchart, MultiQC report.
#
#   NEW — Full sbatch/bash command logged
#     The exact invocation command is captured and written to the pipeline log
#     and to the HTML flowchart, making runs fully reproducible.
#
#   NEW — QC file naming clarified with stage suffixes
#     alignment_summary_metrics.txt  → alignment_summary_metrics_pre.txt
#     insert_size_metrics.txt        → insert_size_metrics_pre.txt
#     insert_size_histogram.pdf      → insert_size_histogram_pre.pdf
#     samtools_stats.txt             → samtools_stats_aligned.txt
#     (new) alignment_summary_metrics_final.txt  on FINAL_BAM
#     (new) insert_size_metrics_final.txt        on FINAL_BAM
#     (new) samtools_stats_final.txt             on FINAL_BAM
#     MultiQC config strips stage suffixes so samples still group by ID.
#
#   NEW — Additional QC steps
#     07b: FastQC on align FASTQs after SamToFastq (bg during bwa step 08)
#     15b: FastQC on consensus FASTQs after SamToFastq (bg during bwa step 16,
#          consensus mode only)
#     22a: CollectAlignmentSummaryMetrics on FINAL_BAM (bg, parallel with 19+20)
#     22b: CollectInsertSizeMetrics on FINAL_BAM (bg, parallel with 19+20)
#     22c: samtools stats on FINAL_BAM (bg, parallel with 19+20)
#
#   NEW — More granular checkpoints for step 12
#     12_aln_metrics split into 12_aln_summary and 12_insert_size.
#     In sequential mode, each can be retried independently on re-run.
#     In bg mode, both share one subshell but get separate checkpoint marks.
#
#   NEW — MultiQC config generated per run
#     {output-dir}/qc/multiqc_config.yaml written before MultiQC runs.
#     Sets title + author, run command, extra_fn_clean_exts for stage
#     suffixes, picard/samtools module settings.
#
# CHANGES IN v2.0.7:
#
#   FIX — ExtractUmisFromBam: "Empty argument given" / _rs2 always empty
#     Root cause: the script sets IFS=$'\n\t' globally (safe word-splitting
#     default for all array operations). The bare "read -r _rs1 _rs2"
#     inherits this IFS and does NOT split on spaces, so the entire
#     READ_STRUCTURE string "5M2S+T 5M2S+T" was assigned to _rs1 and _rs2
#     was left empty. fgbio then received --read-structure "5M2S+T 5M2S+T" ""
#     and rejected the empty string with "Empty argument given."
#
#     Fix: use IFS=' ' read -ra _rs_arr to split on space (prefix IFS
#     overrides the global IFS for this single read call only). The read
#     structures are stored in an array and passed as "${_rs_arr[@]}" so
#     each structure is a separate argument, consistent with fgbio's
#     ReadStructure+ (one-or-more) argument specification.
#
#     Per Twist Tech Note DOC-001337 and GenomeScan delivery notes:
#       Twist UMI adapter = 5 bp UMI + 2 bp skip + template
#       Read structure for both R1 and R2: 5M2S+T
#     The default READ_STRUCTURE="5M2S+T 5M2S+T" (two structures,
#     space-separated) is correct. No user action needed.
#
# CHANGES IN v2.0.6:
#
#   FIX — Silent SIGPIPE crash in detect_umi_mode_for_sample() under set -euo pipefail
#     Root cause: "zcat file | head -1 | sed | awk" — when head exits after
#     reading one line, zcat receives SIGPIPE and exits with status 141.
#     With "set -euo pipefail" active, any non-zero status in a pipeline
#     causes immediate subshell exit with no error message, explaining why
#     the sample log was empty after the step 06 header.
#     Fix: the detect function now temporarily disables pipefail with
#     "set +o pipefail" before the zcat|head pipeline and restores it
#     immediately after. This is safe because the result is assigned to a
#     local variable and checked explicitly for emptiness on the next line.
#
#   FIX — Same SIGPIPE risk in step 06 RX-tag verification
#     "samtools view BAM | head -1 | grep RX" has the same SIGPIPE pattern.
#     Fixed with the same set +o pipefail / set -o pipefail guard.
#
# CHANGES IN v2.0.5:
#
#   FIX — detect_umi_mode_for_sample() stdout contamination
#     Root cause: log() writes to stdout via "tee", so calling the function
#     inside $() captured both log lines AND the mode word, producing a
#     multi-line string that matched none of "header"/"inline"/"auto".
#     Fix: detect_umi_mode_for_sample() now sets a global variable
#     _DETECTED_UMI_MODE instead of echoing to stdout. No command
#     substitution is used at the call site. All log() calls inside the
#     function are replaced with printf >>LOGFILE (file-only, no stdout),
#     so nothing contaminates the capture path.
#
#   FIX — find_fastqs not called on checkpoint re-runs (R1_FILES empty)
#     If step 01 was already checkpointed, find_fastqs was skipped, leaving
#     R1_FILES empty when auto-detect ran at step 06. Fix: find_fastqs is
#     now called unconditionally at the top of process_sample() (before
#     step 01), so R1_FILES is always populated regardless of checkpoints.
#     The step 01 block reuses the already-populated R1_FILES array.
#
# CHANGES IN v2.0.4:
#
#   NEW — UMI auto-detection and dual UMI extraction mode (--umi-mode)
#     Two FASTQ/BAM layouts exist depending on whether the sequencing provider
#     ran fastp UMI extraction before delivery:
#
#       header  (e.g. 106089 batches, fastp-processed by GenomeScan):
#         UMI already in read name: @...:ATCGT+GCATC  -> fgbio CopyUmiFromReadName
#
#       inline  (e.g. 105689 batches, raw sequencer output):
#         UMI physically in first bases of each read (Twist 5M2S+T structure)
#         -> fgbio ExtractUmisFromBam
#            --read-structure 5M2S+T 5M2S+T
#            --molecular-index-tags ZA ZB --single-tag RX
#
#     --umi-mode auto (default): probes the first read name of the first FASTQ.
#       If the last colon-delimited field contains only ACGTN+/- chars (UMI
#       pattern), selects 'header' mode; otherwise selects 'inline' mode.
#       Detected mode is printed to the log at the start of step 06.
#     --umi-mode header|inline: force a specific mode (skip auto-detection).
#     --read-structure STR: read structure for ExtractUmisFromBam in inline
#       mode.  [default: "5M2S+T 5M2S+T"  (Twist UMI adapter standard)]
#       Both R1 and R2 structures are supplied as a single quoted string,
#       e.g. --read-structure "5M2S+T 5M2S+T"
#
#     Steps 07-21 are identical for both modes; both produce an RX-tagged uBAM.
#
# CHANGES IN v2.0.3:
#
#   FIX — ErrorRateByReadPosition --variant-vcfs flag wrong
#     fgbio 2.2.1 uses --variants (short: -v), not --variant-vcfs.
#     Fixed in all three call sites: bg-mode pre, sequential pre, post.
#
#   FIX — ErrorRateByReadPosition failures are now non-fatal
#     All check_output() calls for error rate results are replaced with
#     warn-only guards. A missing/empty error rate file now logs a warning
#     and skips the checkpoint (so it retries on re-run) without killing
#     the sample. BQSR, alignment, and consensus/dedup steps are unaffected.
#
# CHANGES IN v2.0.2:
#
#   FIX — Config block printed before validate_inputs() (BQSR=false, SNP=0)
#     The "=== CONFIGURATION ===" log block in main() ran before
#     validate_inputs(), which is where DO_BQSR is set to true (from
#     --known-sites) and VCF sharing populates SNP_VCF_LIST.
#     Fix: moved the config log block to AFTER validate_inputs() so all
#     derived flags are already resolved when the config is printed.
#
#   FIX — GATK --verbosity flag position
#     On GATK 4.3.0.0 the --verbosity flag is a per-tool argument, not a
#     global wrapper argument. "gatk --verbosity ERROR BaseRecalibrator"
#     fails with "'--verbosity' is not a valid command".
#     Fix: "gatk BaseRecalibrator --verbosity ERROR ..." (and ApplyBQSR).
#
#   NEW — MarkDuplicates REMOVE_DUPLICATES=true
#     Duplicate-marked reads are now physically removed from the output BAM
#     in dedup mode, consistent with the intent of UMI-aware deduplication
#     for downstream variant calling.
#
# CHANGES IN v2.0.1 (preserved):
#   CollectHsMetrics post BAIT_INTERVALS fix (stray blank line in subshell)
#   check_ram() per-sample RAM estimation with SLURM/proc/meminfo
#   Mermaid <br/> line breaks (was \n, rendered as literal text)
#   pipeline_flowchart.html self-contained browser-renderable output
#
# CHANGES IN v2.0.0 (preserved):
#   Dual mode: --mode consensus|dedup
#   fgbio ErrorRateByReadPosition (--error-rate + --snp-vcf)
#   samtools stats after alignment (step 08b, always background)
#   VCF sharing (--snp-vcf / --known-sites auto-shared)
#   Pipeline flowchart per run
#
# ALL v1.x FIXES PRESERVED.
#
# QUICK START (nibbler cpu_r6515, consensus, 6 parallel):
#   sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
#     twist_umi_preprocess_v2.0.2.sh \
#     --input-dir /path/to/fastqs --output-dir ./out \
#     --sample-sheet samples.txt \
#     --reference hg38.fasta --target-bed panel.bed \
#     --parallel-samples 6 --bg-qc --cleanup-intermediate \
#     --mode consensus
#
# QUICK START (dedup + BQSR + error rate sharing one dbSNP VCF):
#   sbatch ... --mode dedup --bqsr --error-rate \
#     --snp-vcf /path/to/Homo_sapiens_assembly38.dbsnp138.vcf.gz
#
# QUICK START (dedup, --known-sites auto-enables BQSR, shared for error rate):
#   sbatch ... --mode dedup --error-rate \
#     --known-sites /path/to/Homo_sapiens_assembly38.dbsnp138.vcf.gz
#
# QUICK START (v2.0.19: one sample in stages, each its own job with its own resources):
#   ... --stop-after 03     steps 01-03 (trimming; cutadapt uses all --threads)
#   ... --stop-after 07     steps 04-07 (unaligned BAM, UMIs, back to FASTQ; few cores)
#   ... --stop-after 08     step 08 (alignment; the aligner uses all --threads)
#   ...                     steps 09-24 (same command without --stop-after)
#   Same arguments and --output-dir every time; each run continues from the checkpoints. The job-array wrapper
#   (slurm/submit_twist_array.sh) does this by default, with one job array per stage.
#
# QUICK START (v2.0.18: run files once per run; only relevant for runs that are part of a larger run):
#   Normal runs need nothing: the flowchart and the MultiQC report are made as before. The job-array wrapper
#   (slurm/submit_twist_array.sh) passes --no-run-files to every sample and makes them once with --run-files-only.
#
# QUICK START (v2.0.17: one run per --output-dir; a failing tool stops its sample with the tool's exit status):
#   A second run on the same --output-dir stops at start-up ("Another pipeline run is using ..."): wait for the first
#   one, or use another --output-dir. A lock left by a killed run is removed automatically when sacct or the PID shows
#   that run is gone; otherwise, and only if you are sure nothing is using the directory, add --break-lock.
#   After "FAILED: <tool> (exit N)": fix the cause and re-run the SAME command with the SAME --output-dir (no --force).
#
# QUICK START (v2.0.16: end-tolerant duplicate sweep, step 13E; on by default in dedup mode with --umi-edits > 0):
#   sbatch ... --mode dedup --vcr                 (= --end-tolerance 5; the VCR BAM is made from the swept BAM)
#   the v2.0.15 records again: --no-end-sweep     another tolerance: --end-tolerance 3   (0-50 bp; above 10 warns)
#   A FINISHED v2.0.15 run is brought up to date by re-running the SAME command with the SAME --output-dir: step 13E
#   runs once on the final BAM, then the post-final QC (19-22), step 24 and step 23 are recomputed on the swept BAM;
#   nothing before 13E is repeated. It needs the full BAM: not after --vcr-only (use --no-end-sweep, or --force).
#   To compare tolerances run once WITHOUT --cleanup and --cleanup-intermediate: the un-swept BAM then stays in
#   tmp/{SAMPLE}/ and a changed --end-tolerance is redone from it in minutes. With them, only --force (all from FASTQ).
#   Consensus mode and --umi-edits 0 are not changed (no sweep).
#
# QUICK START (v2.0.15: proper-pair gate on by default, in step 13D and in the VCR BAM):
#   sbatch ... --mode dedup --vcr                 (= gate: flag 0x2 and |TLEN| <= --max-insert 1000)
#   v2.0.14 filters again: --no-dedup-proper-pair --no-vcr-proper-pair
#   flag 0x2 only (no length cap, far same-contig junk pairs stay): --max-insert 0
#
# QUICK START (v2.0.14: UMI-tolerant duplicate marking is the default in dedup mode):
#   sbatch ... --mode dedup                       (= --umi-edits 1 --dedup-strands collapse)
#   exact UMI as in v2.0.13: --umi-edits 0        very noisy run: --umi-edits 2
#
# QUICK START (v2.0.13: bwa-mem2 when available + variant-calling-ready BAM only):
#   sbatch ... --mode dedup --aligner auto --vcr --vcr-only
#   (keep both BAMs: leave out --vcr-only;  stricter MAPQ: --vcr-min-mapq 20)
#
# ADD / REBUILD THE VCR BAM OF A RUN THAT IS ALREADY FINISHED (v2.0.15: the raw FASTQs may be gone):
#   re-run the SAME command with the SAME --output-dir plus --vcr [--vcr-only];
#   every finished step is skipped (checkpoints) and only step 23 runs. A VCR BAM made by v2.0.13/14,
#   or with other VCR settings, is rebuilt (the marker stores the settings); do NOT add --force.
# ==============================================================================
#SBATCH --partition=cpu_r6515
#SBATCH --job-name=twist_umi_preprocess
#SBATCH --cpus-per-task=60
#SBATCH --mem=450G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

readonly SCRIPT_VERSION="2.0.19"
readonly SCRIPT_NAME="$(basename "${BASH_SOURCE[0]}")"
readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SCRIPT_START="$(date '+%Y-%m-%dT%H:%M:%S')"
readonly SCRIPT_AUTHOR="Nick Veltmaat"

# -- Thread / memory defaults --------------------------------------------------
THREADS="${SLURM_CPUS_PER_TASK:-8}"
JAVA_MEM=""
BWA_CHUNK=100000000

# -- Module versions -----------------------------------------------------------
MOD_BWA="BWA/0.7.17-GCCcore-11.3.0"
MOD_SAMTOOLS="SAMtools/1.17-GCCcore-11.3.0"
MOD_FASTQC="FastQC/0.12.1-Java-11-LTS"
MOD_CUTADAPT="cutadapt/4.2-GCCcore-11.3.0"
MOD_PICARD="picard/2.27.5-Java-15"
MOD_FGBIO="fgbio/2.2.1-Java-8"
MOD_GATK="GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
MOD_MULTIQC="multiqc/1.22.3-GCCcore-11.3.0"
MOD_R="R/4.4.2-foss-2022a-bare"
BASE_MODULES=""

# -- Adapter sequences ---------------------------------------------------------
ADAPTER_R1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

# -- Twist UMI pipeline parameters --------------------------------------------
MIN_READS="2 1 1"
ERROR_RATE_PRE_UMI=45
ERROR_RATE_POST_UMI=30
MIN_BASE_QUALITY=30
GROUP_MIN_MAPQ=10
GROUP_EDITS=1             # --umi-edits: UMI mismatches tolerated (both modes); dedup mode: 0 = exact UMI (v2.0.13)
DEDUP_STRANDS="collapse"  # --dedup-strands: collapse | keep   (dedup mode)
UMI_CANON_AWK=""          # written by write_umi_canon_awk() into {output-dir}/tmp
FG_HAS_GROUPING_METRICS=false       # set by probe_fgbio_features() from the fgbio help text
CUTADAPT_MIN_LENGTH=36
CUTADAPT_QUALITY=20

# -- Feature flags -------------------------------------------------------------
PIPELINE_MODE="consensus"   # consensus | dedup
UMI_MODE="auto"             # auto | header | inline
READ_STRUCTURE="5M2S+T 5M2S+T"  # fgbio read structure for inline UMI mode
DO_BQSR=false
DO_ERROR_RATE=false
DO_CLEANUP=false
DO_INTERMEDIATE_CLEANUP=false
DO_BG_QC=false
PARALLEL_SAMPLES=1
FORCE=false
BREAK_LOCK=false            # v2.0.17: remove an existing output-directory lock without checking its owner
NO_RUN_FILES=false          # v2.0.18: skip the run-level files (flowchart, MultiQC config + report)
RUN_FILES_ONLY=false        # v2.0.18: make only the run-level files, then stop
STOP_AFTER=""               # v2.0.19: 03 | 07 | 08: stop every sample after that step (one stage of a staged run)

# -- Aligner (v2.0.13) ---------------------------------------------------------
ALIGNER="auto"            # auto | bwa-mem2 | bwa   (auto: bwa-mem2 if usable, else bwa)
MOD_BWAMEM2=""            # module name; empty = auto-detect via 'module avail', then PATH
BWAMEM2_BIN=""            # explicit bwa-mem2 executable (overrides module / PATH)
# Resolved once by resolve_aligner() in main(), before samples are launched:
ALIGNER_CMD="bwa"         # command that steps 08/16 run
ALIGNER_MODULE=""         # module loaded for the aligner ("" = none needed)
ALIGNER_VERSION=""        # version string for logs / flowchart
ALIGNER_REASON=""         # why this aligner was chosen
# stderr lines dropped from the sample log: bwa [M::] progress + bwa-mem2 banner,
# per-chunk and runtime-profile output (all tab-indented / [0000] / '* ' lines).
# Anything else (warnings, errors) is kept.
ALIGNER_NOISE_RE='^\[M::|^[[:space:]]|^$|^-+$|^\[0000\]|^Looking to launch|^Launching executable|^Executing in|^\* |^[0-9],[[:space:]]|^[0-9]\. Memory pre-allocation|^No\. of OMP threads|^Processor is running|^Runtime profile:|^Important parameter settings'

# -- Variant-calling-ready (VCR) BAM, step 23 (v2.0.13) -------------------------
DO_VCR=false
VCR_DROP="both"           # supplementary | secondary | both
VCR_MIN_MAPQ=1            # 0 = no MAPQ filter; 1 = drop only MAPQ-0 (ambiguous multi-mappers)
VCR_ONLY=false            # true = delete the full final BAM once the VCR BAM is verified

# -- Proper-pair gate (v2.0.15) -------------------------------------------------
# Keeps only properly paired reads (samtools flag 0x2) whose template length is at most
# MAX_INSERT, in step 13D (before fgbio GroupReadsByUmi) and in step 23 (VCR BAM).
# Why: a "junk mate" (poly-G dark R2, or a 30-50 bp MAPQ-0 stub on a random contig) gives
# every PCR copy of ONE molecule a different duplicate key, so the copies never collapse.
DEDUP_PROPER_PAIR=true    # --dedup-proper-pair on|off : gate in step 13D (only when --umi-edits > 0)
VCR_PROPER_PAIR=true      # --vcr-proper-pair  on|off : gate in step 23
MAX_INSERT=1000           # --max-insert INT : also require |TLEN| <= INT bp (0 = flag 0x2 only)

# -- End-tolerant duplicate sweep, step 13E (v2.0.16) ---------------------------
# Templates with the same canonical UMI pair whose two unclipped 5' ends are both within END_TOLERANCE
# bases are ONE molecule (dedup mode, only with --umi-edits > 0); the best template is kept.
# Why: ragged 5' soft-clips give PCR copies of one molecule different duplicate keys (class C2).
END_TOLERANCE=5           # --end-tolerance INT (bases); 0 = off (= the v2.0.15 records); --no-end-sweep = 0
END_SWEEP_OPT_SEEN=false  # set by parse_args when --end-tolerance / --no-end-sweep was given (warning only)
END_SWEEP_SCAN_AWK=""     # the three awk programs are written by write_end_sweep_awk() into {output-dir}/tmp
END_SWEEP_CLUSTER_AWK=""
END_SWEEP_APPLY_AWK=""

# -- Required arguments --------------------------------------------------------
INPUT_DIR=""
INPUT_DIR_MISSING=false   # v2.0.15: set by validate_inputs() when --input-dir does not exist but no sample needs it
OUTPUT_DIR=""
SAMPLE_SHEET=""
REFERENCE=""
TARGET_BED=""
BAIT_BED=""
KNOWN_SITES_LIST=()
SNP_VCF_LIST=()
REFERENCE_DICT=""
TARGET_INTERVAL_LIST=""
BAIT_INTERVAL_LIST=""
LOGFILE=""
CHECKPOINT_BASE=""

# -- Module caching (per-process) ----------------------------------------------
_LAST_TOOLSET=""

# ==============================================================================
# LOGGING
# ==============================================================================
_ts()   { date '+%H:%M:%S'; }
log()   { printf "[%s INFO ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}"; }
warn()  { printf "[%s WARN ]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
error() { printf "[%s ERROR]  %s\n"  "$(_ts)" "$*" | tee -a "${LOGFILE:-/dev/null}" >&2; }
step()  { printf "\n======  %s  ======\n" "$*"      | tee -a "${LOGFILE:-/dev/null}"; }
die()   { error "$*"; exit 1; }

# v2.0.17: the exit status is taken from the tool itself. Before, '$?' inside 'if ! cmd; then' was the status of
# the negation (0), so a failed tool was logged as "exit 0", run_tool returned 0 and the sample went on.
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

check_output() {
    local file="$1" label="${2:-output file}"
    [[ -f "$file" && -s "$file" ]] || die "Expected ${label} not found or empty: ${file}"
}

do_intermediate_cleanup() {
    [[ "$DO_INTERMEDIATE_CLEANUP" != true ]] && return
    local label="$1"; shift
    log "  [CLEANUP] Removing intermediates after ${label}"
    local f sz
    for f in "$@"; do
        [[ -e "$f" || -L "$f" ]] || continue
        sz=$(du -sh "$f" 2>/dev/null | awk '{print $1}') || sz="?"
        rm -f "$f" "${f%.bam}.bai" "${f}.bai"
        log "    Removed: $(basename "$f") [${sz}]"
    done
}

# v2.0.19: --stop-after. True (and logged) when this sample's run ends after step $2; process_sample then returns.
# Called only where no background job of an earlier step is running; the next stage resumes from the checkpoints.
_stop_here() {
    [[ -n "$STOP_AFTER" && "$STOP_AFTER" == "$2" ]] || return 1
    step "[${1}] STOPPED after step ${2} (--stop-after); a run without it continues from the checkpoints"
    return 0
}

# ==============================================================================
# BACKGROUND JOB HELPERS
# ==============================================================================
_BG_PIDS=()
_BG_NAMES=()
_BG_LOGS=()

bg_submit() {
    local label="$1" bg_log="$2"; shift 2
    log "  -> ${label} [background]"
    (set -euo pipefail; "$@") >> "$bg_log" 2>&1 &
    _BG_PIDS+=($!)
    _BG_NAMES+=("$label")
    _BG_LOGS+=("$bg_log")
}

# bg_wait_all [--nonfatal]
bg_wait_all() {
    local nonfatal=false
    [[ "${1:-}" == "--nonfatal" ]] && nonfatal=true
    local any_failed=false i
    for i in "${!_BG_PIDS[@]}"; do
        local pid="${_BG_PIDS[$i]}" name="${_BG_NAMES[$i]}" bg_log="${_BG_LOGS[$i]}"
        if wait "$pid"; then
            log "  [OK] ${name} [background done]"
        else
            if [[ "$nonfatal" == true ]]; then
                warn "  ${name} [background FAILED -- non-fatal]"
            else
                error "  FAILED: ${name} [background]"; any_failed=true
            fi
        fi
        [[ -f "$bg_log" ]] && { cat "$bg_log" >> "${LOGFILE}"; rm -f "$bg_log"; }
    done
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()
    [[ "$any_failed" == true ]] && return 1
    return 0
}

# ==============================================================================
# OUTPUT DIRECTORY LOCK (v2.0.17)
# ==============================================================================
# One run per --output-dir. Two runs in one directory rewrite the shared files in tmp/ at start-up, use the same
# per-sample temporary names and remove each other's tmp/<SAMPLE>. The lock is the directory
# {output-dir}/.pipeline.lock (mkdir is atomic, also on shared file systems) with a file 'owner': host, pid, job,
# started (tab-separated). It is removed by the EXIT trap of the main shell only; the sample subshells do not run it.
LOCK_DIR=""
LOCK_PID=""

# lock_field DIR KEY -> the value of KEY in DIR/owner (empty when missing)
lock_field() { awk -F'\t' -v k="$2" '$1 == k { v = $2 } END { print v }' "$1/owner" 2>/dev/null || true; }

# lock_owner_state DIR -> "alive|reason", "dead|reason" or "unknown|reason"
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

# EXIT trap: only the shell that took the lock removes it, and only while 'owner' names this run (or is not written
# yet: a signal right after mkdir)
release_output_lock() {
    [[ -n "$LOCK_PID" && "$BASHPID" == "$LOCK_PID" ]] || return 0
    local p; p="$(lock_field "$LOCK_DIR" pid)"
    [[ -z "$p" || "$p" == "$$" ]] && rm -rf "$LOCK_DIR"
    return 0
}

acquire_output_lock() {
    LOCK_DIR="${OUTPUT_DIR}/.pipeline.lock"
    local try state reason
    # Set BEFORE mkdir, so that a signal between mkdir and writing 'owner' still removes the lock. Without the
    # HUP/INT/TERM traps bash ends on scancel / the time limit without running the EXIT trap. Until LOCK_PID is set
    # the EXIT trap does nothing (a refused run leaves the other run's lock alone).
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

# ==============================================================================
# USAGE
# ==============================================================================
usage() {
cat <<EOF
USAGE
  bash   ${SCRIPT_NAME} [OPTIONS]
  sbatch ${SCRIPT_NAME} [OPTIONS]

REQUIRED
  --input-dir   DIR   Directory containing demultiplexed FASTQ.gz files
                      (v2.0.15: the raw FASTQs are only read when step 01 or the UMI auto-detect of
                      step 06 still has to run. Re-running a finished sample, e.g. to add --vcr,
                      works after the raw FASTQs have been moved away.)
  --output-dir  DIR   Output directory (created if absent)
  --sample-sheet FILE One sample ID per line
  --reference   FILE  Reference FASTA (requires .fai and .dict)
  --target-bed  FILE  Target-regions BED file

MODE
  --mode STR    Processing mode: consensus | dedup  [default: consensus]
                  consensus: fgbio duplex consensus calling (steps 01-18)
                             Final BAM: {SAMPLE}.consensus.bam
                  dedup:     UMI-tolerant duplicate marking (v2.0.14): fgbio
                             GroupReadsByUmi (paired, --umi-edits), one UMI per family,
                             then picard MarkDuplicates (BARCODE_TAG=RX, DUPLEX_UMI,
                             REMOVE_DUPLICATES=true)
                             Final BAM: {SAMPLE}.dedup.bam

OPTIONAL
  --bait-bed    FILE  Bait/probe BED  [default: same as target]
  --known-sites FILE  VCF for BQSR (repeat; auto-enables BQSR)
  --bqsr              Explicitly enable BQSR (needs --known-sites or --snp-vcf)
  --snp-vcf     FILE  VCF of known SNPs for ErrorRateByReadPosition (repeat)
  --error-rate        Enable fgbio ErrorRateByReadPosition (pre + post BAM).
                      Requires --snp-vcf, or auto-shared from --known-sites.
  --umi-mode    STR   UMI extraction mode: auto | header | inline  [default: auto]
                        auto:   probe first read name to detect format
                        header: UMI in read name (fgbio CopyUmiFromReadName)
                        inline: UMI in read sequence (fgbio ExtractUmisFromBam)
  --read-structure STR  Read structure for inline UMI mode  [default: "5M2S+T 5M2S+T"]
                        Twist standard: 5bp UMI, 2bp skip, template (both reads)
  --parallel-samples N  Run N samples concurrently  [default: 1]
  --bg-qc             Overlap QC/metrics steps with adjacent pipeline steps
  --threads     INT   Total CPUs  [default: \$SLURM_CPUS_PER_TASK or 8]
  --java-mem    STR   JVM heap, e.g. 12g  [default: auto-derived from SLURM]
  --min-reads   STR   fgbio CallDuplexConsensusReads min-reads  [default: "${MIN_READS}"]
  --bwa-chunk   INT   bwa / bwa-mem2 -K chunk size  [default: ${BWA_CHUNK}]
  --group-min-mapq INT  fgbio GroupReadsByUmi --min-map-q (consensus mode)
                        [default: ${GROUP_MIN_MAPQ}]
  --umi-edits INT     UMI mismatches allowed when reads are grouped into one molecule
                      (fgbio GroupReadsByUmi --edits, summed over both UMI halves)
                      [default: ${GROUP_EDITS}]
                        dedup:     reads are grouped, every family gets ONE UMI, then
                                   picard MarkDuplicates runs.  0 = exact UMI (v2.0.13)
                                   With N > 0 the BAM keeps primary alignments of fully mapped
                                   pairs only (N-in-UMI pairs, pairs with an unmapped read or
                                   mate and secondary/supplementary records are left out; since
                                   v2.0.15 also pairs that are not properly paired, see the
                                   PROPER-PAIR GATE below; the counts are logged and in the
                                   MultiQC table)
                        consensus: fgbio GroupReadsByUmi --edits
  --dedup-strands STR dedup mode: collapse | keep  [default: ${DEDUP_STRANDS}]
                        collapse: top- and bottom-strand copies of one molecule count
                                  as ONE (picard DUPLEX_UMI=true, as in v2.0.13)
                        keep:     one pair per strand is kept (DUPLEX_UMI=false); the MI
                                  tag (.../A, .../B) then shows duplex support
  --cleanup           Remove per-sample tmp directory on success
  --cleanup-intermediate  Remove large intermediates as soon as safe
  --force             Ignore checkpoints; re-run all steps
  --break-lock        (v2.0.17) Remove the lock {output-dir}/.pipeline.lock without checking
                      whether its run is still alive. Only for a lock left by a run that is
                      known to be gone (a lock of a finished or killed run is removed
                      automatically when sacct or the PID shows it is gone)
  --no-run-files      (v2.0.18) Do not make the files that describe the whole run: the
                      flowchart, the MultiQC config and the MultiQC report. For runs that are
                      one part of a larger run (the job-array wrapper in slurm/ makes them
                      once, with --run-files-only)
  --run-files-only    (v2.0.18) Make only those files in --output-dir (pipeline_flowchart.md,
                      pipeline_flowchart.html, qc/multiqc_config.yaml) and stop: no samples,
                      no MultiQC. Needs the same arguments as the samples' runs
  --stop-after STEP   (v2.0.19) Stop every sample after step 03 (trimming), 07 (unaligned BAM
                      and UMIs, back to FASTQ) or 08 (alignment). A run with the same
                      arguments and without --stop-after (or with a later step) continues
                      from the checkpoints. Lets each part run as its own job with its own
                      resources (the staged mode of slurm/submit_twist_array.sh)
  --base-modules STR  Space-separated extra modules to load first

ALIGNER  (v2.0.13)
  --aligner STR       auto | bwa-mem2 | bwa   [default: ${ALIGNER}]
                        auto:     bwa-mem2 if its executable AND index are found,
                                  otherwise bwa (alignments are identical; only speed differs)
                        bwa-mem2: require bwa-mem2; stops early with build instructions
                        bwa:      classic bwa 0.7.x
  --mod-bwamem2 STR   bwa-mem2 module  [default: auto-detect with 'module avail', then PATH]
  --bwamem2-bin FILE  bwa-mem2 executable (used instead of a module)
                      One-time index build (needs ~90 GB RAM for hg38, use sbatch):
                        bwa-mem2 index /path/to/reference.fasta

VARIANT-CALLING-READY BAM  (v2.0.13, optional step 23)
  --vcr               Also write {SAMPLE}.{mode}.vcr.bam from the final BAM
                      (v2.0.16: in dedup mode the final BAM is the swept one, see END-TOLERANT SWEEP)
  --vcr-drop STR      supplementary | secondary | both  [default: ${VCR_DROP}]
                        bwa mem writes no secondary records without -a, so for this
                        pipeline 'secondary' removes nothing
  --vcr-min-mapq INT  Also drop records with MAPQ < INT.  0 = off.  [default: ${VCR_MIN_MAPQ}]
                        1 removes only MAPQ-0 reads (ambiguous multi-mappers)
  --vcr-only          Implies --vcr. Once the VCR BAM is verified and all QC on the
                      full BAM is done, delete the full final BAM + index.
                      [default: keep both]
  Since v2.0.15 the VCR checkpoint remembers the settings the VCR BAM was built with (--vcr-drop,
  --vcr-min-mapq, --vcr-proper-pair, --max-insert). To add the VCR BAM to a finished run, or to
  rebuild it with other settings: re-run the SAME command with the SAME --output-dir and the new
  options. Only step 23 (+ its QC) runs again; the raw FASTQs may be gone.

PROPER-PAIR GATE  (v2.0.15)
  A "junk mate" (a poly-G dark R2, or a 30-50 bp MAPQ-0 stub on a random contig) is mapped, so it
  survives every earlier filter. It gives each PCR copy of ONE molecule a different duplicate key
  (picard and fgbio use the unclipped 5' positions of BOTH reads), so the copies are never
  collapsed and one error is counted as several molecules. The gate removes such pairs.
  --dedup-proper-pair [on|off]
                      Step 13D (dedup mode, only with --umi-edits > 0): keep only properly paired
                      reads (flag 0x2) with |template length| <= --max-insert, BEFORE grouping
                      and duplicate marking.  [default: on]   Costs ~1-3 % of the pairs; the
                      counts are logged and shown in the MultiQC table {SAMPLE}_dedup_umi.
  --no-dedup-proper-pair   Same as --dedup-proper-pair off (= v2.0.14 behaviour)
  --vcr-proper-pair [on|off]
                      Step 23: the same gate for the VCR BAM.  [default: on]
  --no-vcr-proper-pair     Same as --vcr-proper-pair off
  --max-insert INT    Largest |template length| the gate keeps, in bp.  [default: ${MAX_INSERT}]
                      0 = test flag 0x2 only. Needed because picard MergeBamAlignment (step 09)
                      sets 0x2 for every same-contig FR pair, however far apart the mates are.

END-TOLERANT DUPLICATE SWEEP  (v2.0.16, dedup mode, step 13E)
  picard and fgbio call two read pairs copies of ONE molecule only when the unclipped 5' positions of BOTH
  reads are identical. Variable 5' soft-clips (5-26 bp in the IGV dumps) move that position by a few bases
  per copy, so the copies are not collapsed and one error is counted as several molecules (class C2).
  Step 13E merges read pairs with the same UMI pair on the same contig whose two unclipped 5' ends are both
  within T bases of each other (single linkage). The best pair (highest MAPQ, then fewest clipped 5' bases) is
  kept, the others are removed with both mates. Runs on the finished 13D BAM, before all QC and the VCR step.
  --end-tolerance INT  T in bp (0-50).  [default: ${END_TOLERANCE}]   0 = off.  Needs --mode dedup and --umi-edits > 0
                      (--umi-edits 0 stays the v2.0.13 path, as with the proper-pair gate).
                      5 was chosen with a margin: 3 already resolves the three dumped sites (EP300, CREBBP,
                      KMT2D p5); above 10 bp the cost grows quickly.
  --no-end-sweep      Same as --end-tolerance 0: the records of v2.0.15 (the last of the two options wins).
  Cost: a real molecule is lost when it starts within T bp of another real molecule with the same UMI pair.
  Simulated at T = 5: about 0.4 % of the unique molecules at 1,000x, 1.4 % at 3,000x, 5 % at 12,000x
  (sensitivity only; no false positives are created). Counts: log, MultiQC table {SAMPLE}_endsweep and
  {SAMPLE}_endsweep_merged_molecules.tsv.gz (every merged molecule: kept and removed read names).
  NOT corrected: copies whose UMI carries an error (the UMI must match exactly here), class B (both mates of
  one template counted by a read-based caller), mismapped reads (KMT2C-like), independent molecules with the same
  fragment ends (EBF1-like). Consensus mode is not changed (see the v2.0.16 notes in the script header).
  The un-swept BAM stays in tmp/{SAMPLE}/ until --cleanup-intermediate / --cleanup removes it. While it exists, a
  re-run with another --end-tolerance (or --no-end-sweep) puts it back and sweeps again. To try other values,
  run once WITHOUT --cleanup and --cleanup-intermediate. Without it: --force (recompute from the FASTQs).
  Resume rules (checkpoint 13E_end_sweep stores the settings): same settings = skipped; a finished v2.0.15 run
  re-run with this version gets only 13E, the post-final QC (19-22, 24) and the VCR BAM (23) recomputed.
  --vcr-only deletes the full BAM, so a directory finished that way (for example by v2.0.15) cannot be swept
  afterwards: step 13E stops and names the ways out (--no-end-sweep to keep the results as they are, or --force).

FINAL-BAM DIAGNOSTICS  (v2.0.16, step 24, both modes)
  One read-only pass over the final BAM: MAPQ classes of the primary mapped reads (bar graph) and the share of
  templates with a soft/hard clip of >= 3 bases at a 5' end (table). MultiQC: {SAMPLE}_final. QC only, never fatal.

MODULE OVERRIDES
  --mod-bwa/bwamem2/samtools/fastqc/cutadapt/picard/fgbio/gatk/multiqc/r STR

  --help              Print this message and exit

VCF SHARING (BQSR + ErrorRateByReadPosition)
  --known-sites auto-enables BQSR and can be shared with --error-rate:
    --error-rate --known-sites /path/to/dbsnp138.vcf.gz
  --snp-vcf can be shared with --bqsr:
    --bqsr --error-rate --snp-vcf /path/to/dbsnp138.vcf.gz

OUTPUTS
  {output-dir}/pipeline_flowchart.md    Mermaid source + step table
  {output-dir}/pipeline_flowchart.html  Rendered flowchart (open in browser)
  PDF: open HTML -> File -> Print -> Save as PDF
       chromium-browser --headless --print-to-pdf=flowchart.pdf flowchart.html

NIBBLER CLUSTER -- RECOMMENDED (cpu_r6515, 64 CPUs, 514 GB)
  Strategy B: --cpus-per-task=60 --mem=450G --parallel-samples 6 --bg-qc

EOF
}

# ==============================================================================
# ARGUMENT PARSING
# ==============================================================================
# v2.0.15: on|off words for the proper-pair options. Prints true/false; returns 1 (and
# prints nothing) for any other word, so a following option is never swallowed.
_opt_bool_value() {
    case "${1,,}" in
        on|true|yes|1)   printf 'true'  ;;
        off|false|no|0)  printf 'false' ;;
        *)               return 1 ;;
    esac
}

parse_args() {
    [[ $# -eq 0 ]] && { usage; exit 0; }
    local _opt _val
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --input-dir)             INPUT_DIR="$2";              shift 2 ;;
            --output-dir)            OUTPUT_DIR="$2";             shift 2 ;;
            --sample-sheet)          SAMPLE_SHEET="$2";           shift 2 ;;
            --reference)             REFERENCE="$2";              shift 2 ;;
            --target-bed)            TARGET_BED="$2";             shift 2 ;;
            --bait-bed)              BAIT_BED="$2";               shift 2 ;;
            --mode)                  PIPELINE_MODE="$2";          shift 2 ;;
            --umi-mode)              UMI_MODE="$2";               shift 2 ;;
            --read-structure)        READ_STRUCTURE="$2";         shift 2 ;;
            --known-sites)           KNOWN_SITES_LIST+=("$2");    shift 2 ;;
            --bqsr)                  DO_BQSR=true;                shift   ;;
            --snp-vcf)               SNP_VCF_LIST+=("$2");        shift 2 ;;
            --error-rate)            DO_ERROR_RATE=true;          shift   ;;
            --threads)               THREADS="$2";                shift 2 ;;
            --java-mem)              JAVA_MEM="$2";               shift 2 ;;
            --min-reads)             MIN_READS="$2";              shift 2 ;;
            --bwa-chunk)             BWA_CHUNK="$2";              shift 2 ;;
            --group-min-mapq)        GROUP_MIN_MAPQ="$2";         shift 2 ;;
            --umi-edits)             GROUP_EDITS="$2";            shift 2 ;;
            --dedup-strands)         DEDUP_STRANDS="$2";          shift 2 ;;
            --aligner)               ALIGNER="$2";                shift 2 ;;
            --mod-bwamem2)           MOD_BWAMEM2="$2";            shift 2 ;;
            --bwamem2-bin)           BWAMEM2_BIN="$2";            shift 2 ;;
            --vcr)                   DO_VCR=true;                 shift   ;;
            --vcr-drop)              VCR_DROP="$2";               shift 2 ;;
            --vcr-min-mapq)          VCR_MIN_MAPQ="$2";           shift 2 ;;
            --vcr-only)              VCR_ONLY=true; DO_VCR=true;  shift   ;;
            # v2.0.15 proper-pair gate. A bare flag means "on"; "on|off" may follow.
            --dedup-proper-pair|--vcr-proper-pair)
                _opt="$1"
                if [[ $# -ge 2 ]] && _val="$(_opt_bool_value "$2")"; then shift 2
                else _val="true"; shift; fi
                if [[ "$_opt" == "--dedup-proper-pair" ]]; then DEDUP_PROPER_PAIR="$_val"
                else VCR_PROPER_PAIR="$_val"; fi ;;
            --no-dedup-proper-pair)  DEDUP_PROPER_PAIR=false;     shift   ;;
            --no-vcr-proper-pair)    VCR_PROPER_PAIR=false;       shift   ;;
            --max-insert)            MAX_INSERT="$2";             shift 2 ;;
            # v2.0.16 end-tolerant duplicate sweep (step 13E). The last of the two options wins.
            --end-tolerance)         END_TOLERANCE="$2"; END_SWEEP_OPT_SEEN=true; shift 2 ;;
            --no-end-sweep)          END_TOLERANCE=0;    END_SWEEP_OPT_SEEN=true; shift   ;;
            --parallel-samples)      PARALLEL_SAMPLES="$2";       shift 2 ;;
            --bg-qc)                 DO_BG_QC=true;               shift   ;;
            --cleanup)               DO_CLEANUP=true;             shift   ;;
            --cleanup-intermediate)  DO_INTERMEDIATE_CLEANUP=true; shift  ;;
            --force)                 FORCE=true;                  shift   ;;
            --break-lock)            BREAK_LOCK=true;             shift   ;;
            --no-run-files)          NO_RUN_FILES=true;           shift   ;;
            --run-files-only)        RUN_FILES_ONLY=true;         shift   ;;
            --stop-after)            STOP_AFTER="$2";             shift 2 ;;
            --base-modules)          BASE_MODULES="$2";           shift 2 ;;
            --mod-bwa)               MOD_BWA="$2";                shift 2 ;;
            --mod-samtools)          MOD_SAMTOOLS="$2";           shift 2 ;;
            --mod-fastqc)            MOD_FASTQC="$2";             shift 2 ;;
            --mod-cutadapt)          MOD_CUTADAPT="$2";           shift 2 ;;
            --mod-picard)            MOD_PICARD="$2";             shift 2 ;;
            --mod-fgbio)             MOD_FGBIO="$2";              shift 2 ;;
            --mod-gatk)              MOD_GATK="$2";               shift 2 ;;
            --mod-multiqc)           MOD_MULTIQC="$2";            shift 2 ;;
            --mod-r)                 MOD_R="$2";                  shift 2 ;;
            --help|-h)               usage; exit 0 ;;
            *) die "Unknown argument: '$1'. See --help." ;;
        esac
    done
    # v2.0.18: checked here, before the output directory or its lock is made
    [[ "$NO_RUN_FILES" == true && "$RUN_FILES_ONLY" == true ]] \
        && die "--no-run-files and --run-files-only exclude each other"
    # v2.0.19: only where no background job of an earlier step is running
    [[ -z "$STOP_AFTER" || "$STOP_AFTER" == "03" || "$STOP_AFTER" == "07" || "$STOP_AFTER" == "08" ]] \
        || die "--stop-after must be 03, 07 or 08 (got: '${STOP_AFTER}')"
    return 0
}

# ==============================================================================
# AUTO-DERIVE java-mem FROM SLURM MEMORY
# ==============================================================================
derive_java_mem() {
    [[ -n "$JAVA_MEM" ]] && return
    local mem_mb=0
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        mem_mb="$SLURM_MEM_PER_NODE"
    elif [[ -n "${SLURM_MEM_PER_CPU:-}" && -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
        mem_mb=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK ))
    fi
    if [[ $mem_mb -gt 0 ]]; then
        local per_sample_mb=$(( mem_mb / PARALLEL_SAMPLES ))
        local heap_mb=$(( per_sample_mb * 60 / 100 ))
        local heap_gb=$(( heap_mb / 1024 ))
        [[ $heap_gb -lt 4  ]] && heap_gb=4
        [[ $heap_gb -gt 24 ]] && heap_gb=24
        JAVA_MEM="${heap_gb}g"
        log "Auto-derived java-mem: ${JAVA_MEM}  (SLURM_MEM_PER_NODE=${mem_mb} MB, parallel_samples=${PARALLEL_SAMPLES})"
    else
        JAVA_MEM="8g"
        log "java-mem defaulting to ${JAVA_MEM} (no SLURM memory info)"
    fi
}

# ==============================================================================
# RAM SUFFICIENCY CHECK
# Called after derive_java_mem() and validate_inputs() so JAVA_MEM,
# PIPELINE_MODE, and PARALLEL_SAMPLES are all finalised.
# ==============================================================================
check_ram() {
    local heap_gb
    heap_gb=$(echo "$JAVA_MEM" | sed 's/[^0-9]//g')
    [[ -z "$heap_gb" || "$heap_gb" -eq 0 ]] && heap_gb=8

    local eff_threads=$(( THREADS / PARALLEL_SAMPLES ))
    eff_threads=$(( eff_threads < 1 ? 1 : eff_threads ))

    # aligner memory (v2.0.13): bwa hg38 index ~3 GB + ~0.5 GB per thread;
    # bwa-mem2 loads the whole index into every process (~10 GB for hg38) plus
    # per-thread buffers, and processes cannot share it -> ~12 GB + threads/4.
    local bwa_gb
    if [[ "$ALIGNER" == "bwa-mem2" ]]; then
        bwa_gb=$(( 12 + eff_threads / 4 ))
    else
        bwa_gb=$(( 3 + eff_threads / 2 ))
    fi
    # JVM: heap + ~50% GC/metaspace overhead
    local java_gb=$(( heap_gb + heap_gb / 2 ))

    local per_sample_est ovh_gb
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        # Two bwa passes + fgbio consensus; overlap possible with --bg-qc
        ovh_gb=6
    else
        # One bwa + picard MarkDuplicates; v2.0.14: UMI-tolerant step 13D also runs an
        # fgbio JVM and samtools sort buffers (not with --umi-edits 0)
        if (( GROUP_EDITS > 0 )); then ovh_gb=8; else ovh_gb=3; fi
    fi
    per_sample_est=$(( bwa_gb + java_gb + ovh_gb ))
    local total_est=$(( per_sample_est * PARALLEL_SAMPLES ))

    local avail_gb=0
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        avail_gb=$(( SLURM_MEM_PER_NODE / 1024 ))
    elif [[ -n "${SLURM_MEM_PER_CPU:-}" && -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
        avail_gb=$(( SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK / 1024 ))
    elif [[ -f /proc/meminfo ]]; then
        local avail_kb
        avail_kb=$(awk '/^MemAvailable:/{print $2}' /proc/meminfo 2>/dev/null) || avail_kb=0
        avail_gb=$(( avail_kb / 1048576 ))
    fi

    if [[ $avail_gb -gt 0 ]]; then
        log "RAM check: ${avail_gb} GB available | ~${total_est} GB estimated"
        log "  (${PARALLEL_SAMPLES} x ~${per_sample_est} GB/sample | ${ALIGNER}~${bwa_gb} + java~${java_gb} + overhead | ${PIPELINE_MODE} mode)"
        if (( total_est > avail_gb )); then
            local safe_n=$(( avail_gb / per_sample_est ))
            [[ $safe_n -lt 1 ]] && safe_n=1
            local rec_mem=$(( total_est + 20 ))
            warn "!!! POTENTIALLY INSUFFICIENT RAM !!!"
            warn "  Available: ${avail_gb} GB  |  Estimated peak: ~${total_est} GB"
            warn "  Risk: pipeline may stall, get OOM-killed, or swap heavily."
            warn "  Option A: reduce --parallel-samples to ${safe_n}"
            warn "  Option B: re-submit with --mem=${rec_mem}G"
            local heap_cap=$(( ( avail_gb * 85 / 100 / PARALLEL_SAMPLES - bwa_gb - ovh_gb ) * 2 / 3 ))
            (( heap_cap < 4 )) && heap_cap=4
            warn "  Option C (usually the effective one): keep the job as it is and add --java-mem ${heap_cap}g"
            warn "    (without --java-mem the heap is derived from --mem / --parallel-samples, so A and B alone make it grow again)"
        elif (( total_est * 100 / avail_gb > 80 )); then
            warn "RAM utilisation >80%: ~${total_est} GB estimated / ${avail_gb} GB available."
            warn "  If jobs are killed, try --parallel-samples $(( PARALLEL_SAMPLES - 1 )) or request more --mem."
        else
            log "  RAM looks sufficient (~${total_est} GB est. / ${avail_gb} GB avail.)"
        fi
    else
        log "RAM check: could not determine available RAM (not in SLURM, /proc/meminfo unreadable)"
    fi
}

# ==============================================================================
# VALIDATION
# NOTE (v2.0.2): validate_inputs() also resolves DO_BQSR and SNP_VCF_LIST via
# VCF sharing. The configuration log block in main() runs AFTER this function
# so that derived flags are correctly reflected in the log.
# ==============================================================================
validate_inputs() {
    local ok=true
    [[ -z "$INPUT_DIR"    ]] && { error "--input-dir required";    ok=false; }
    [[ -z "$OUTPUT_DIR"   ]] && { error "--output-dir required";   ok=false; }
    [[ -z "$SAMPLE_SHEET" ]] && { error "--sample-sheet required"; ok=false; }
    [[ -z "$REFERENCE"    ]] && { error "--reference required";    ok=false; }
    [[ -z "$TARGET_BED"   ]] && { error "--target-bed required";   ok=false; }
    [[ "$ok" == false ]] && die "Missing required arguments. Use --help."

    [[ "$PIPELINE_MODE" == "consensus" || "$PIPELINE_MODE" == "dedup" ]] \
        || die "--mode must be 'consensus' or 'dedup' (got: '${PIPELINE_MODE}')"

    [[ "$UMI_MODE" == "auto" || "$UMI_MODE" == "header" || "$UMI_MODE" == "inline" ]] \
        || die "--umi-mode must be 'auto', 'header', or 'inline' (got: '${UMI_MODE}')"

    [[ -f "$SAMPLE_SHEET" ]] || die "Sample sheet not found: ${SAMPLE_SHEET}"
    # v2.0.15: a missing --input-dir is fatal only if some sample still has to read raw FASTQs
    # (step 01, the merged FASTQs of steps 02/03, or the step-06 UMI auto-detect: see raw_fastq_need).
    # A finished run that is only extended, e.g. with --vcr, works after the FASTQs were moved away.
    if [[ ! -d "$INPUT_DIR" ]]; then
        local _s _first_why="" _need=()
        while IFS= read -r _s; do
            [[ -n "$_s" ]] || continue
            raw_fastq_need "$_s"
            if [[ -n "$_RAW_NEED_WHY" ]]; then
                _need+=("$_s")
                [[ -n "$_first_why" ]] || _first_why="${_s}: ${_RAW_NEED_WHY}"
            fi
        done < <(tr -d '\r' < "$SAMPLE_SHEET" | grep -v '^[[:space:]]*$' | grep -v '^[[:space:]]*#')
        if (( ${#_need[@]} > 0 )); then
            error "Input dir not found: ${INPUT_DIR}"
            error "  ${#_need[@]} sample(s) still need their raw FASTQs, e.g. ${_first_why}"
            [[ "$_first_why" == *": step 06 "* ]] \
                && error "  If step 06 is the only reason, --umi-mode header (or inline) skips the auto-detect and needs no FASTQ."
            die   "  Check --input-dir (the raw FASTQs are read by step 01 and, with --umi-mode auto, by step 06)."
        fi
        INPUT_DIR_MISSING=true
        warn "Input dir not found: ${INPUT_DIR} -- continuing: no sample needs its raw FASTQs (step 01 and the UMI detection are done)"
    fi
    [[ -f "$REFERENCE"    ]] || die "Reference FASTA not found: ${REFERENCE}"
    [[ -f "$TARGET_BED"   ]] || die "Target BED not found: ${TARGET_BED}"
    [[ -f "${REFERENCE}.fai" ]] || die ".fai missing. Run: samtools faidx ${REFERENCE}"

    if   [[ -f "${REFERENCE%.fa}.dict"    ]]; then REFERENCE_DICT="${REFERENCE%.fa}.dict"
    elif [[ -f "${REFERENCE%.fasta}.dict" ]]; then REFERENCE_DICT="${REFERENCE%.fasta}.dict"
    elif [[ -f "${REFERENCE}.dict"        ]]; then REFERENCE_DICT="${REFERENCE}.dict"
    else die ".dict not found for ${REFERENCE}"; fi

    # v2.0.13: the aligner index check moved to resolve_aligner(), because the
    # required files depend on the aligner (bwa: .bwt/.sa; bwa-mem2: .0123 and
    # .bwt.2bit.64) and the aligner can only be resolved once modules work.

    [[ "$ALIGNER" == "auto" || "$ALIGNER" == "bwa-mem2" || "$ALIGNER" == "bwa" ]] \
        || die "--aligner must be 'auto', 'bwa-mem2' or 'bwa' (got: '${ALIGNER}')"
    [[ "$VCR_DROP" == "supplementary" || "$VCR_DROP" == "secondary" || "$VCR_DROP" == "both" ]] \
        || die "--vcr-drop must be 'supplementary', 'secondary' or 'both' (got: '${VCR_DROP}')"
    [[ "$VCR_MIN_MAPQ" =~ ^[0-9]+$ ]] \
        || die "--vcr-min-mapq must be a non-negative integer (got: '${VCR_MIN_MAPQ}')"
    [[ "$GROUP_MIN_MAPQ" =~ ^[0-9]+$ ]] \
        || die "--group-min-mapq must be a non-negative integer (got: '${GROUP_MIN_MAPQ}')"
    [[ "$GROUP_EDITS" =~ ^[0-9]+$ ]] && (( GROUP_EDITS <= 5 )) \
        || die "--umi-edits must be an integer from 0 to 5 (got: '${GROUP_EDITS}')"
    [[ "$DEDUP_STRANDS" == "collapse" || "$DEDUP_STRANDS" == "keep" ]] \
        || die "--dedup-strands must be 'collapse' or 'keep' (got: '${DEDUP_STRANDS}')"
    [[ "$MAX_INSERT" =~ ^[0-9]+$ ]] \
        || die "--max-insert must be a non-negative integer, in bp (got: '${MAX_INSERT}'); 0 = test flag 0x2 only"
    if (( MAX_INSERT > 0 && MAX_INSERT < 300 )); then
        warn "--max-insert ${MAX_INSERT}: shorter than many real fragments (cfDNA ~170 bp, FFPE up to ~300 bp or more); the gate would remove real pairs. The default is 1000."
    fi
    if (( GROUP_EDITS > 2 )); then
        warn "--umi-edits ${GROUP_EDITS}: more than 2 mismatches in a 5+5 bp UMI pair starts to merge different molecules (see the v2.0.14 notes); 1 is the recommended value."
    fi
    # v2.0.16: end-tolerant duplicate sweep (step 13E)
    [[ "$END_TOLERANCE" =~ ^[0-9]+$ ]] && (( END_TOLERANCE <= 50 )) \
        || die "--end-tolerance must be an integer from 0 to 50, in bp (got: '${END_TOLERANCE}'); 0 = sweep off"
    if (( END_TOLERANCE > 10 )); then
        warn "--end-tolerance ${END_TOLERANCE}: above 10 bp the sweep starts to merge independent molecules that share a UMI pair and start close together (a sensitivity cost that grows with depth); the default is 5, 3 is the minimum that resolved the three dumped sites."
    fi
    if [[ "$END_SWEEP_OPT_SEEN" == true ]]; then
        if   [[ "$PIPELINE_MODE" != "dedup" ]]; then
            warn "--end-tolerance / --no-end-sweep have no effect in consensus mode (step 13E is dedup mode only)"
        elif (( GROUP_EDITS == 0 )); then
            warn "--end-tolerance / --no-end-sweep have no effect with --umi-edits 0 (the v2.0.13 path has no sweep, as it has no proper-pair gate)"
        fi
    fi

    for vcf in "${KNOWN_SITES_LIST[@]+"${KNOWN_SITES_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "--known-sites VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index (.tbi/.csi) not found: ${vcf}"
    done
    # --known-sites presence auto-enables BQSR
    [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] && DO_BQSR=true

    for vcf in "${SNP_VCF_LIST[@]+"${SNP_VCF_LIST[@]}"}"; do
        [[ -f "$vcf" ]] || die "--snp-vcf VCF not found: ${vcf}"
        [[ -f "${vcf}.tbi" || -f "${vcf}.csi" ]] || die "VCF index (.tbi/.csi) not found: ${vcf}"
    done

    # VCF sharing: BQSR on but no --known-sites -> use --snp-vcf list
    if [[ "$DO_BQSR" == true && ${#KNOWN_SITES_LIST[@]} -eq 0 ]]; then
        [[ ${#SNP_VCF_LIST[@]} -gt 0 ]] \
            || die "BQSR requires --known-sites or --snp-vcf (shared)"
        KNOWN_SITES_LIST=("${SNP_VCF_LIST[@]}")
        log "BQSR: using --snp-vcf list as known-sites (VCF sharing)"
    fi
    # VCF sharing: --error-rate but no --snp-vcf -> use --known-sites list
    if [[ "$DO_ERROR_RATE" == true && ${#SNP_VCF_LIST[@]} -eq 0 ]]; then
        [[ ${#KNOWN_SITES_LIST[@]} -gt 0 ]] \
            || die "--error-rate requires --snp-vcf or --known-sites (shared)"
        SNP_VCF_LIST=("${KNOWN_SITES_LIST[@]}")
        log "ErrorRateByReadPosition: using --known-sites list as SNP VCFs (VCF sharing)"
    fi
    if [[ "$DO_ERROR_RATE" == true && ${#SNP_VCF_LIST[@]} -eq 0 ]]; then
        die "--error-rate enabled but no SNP VCFs available (provide --snp-vcf)"
    fi

    if [[ -n "$BAIT_BED" ]]; then
        [[ -f "$BAIT_BED" ]] || die "Bait BED not found: ${BAIT_BED}"
    else
        warn "No --bait-bed provided; using target BED as bait proxy"
        BAIT_BED="$TARGET_BED"
    fi

    [[ "$PARALLEL_SAMPLES" -ge 1 ]] 2>/dev/null \
        || die "--parallel-samples must be a positive integer"
}

# ==============================================================================
# MODULE SYSTEM
# ==============================================================================
init_modules() {
    if ! declare -f module &>/dev/null; then
        local found=false
        for _init in \
            /apps/lmod/lmod/init/bash \
            /etc/profile.d/lmod.sh \
            /usr/share/lmod/lmod/init/bash \
            /opt/ohpc/admin/lmod/lmod/init/bash; do
            if [[ -f "$_init" ]]; then
                # shellcheck source=/dev/null
                source "$_init"; found=true; break
            fi
        done
        $found || die "LMOD init script not found."
    fi
    log "Module system ready"
}

activate_tools() {
    local toolset="$1"
    [[ "$_LAST_TOOLSET" == "$toolset" ]] && return 0
    {
        module purge 2>/dev/null || true
        # shellcheck disable=SC2086
        [[ -n "$BASE_MODULES" ]] && module load $BASE_MODULES
        case "$toolset" in
            bwa)      # v2.0.13: toolset 'bwa' = whichever aligner resolve_aligner() chose
                      if [[ "$ALIGNER" == "bwa-mem2" ]]; then
                          if [[ -n "$ALIGNER_MODULE" ]]; then module load "$ALIGNER_MODULE"; fi
                          module load "$MOD_SAMTOOLS"
                      else
                          module load "$MOD_BWA" "$MOD_SAMTOOLS"
                      fi ;;
            fastqc)   module load "$MOD_FASTQC"                   ;;
            cutadapt) module load "$MOD_CUTADAPT"                 ;;
            picard)   module load "$MOD_PICARD"   "$MOD_SAMTOOLS" ;;
            fgbio)    module load "$MOD_FGBIO"                    ;;
            fgbio_samtools) module load "$MOD_FGBIO" "$MOD_SAMTOOLS" ;;   # v2.0.14: step 13D pipe
            gatk)     module load "$MOD_GATK"     "$MOD_SAMTOOLS" ;;
            samtools) module load "$MOD_SAMTOOLS"                  ;;
            multiqc)  module load "$MOD_MULTIQC"                  ;;
            *)  echo "activate_tools: unknown toolset '${toolset}'" >&2; exit 1 ;;
        esac
    } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail
    _LAST_TOOLSET="$toolset"
}

load_r_module() {
    [[ -z "$MOD_R" ]] && return 1
    { module load "$MOD_R"; } >> "${LOGFILE:-/dev/null}" 2>&1 || {
        warn "R module unavailable; PDF histogram skipped"; set -euo pipefail; return 1
    }
    set -euo pipefail
    _LAST_TOOLSET="${_LAST_TOOLSET}+R"
    return 0
}

probe_modules() {
    log "Probing module groups..."
    local failed=0
    for toolset in bwa fastqc cutadapt picard fgbio fgbio_samtools gatk multiqc; do
        _LAST_TOOLSET=""
        if activate_tools "$toolset"; then log "  [OK] ${toolset}"
        else warn "  [FAIL] ${toolset}"; (( failed++ )) || true; fi
    done
    if [[ -n "$MOD_R" ]]; then
        _LAST_TOOLSET=""; activate_tools picard
        if load_r_module; then log "  [OK] R"
        else warn "  [WARN] R unavailable; InsertSizeMetrics PDF skipped"; fi
    fi
    # v2.0.13: activate_tools() cannot see a failed 'module load' (it always returns
    # 0), so check explicitly that the chosen aligner and samtools are on PATH.
    _LAST_TOOLSET=""; activate_tools bwa
    command -v "${ALIGNER_CMD}" >/dev/null 2>&1 \
        || { error "  [FAIL] aligner '${ALIGNER_CMD}' not found after loading its module(s)"; (( failed++ )) || true; }
    command -v samtools >/dev/null 2>&1 \
        || { error "  [FAIL] samtools not found after loading ${MOD_SAMTOOLS}"; (( failed++ )) || true; }
    # v2.0.14: step 13D pipes fgbio into samtools, so both must be on PATH together
    _LAST_TOOLSET=""; activate_tools fgbio_samtools
    if command -v fgbio >/dev/null 2>&1 && command -v samtools >/dev/null 2>&1; then
        log "  [OK] fgbio + samtools together (step 13D pipe)"
    else
        error "  [FAIL] fgbio and samtools are not both on PATH after loading ${MOD_FGBIO} + ${MOD_SAMTOOLS}"
        (( failed++ )) || true
    fi
    { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail; _LAST_TOOLSET=""
    [[ $failed -gt 0 ]] && die "${failed} module group(s) failed."
    log "Module probe passed"
}

# ==============================================================================
# ALIGNER RESOLUTION  (v2.0.13)
# Decides ONCE, in the parent shell before any sample is launched, whether steps
# 08 and 16 use bwa-mem2 or bwa. Sets ALIGNER (bwa-mem2|bwa), ALIGNER_CMD,
# ALIGNER_MODULE, ALIGNER_VERSION, ALIGNER_REASON.
#   --aligner bwa       -> bwa; stop if the bwa index is incomplete
#   --aligner bwa-mem2  -> bwa-mem2; stop (with build instructions) if the
#                          executable or the bwa-mem2 index is missing
#   --aligner auto      -> bwa-mem2 if executable AND index exist, else bwa
# Alignments are identical, so an automatic fallback changes speed, not results.
# ==============================================================================

# true if ${REFERENCE}.EXT exists and is non-empty for every EXT given
_has_index_files() {
    local ext
    for ext in "$@"; do
        [[ -s "${REFERENCE}.${ext}" ]] || return 1
    done
    return 0
}

# prints the missing index suffixes (".0123 .bwt.2bit.64 ..."), space separated
_missing_index_files() {
    local ext out=""
    for ext in "$@"; do
        [[ -s "${REFERENCE}.${ext}" ]] || out+=".${ext} "
    done
    printf '%s' "${out% }"
}

_load_base_modules() {
    [[ -n "$BASE_MODULES" ]] || return 0
    local -a _bm=()
    IFS=' ' read -ra _bm <<< "$BASE_MODULES"
    module load "${_bm[@]}"
}

# Best-effort search of 'module avail' for a bwa-mem2 module (any capitalisation).
# Prints the highest version found, or nothing.
_detect_bwamem2_module() {
    local found=""
    found=$( { module -t avail 2>&1 || true; } \
        | tr -d '\r' \
        | sed 's/[[:space:]]*(.*)$//' \
        | grep -iE '^bwa[-_]?mem2/' \
        | sort -V | tail -n 1 ) || found=""
    printf '%s' "$found"
}

# Sets _BM2_CMD, _BM2_MODULE, _BM2_WHY. Returns 0 if a bwa-mem2 executable is usable.
_probe_bwamem2_exe() {
    _BM2_CMD=""; _BM2_MODULE=""; _BM2_WHY=""
    if [[ -n "$BWAMEM2_BIN" ]]; then
        if [[ -f "$BWAMEM2_BIN" && -x "$BWAMEM2_BIN" ]]; then
            _BM2_CMD="$BWAMEM2_BIN"; return 0
        fi
        _BM2_WHY="--bwamem2-bin is not an executable file: ${BWAMEM2_BIN}"
        return 1
    fi
    local cand="$MOD_BWAMEM2"
    [[ -n "$cand" ]] || cand="$(_detect_bwamem2_module)"
    if [[ -n "$cand" ]]; then
        # test in a subshell so a failed load cannot disturb this shell
        if ( module purge 2>/dev/null || true
             _load_base_modules
             module load "$cand"
             command -v bwa-mem2 ) >/dev/null 2>&1; then
            _BM2_CMD="bwa-mem2"; _BM2_MODULE="$cand"; return 0
        fi
        _BM2_WHY="module '${cand}' could not be loaded or provides no bwa-mem2 executable"
    fi
    if command -v bwa-mem2 >/dev/null 2>&1; then
        _BM2_CMD="bwa-mem2"; return 0
    fi
    [[ -n "$_BM2_WHY" ]] || _BM2_WHY="no bwa-mem2 module found with 'module avail' and no bwa-mem2 on PATH"
    return 1
}

_use_aligner_bwa() {
    ALIGNER="bwa"; ALIGNER_CMD="bwa"; ALIGNER_MODULE="$MOD_BWA"
    ALIGNER_VERSION="$(echo "$MOD_BWA" | sed 's|.*/||;s/-.*//')"
    ALIGNER_REASON="$1"
}

_use_aligner_bwamem2() {
    ALIGNER="bwa-mem2"; ALIGNER_CMD="$_BM2_CMD"; ALIGNER_MODULE="$_BM2_MODULE"
    local v=""
    # ask the binary itself (stdout = bare version; the banner goes to stderr)
    v="$( ( module purge 2>/dev/null || true
            _load_base_modules || true
            if [[ -n "$_BM2_MODULE" ]]; then module load "$_BM2_MODULE"; fi
            "$_BM2_CMD" version 2>/dev/null | tail -n 1 ) 2>/dev/null )" || v=""
    v="$(printf '%s' "$v" | tr -d '[:space:]')"
    [[ "$v" =~ ^[0-9]+\.[0-9]+ ]] || v="$(echo "${_BM2_MODULE:-}" | sed 's|.*/||;s/-.*//')"
    ALIGNER_VERSION="${v:-unknown}"
    ALIGNER_REASON="$1"
}

resolve_aligner() {
    local bm2_idx_ok=false bwa_idx_ok=false bm2_exe_ok=false
    local bm2_idx_missing bwa_idx_missing
    bm2_idx_missing="$(_missing_index_files 0123 amb ann pac bwt.2bit.64)"
    bwa_idx_missing="$(_missing_index_files amb ann bwt pac sa)"
    [[ -z "$bm2_idx_missing" ]] && bm2_idx_ok=true
    [[ -z "$bwa_idx_missing" ]] && bwa_idx_ok=true
    if [[ "$ALIGNER" != "bwa" ]]; then
        _probe_bwamem2_exe && bm2_exe_ok=true
    fi

    case "$ALIGNER" in
        bwa)
            if [[ "$bwa_idx_ok" != true ]]; then
                error "--aligner bwa: bwa index files missing next to ${REFERENCE}: ${bwa_idx_missing}"
                die   "Build with: bwa index ${REFERENCE}"
            fi
            _use_aligner_bwa "requested with --aligner bwa"
            ;;
        bwa-mem2)
            if [[ "$bm2_exe_ok" != true ]]; then
                error "--aligner bwa-mem2: ${_BM2_WHY}"
                error "  Find a module : module spider bwa-mem2    (then --mod-bwamem2 NAME)"
                error "  or a binary   : --bwamem2-bin /path/to/bwa-mem2"
                die   "Or use --aligner bwa (identical alignments, slower)."
            fi
            if [[ "$bm2_idx_ok" != true ]]; then
                error "--aligner bwa-mem2: index files missing next to ${REFERENCE}: ${bm2_idx_missing}"
                error "  One-time build (~28 GB RAM per Gbp = ~90 GB for hg38; submit with sbatch):"
                error "    bwa-mem2 index ${REFERENCE}"
                die   "Or use --aligner bwa (identical alignments, slower) / --aligner auto."
            fi
            _use_aligner_bwamem2 "requested with --aligner bwa-mem2"
            ;;
        auto)
            if [[ "$bm2_exe_ok" == true && "$bm2_idx_ok" == true ]]; then
                _use_aligner_bwamem2 "auto: bwa-mem2 executable and index found"
            elif [[ "$bwa_idx_ok" == true ]]; then
                local why=""
                [[ "$bm2_exe_ok" == true ]] || why+="${_BM2_WHY}; "
                [[ "$bm2_idx_ok" == true ]] || why+="bwa-mem2 index missing (${bm2_idx_missing}); "
                warn "auto: using classic bwa instead of bwa-mem2 -- ${why%; }"
                warn "  Alignments are identical, only slower. To use bwa-mem2, build its index once"
                warn "  (~90 GB RAM for hg38, use sbatch):  bwa-mem2 index ${REFERENCE}"
                _use_aligner_bwa "auto fallback: ${why%; }"
            else
                error "No usable aligner index for ${REFERENCE}"
                error "  bwa index files missing     : ${bwa_idx_missing}   (next to ${REFERENCE})"
                error "  bwa-mem2 index files missing: ${bm2_idx_missing}   (next to ${REFERENCE})"
                die   "Build one of them: 'bwa index ${REFERENCE}' or 'bwa-mem2 index ${REFERENCE}'"
            fi
            ;;
    esac
    log "Aligner   : ${ALIGNER} ${ALIGNER_VERSION}  (cmd=${ALIGNER_CMD}${ALIGNER_MODULE:+, module=${ALIGNER_MODULE}})"
    log "            ${ALIGNER_REASON}"
}

# ==============================================================================
# ALIGN + SORT  (steps 08 and 16)
#   align_and_sort THREADS SORT_THREADS OUT_BAM SORT_TMP_PREFIX R1 R2 [RG_STRING]
# Same command line for bwa and bwa-mem2. Raw aligner stderr goes to
# <SORT_TMP_PREFIX>.aligner.stderr; the sample log only gets what matters.
# Returns the pipeline exit status (non-zero if either the aligner or sort failed).
# ==============================================================================
_log_aligner_stderr() {
    local f="$1" rc="$2"
    [[ -s "$f" ]] || return 0
    {
        if [[ "$rc" -ne 0 ]]; then
            echo "---- ${ALIGNER_CMD} failed (exit ${rc}); last 300 stderr lines ----"
            tail -n 300 "$f"
            echo "---- end of ${ALIGNER_CMD} stderr ----"
        else
            grep -m1 -E '^Executing in' "$f" | sed 's/!//g; s/^/  [aligner] /' || true
            grep -E 'Time taken for main_mem function' "$f" | sed 's/^[[:space:]]*/  [aligner] /' || true
            grep -Ev "${ALIGNER_NOISE_RE}" "$f" || true
        fi
    } >> "${LOGFILE}"
}

align_and_sort() {
    local threads="$1" sort_threads="$2" out_bam="$3" sort_tmp="$4"
    local r1="$5" r2="$6" rg="${7:-}"
    local -a rg_args=()
    [[ -n "$rg" ]] && rg_args=(-R "$rg")
    local errlog="${sort_tmp}.aligner.stderr"
    command -v "${ALIGNER_CMD}" >/dev/null 2>&1 \
        || { error "Aligner '${ALIGNER_CMD}' is not on PATH (toolset not activated?)"; return 1; }
    local rc=0
    "${ALIGNER_CMD}" mem -Y -K "${BWA_CHUNK}" -t "${threads}" \
        "${rg_args[@]+"${rg_args[@]}"}" \
        "${REFERENCE}" "${r1}" "${r2}" 2> "${errlog}" \
    | samtools sort -@ "${sort_threads}" -T "${sort_tmp}" \
        -o "${out_bam}" - 2>> "${LOGFILE}" \
    || rc=$?
    _log_aligner_stderr "${errlog}" "${rc}"
    return "${rc}"
}

# ==============================================================================
# STEP 13D -- UMI-TOLERANT DUPLICATE MARKING  (dedup mode)   [v2.0.14; gate v2.0.15]
#
#   dedup_step SAMPLE IN_BAM OUT_BAM QC_DIR TMP_DIR THREADS SORT_THREADS UMI_MODE
#
#   Problem (v2.0.2 - v2.0.13): picard MarkDuplicates compares the UMI (RX) as an
#   EXACT string. One sequencing error in the 5+5 bp UMI (or an N) made a copy of a
#   molecule look like a new molecule, so it was not marked as duplicate and a PCR or
#   sequencing error present in all copies was counted as several independent
#   supporting molecules (-> false MNV / SNV calls).
#
#   Chain (--umi-edits N, default 1; N = 0 skips 1-3 = exact v2.0.13 behaviour):
#     0. samtools view -F 12: leave out every read whose own flag or whose mate's flag says
#        "unmapped" (half-mapped pairs; fully unmapped pairs would be dropped by fgbio anyway).
#        This is a POLICY, not a crash guard: fgbio 2.2.1 groups half-mapped pairs without
#        problems when the tags are those picard MergeBamAlignment writes (tested, also with
#        --min-map-q 10). A half-mapped pair has only ONE aligned end, so there is no template
#        end to key a duplicate set on or to check for end collisions later; the dedup BAM
#        should hold fully paired evidence only. The filter also keeps step 13D independent of
#        how a tool wrote MQ/MC on such pairs (fgbio aborts when the unmapped read of a
#        half-mapped pair has no MQ tag: reproduced with a hand-made BAM, not with picard output).
#        The number of records left out is logged. --umi-edits 0 keeps them (v2.0.13 behaviour).
#     0b. v2.0.15 PROPER-PAIR GATE (--dedup-proper-pair, default on), the same samtools call as 0:
#        -f 2 and |TLEN| <= --max-insert (default 1000). picard AND fgbio key a duplicate set on the
#        unclipped 5' positions of BOTH reads of a template. A "junk mate" (a poly-G dark R2, or a
#        30-50 bp MAPQ-0 stub on a random contig) is MAPPED, so '-F 12' keeps it, and every PCR copy
#        of ONE molecule then has a different junk position: the copies never collapse and a single
#        error is counted once per copy (the "mate elsewhere" cases, class C1 of the IGV review).
#        A properly paired read has its mate in FR orientation on the same contig. The |TLEN| cap is
#        needed because picard MergeBamAlignment (step 09, ALIGNER_PROPER_PAIR_FLAGS=false) sets 0x2 for
#        every same-contig FR pair, however far apart. What the gate removes goes to a side file
#        (samtools view -U), is counted (primary, fully mapped records only) and deleted; the number is
#        logged and shown in the MultiQC table. Not applied with --umi-edits 0 (the v2.0.13 path).
#        Measured on one FFPE batch (v2.0.14 output): 1.3 % of the pairs are not properly paired before
#        dedup (plasma ~3 %), and the pairs with the mate on another contig grow from 1.0 % before to
#        7.3 % after dedup (plasma 1.9 % -> 7.6 %), i.e. they are exactly what dedup fails to collapse.
#     1. fgbio GroupReadsByUmi --strategy paired --edits N --min-map-q 0
#        Templates with the same unclipped 5' ends of both reads and UMIs within N
#        edits form one family; every record gets MI = <family>/A or <family>/B.
#        fgbio drops templates with an N in the UMI and (its default) secondary +
#        supplementary alignments, so the dedup BAM holds PRIMARY alignments of
#        fully mapped pairs only (step 23 --vcr-drop both would remove sec/supp anyway).
#        Do NOT add --include-supplementary: fgbio 2.2.1 then crashes on chimeric reads
#        ("... did not have a primary R1 record").
#     2. umi_canon.awk: all records of a family get the SAME RX = the observed UMI
#        that is closest to all other members (count-weighted medoid; the B strand is
#        written swapped). The UMI as sequenced is kept in the OX tag.
#     3. samtools sort (coordinate order, needed by MarkDuplicates)
#     4. picard MarkDuplicates BARCODE_TAG=RX DUPLEX_UMI=<--dedup-strands>
#        REMOVE_DUPLICATES=true  (unchanged apart from DUPLEX_UMI, see below)
#
#   Steps 0-3 run as ONE pipe (no BAM on disk between them) and write to *.partial.bam;
#   the exit code of every stage is checked, so a crash in the middle can never leave
#   a truncated BAM that looks valid.
#
#   --dedup-strands collapse  -> DUPLEX_UMI=true : top- and bottom-strand copies of one
#                                molecule are ONE duplicate set (v2.0.13 behaviour)
#                  keep       -> DUPLEX_UMI=false: one pair per strand survives; the
#                                MI tag (.../A, .../B) then shows duplex support
#   QC files : {SAMPLE}_grouped.family_size_histogram.txt  (MultiQC fgbio section)
#              {SAMPLE}_grouped.grouping_metrics.txt       (only if the loaded fgbio has -g; not in 2.2.1)
#              {SAMPLE}_dedup.markdup_metrics.txt          (MultiQC picard section)
#              {SAMPLE}_dedup_umi_mqc.tsv                  (MultiQC table, sample = {SAMPLE}_dedup)
#   Checkpoint: 13D_umi_markdup (renamed from 13D_markdup on purpose: a v2.0.13 output
#               directory must NOT be taken for a UMI-tolerant one when re-run).
# ==============================================================================
write_umi_canon_awk() {
    UMI_CANON_AWK="${OUTPUT_DIR}/tmp/umi_canon.awk"
    cat > "${UMI_CANON_AWK}" <<'UMI_CANON_AWK_EOF'
# umi_canon.awk -- rewrite RX to the family-canonical UMI after fgbio GroupReadsByUmi --strategy paired.
#
# Input : SAM text (header + records) of the GroupReadsByUmi output (template-coordinate order, MI tag on every
#         record, MI = "<n>/A" or "<n>/B"; A = R1 on + strand, B = R1 on - strand; both strands of one duplex molecule
#         share <n>).  Records of one molecule (same <n>) are adjacent in this order.
# Output: the same records; RX of every record of a molecule is replaced by the most frequent UMI of that molecule,
#         expressed in the molecule's own strand orientation (B-strand records get the two halves swapped, which is
#         exactly what picard DUPLEX_UMI normalises).  The UMI as sequenced is kept in OX when RX changed.
#         Ties are broken by the lexicographically smallest UMI so that the result is deterministic.
# Stats : written to the file given with -v stats=FILE (key<TAB>value lines).
function swap(u,   p) { p = index(u, "-"); if (p == 0) return u; return substr(u, p + 1) "-" substr(u, 1, p - 1) }
function ham(a, b,   i, n, d) {
    n = length(a); if (length(b) > n) n = length(b); d = 0
    for (i = 1; i <= n; i++) if (substr(a, i, 1) != substr(b, i, 1)) d++
    return d
}
# canonical UMI of the buffered molecule = the observed UMI with the smallest count-weighted Hamming distance to all
# members (medoid).  Ties: higher own count, then lexicographically smallest.  Always an UMI that was really observed.
function pick_canonical(   i, u, nd, j, k, s, bests, best, bestc) {
    delete dcnt; nd = 0
    for (i = 1; i <= nbuf; i++) {
        if (b_rx[i] == "") continue
        u = b_isB[i] ? swap(b_rx[i]) : b_rx[i]
        if (!(u in dcnt)) { dlist[++nd] = u; dcnt[u] = 0 }
        dcnt[u]++
    }
    best = ""; bests = -1; bestc = -1
    if (nd <= 200) {
        for (j = 1; j <= nd; j++) {
            s = 0
            for (k = 1; k <= nd; k++) if (k != j) s += dcnt[dlist[k]] * ham(dlist[j], dlist[k])
            if (best == "" || s < bests || (s == bests && (dcnt[dlist[j]] > bestc || (dcnt[dlist[j]] == bestc && dlist[j] < best)))) {
                best = dlist[j]; bests = s; bestc = dcnt[dlist[j]]
            }
        }
    } else {                              # pathological huge family: most frequent string
        for (j = 1; j <= nd; j++)
            if (best == "" || dcnt[dlist[j]] > bestc || (dcnt[dlist[j]] == bestc && dlist[j] < best)) { best = dlist[j]; bestc = dcnt[dlist[j]] }
    }
    return best
}
function flush(   i, best, newrx) {
    if (nbuf == 0) return
    best = pick_canonical()
    nfam++
    for (i = 1; i <= nbuf; i++) {
        if (b_rx[i] != "" && best != "") {
            newrx = b_isB[i] ? swap(best) : best
            if (newrx != b_rx[i]) {
                n_changed++
                print b_pre[i] "RX:Z:" newrx b_post[i] "\tOX:Z:" b_rx[i]
            } else {
                print b_raw[i]
            }
        } else {
            print b_raw[i]
        }
    }
    n_rec += nbuf
    nbuf = 0
}
BEGIN { FS = "\t"; OFS = "\t"; nbuf = 0; curbase = "\001"; nfam = 0; n_changed = 0; n_rec = 0; n_nomi = 0 }
/^@/ { print; next }
{
    mi = ""; rxi = 0
    for (i = 12; i <= NF; i++) {
        t = substr($i, 1, 5)
        if (t == "MI:Z:") mi = substr($i, 6)
        else if (t == "RX:Z:") rxi = i
    }
    if (mi == "") {                      # no molecule id: pass through untouched
        flush(); curbase = "\001"; print; n_nomi++; next
    }
    base = mi; isB = 0
    if (substr(mi, length(mi) - 1) == "/B") isB = 1
    sub(/\/[AB]$/, "", base)
    if (base != curbase) { flush(); curbase = base }
    nbuf++
    b_raw[nbuf] = $0; b_isB[nbuf] = isB
    if (rxi > 0) {
        b_rx[nbuf] = substr($rxi, 6)
        pre = ""; for (i = 1; i < rxi; i++) pre = pre $i "\t"
        post = ""; for (i = rxi + 1; i <= NF; i++) post = post "\t" $i
        b_pre[nbuf] = pre; b_post[nbuf] = post
    } else {
        b_rx[nbuf] = ""; b_pre[nbuf] = ""; b_post[nbuf] = ""
    }
}
END {
    flush()
    if (stats != "") {
        printf "records\t%d\nmolecules\t%d\nrx_rewritten\t%d\nno_mi\t%d\n", n_rec, nfam, n_changed, n_nomi > stats
        close(stats)
    }
}
UMI_CANON_AWK_EOF
    [[ -s "${UMI_CANON_AWK}" ]] || die "Could not write ${UMI_CANON_AWK}"
}

# Self-test of the awk program with the awk that is installed on THIS node (mawk, gawk,
# busybox ... differ in corner cases). 4 records of one duplex molecule: three with the
# majority UMI, one with a single sequencing error, plus the bottom-strand copy.
umi_canon_selftest() {
    local sam out stats
    stats="${OUTPUT_DIR}/tmp/umi_canon_selftest.stats"
    # one SAM line from its fields, tab-separated (IFS is local, "$*" joins with its first character)
    _selftest_row() { local IFS=$'\t'; printf '%s\n' "$*"; }
    sam="$(
        _selftest_row '@HD' 'VN:1.6' 'SO:unsorted' 'GO:query' 'SS:template-coordinate'
        _selftest_row a 99 chr1 100 60 5M = 200 105 ACGTA IIIII 'MI:Z:7/A' 'RX:Z:AACGT-CCGTA'
        _selftest_row b 99 chr1 100 60 5M = 200 105 ACGTA IIIII 'MI:Z:7/A' 'RX:Z:AACGT-CCGTA'
        _selftest_row c 99 chr1 100 60 5M = 200 105 ACGTA IIIII 'MI:Z:7/A' 'RX:Z:AACGA-CCGTA'
        _selftest_row d 83 chr1 100 60 5M = 200 105 ACGTA IIIII 'MI:Z:7/B' 'RX:Z:CCGTA-AACGT'
        _selftest_row e 99 chr1 500 60 5M = 600 105 ACGTA IIIII 'MI:Z:8/A' 'RX:Z:TTGCA-GGATC'
    )"
    out="$(printf '%s\n' "$sam" | awk -v stats="${stats}" -f "${UMI_CANON_AWK}")" \
        || die "umi_canon.awk self-test: awk failed ($(command -v awk))"
    # expected: record c rewritten to the majority UMI and OX keeps the original; d (bottom
    # strand, swapped) and e (other molecule) untouched; 2 molecules, 1 record rewritten
    [[ "$out" == *$'c\t99\tchr1\t100\t60\t5M\t=\t200\t105\tACGTA\tIIIII\tMI:Z:7/A\tRX:Z:AACGT-CCGTA\tOX:Z:AACGA-CCGTA'* ]] \
        || die "umi_canon.awk self-test failed (majority UMI not applied); awk = $(command -v awk)"
    [[ "$out" == *$'d\t83\tchr1\t100\t60\t5M\t=\t200\t105\tACGTA\tIIIII\tMI:Z:7/B\tRX:Z:CCGTA-AACGT'* ]] \
        || die "umi_canon.awk self-test failed (bottom-strand orientation); awk = $(command -v awk)"
    [[ "$(grep -c 'OX:Z:' <<< "$out" || true)" == "1" ]] \
        || die "umi_canon.awk self-test failed (OX count); awk = $(command -v awk)"
    [[ "$(awk -F'\t' '$1=="molecules"{print $2}' "${stats}")" == "2" && \
       "$(awk -F'\t' '$1=="rx_rewritten"{print $2}' "${stats}")" == "1" ]] \
        || die "umi_canon.awk self-test failed (stats file); awk = $(command -v awk)"
    rm -f "${stats}"
    log "umi_canon.awk self-test passed (awk: $(command -v awk))"
}

# fgbio 2.2.1 (Nibbler) has no --grouping-metrics; newer versions do. Look at the help text of the
# fgbio that is actually loaded instead of guessing from the version string. Runs once in the
# parent shell (the flags are inherited by the per-sample subshells).
probe_fgbio_features() {
    local h
    _LAST_TOOLSET=""; activate_tools fgbio_samtools
    h="$(fgbio GroupReadsByUmi --help 2>&1 || true)"
    if [[ "$h" != *"GroupReadsByUmi"* || "$h" != *"--strategy"* ]]; then
        die "fgbio GroupReadsByUmi could not be started (module ${MOD_FGBIO}). Use --umi-edits 0 to skip it (exact-UMI duplicate marking)."
    fi
    FG_HAS_GROUPING_METRICS=false
    if [[ "$h" == *"--grouping-metrics"* ]]; then FG_HAS_GROUPING_METRICS=true; fi
    log "fgbio GroupReadsByUmi options: grouping-metrics=${FG_HAS_GROUPING_METRICS}"
    { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
    set -euo pipefail; _LAST_TOOLSET=""
}

# ------------------------------------------------------------------------------
# v2.0.15 -- PROPER-PAIR GATE (step 13D stage 0 and step 23)
#   _pp_gate_args   fills the global array PP_GATE_ARGS with the samtools view filter:
#                     -f 2                                  properly paired (flag 0x2)
#                     -e 'tlen >= -N && tlen <= N'          only when --max-insert N > 0
#   _pp_gate_text   the same filter in words (for logs and MultiQC text)
#   Why both parts: picard MergeBamAlignment (step 09, ALIGNER_PROPER_PAIR_FLAGS=false) sets
#   0x2 for every pair on ONE contig in FR orientation, however far apart the mates are, so a
#   junk mate that landed on the same contig 5 Mb away would pass a plain '-f 2'. The |TLEN| cap
#   closes that gap. Pairs with the mate on another contig have TLEN 0 but never carry 0x2.
#   A global array (not command substitution) keeps the quoted -e expression in one piece
#   although IFS is newline+tab in this script.
# ------------------------------------------------------------------------------
PP_GATE_ARGS=()
_pp_gate_args() {
    PP_GATE_ARGS=(-f 2)
    if (( MAX_INSERT > 0 )); then
        PP_GATE_ARGS+=(-e "tlen >= -${MAX_INSERT} && tlen <= ${MAX_INSERT}")
    fi
}
_pp_gate_text() {
    if (( MAX_INSERT > 0 )); then printf 'proper pair (flag 0x2) and |TLEN| <= %s bp' "${MAX_INSERT}"
    else                          printf 'proper pair (flag 0x2)'; fi
}
# the same in words, free of the characters that break Mermaid labels, HTML and markdown tables (< > | &)
_pp_gate_words() {
    if (( MAX_INSERT > 0 )); then printf 'proper pair (flag 0x2), template length max %s bp' "${MAX_INSERT}"
    else                          printf 'proper pair (flag 0x2)'; fi
}

# Startup self-test, once in the parent shell: does the samtools that is loaded here apply
# the gate as intended? (the '-e' filter expressions exist since samtools 1.12; 'tlen' and the
# sign handling are checked on five hand-made records instead of being assumed)
#   records: 2 x proper pair with TLEN +/-300, 2 x proper pair with TLEN +/-5000, 1 x mate on
#   another contig (flag 65, no 0x2, TLEN 0)
pp_gate_selftest() {
    local out expect=0
    _pp_gate_args
    out="$(printf '%b' \
        '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n' \
        'a\t99\tc1\t100\t60\t10M\t=\t400\t300\tACGTACGTAC\tIIIIIIIIII\n' \
        'a\t147\tc1\t400\t60\t10M\t=\t100\t-300\tACGTACGTAC\tIIIIIIIIII\n' \
        'b\t99\tc1\t100\t60\t10M\t=\t5100\t5000\tACGTACGTAC\tIIIIIIIIII\n' \
        'b\t147\tc1\t5100\t60\t10M\t=\t100\t-5000\tACGTACGTAC\tIIIIIIIIII\n' \
        'c\t65\tc1\t100\t60\t10M\tc2\t100\t0\tACGTACGTAC\tIIIIIIIIII\n' \
        | samtools view -c "${PP_GATE_ARGS[@]}" - 2>> "${LOGFILE}")" || out="error"
    # expected: the TLEN +/-300 pair always passes (MAX_INSERT 0 = no cap, or >= 300); the
    # TLEN +/-5000 pair passes only without a cap or with a cap >= 5000; the c2 mate never
    if (( MAX_INSERT == 0 || MAX_INSERT >= 300 )); then expect=$(( expect + 2 )); fi
    if (( MAX_INSERT == 0 || MAX_INSERT >= 5000 )); then expect=$(( expect + 2 )); fi
    if [[ "$out" != "$expect" ]]; then
        die "Proper-pair gate self-test failed with $(samtools --version 2>/dev/null | head -n 1): of 5 test records ${expect} should pass the gate (${out} did; gate = $(_pp_gate_text)). The loaded samtools probably does not support the filter expression (needs >= 1.12): load a newer one (--mod-samtools), or use --max-insert 0, or switch the gate off (--no-dedup-proper-pair --no-vcr-proper-pair)."
    fi
    log "Proper-pair gate self-test passed ($(_pp_gate_text); $(samtools --version 2>/dev/null | head -n 1))"
}

# Steps 1-3 of the chain (see header). One pipe; every stage's exit code is checked.
#   dedup_umi_group IN_BAM OUT_BAM SAMPLE QC TMP THREADS SORT_THREADS
# v2.0.15: stage 0 also applies the proper-pair gate (--dedup-proper-pair). The records the gate
# rejects go to a side file (samtools view -U) and are counted afterwards: primary, fully mapped
# records only (-F 2316 = unmapped + mate unmapped + secondary + supplementary), so the number
# is what the GATE removed, not what '-F 12' or fgbio would have dropped anyway.
dedup_umi_group() {
    local in_bam="$1" out_bam="$2" sample="$3" qc="$4" tmp="$5" threads="$6" sort_threads="$7"
    local partial="${out_bam%.bam}.partial.bam"
    local stats="${tmp}/${sample}_umi_canon.stats"
    local gate_bam="${tmp}/${sample}_gate_dropped.bam" gate_stats="${tmp}/${sample}_gate.stats"
    local vthreads=$(( threads < 4 ? threads : 4 ))      # BAM -> SAM text for one awk process: 4 decompression threads are plenty
    local -a fg_extra=() ps=() gate=()
    if [[ "$FG_HAS_GROUPING_METRICS" == true ]]; then
        fg_extra+=(--grouping-metrics="${qc}/${sample}_grouped.grouping_metrics.txt")
    fi
    rm -f "${partial}" "${out_bam}" "${stats}" "${gate_bam}" "${gate_stats}"
    local gate_txt=""
    if [[ "$DEDUP_PROPER_PAIR" == true ]]; then
        _pp_gate_args
        gate=("${PP_GATE_ARGS[@]}" -U "${gate_bam}")
        gate_txt=" + $(_pp_gate_text)"
    fi
    log "  -> mapped pairs only${gate_txt} | fgbio GroupReadsByUmi (paired, edits ${GROUP_EDITS}, min-map-q 0) | RX canonicalisation | samtools sort"
    # No 'set -e' surprises: the pipeline sits in an 'if', PIPESTATUS is read in the else branch.
    if samtools view -b -u -F 12 "${gate[@]+"${gate[@]}"}" -@ "${vthreads}" "${in_bam}" 2>> "${LOGFILE}" \
       | fgbio --tmp-dir="${tmp}" --compression=1 --log-level=Warning \
            GroupReadsByUmi --strategy=paired --edits="${GROUP_EDITS}" --min-map-q=0 \
            --raw-tag=RX "${fg_extra[@]+"${fg_extra[@]}"}" \
            --family-size-histogram="${qc}/${sample}_grouped.family_size_histogram.txt" \
            --input=/dev/stdin --output=/dev/stdout 2>> "${LOGFILE}" \
       | samtools view -h -@ "${vthreads}" - 2>> "${LOGFILE}" \
       | awk -v stats="${stats}" -f "${UMI_CANON_AWK}" 2>> "${LOGFILE}" \
       | samtools sort -@ "${sort_threads}" -T "${tmp}/${sample}_umi_sort" -o "${partial}" - 2>> "${LOGFILE}"
    then
        ps=(0 0 0 0 0)
    else
        ps=("${PIPESTATUS[@]}")
    fi
    local codes="" c bad=false
    for c in "${ps[@]}"; do codes+="${c} "; [[ "$c" != "0" ]] && bad=true; done
    if [[ "$bad" == true ]]; then
        error "  GroupReadsByUmi pipeline failed (exit codes filter/fgbio/view/awk/sort: ${codes}) -- see log: ${LOGFILE}"
        rm -f "${partial}" "${gate_bam}"; return 1
    fi
    if ! samtools quickcheck -v "${partial}" >> "${LOGFILE}" 2>&1 || [[ ! -s "${stats}" ]]; then
        error "  GroupReadsByUmi pipeline produced a truncated BAM or no statistics -- see log: ${LOGFILE}"
        rm -f "${partial}" "${gate_bam}"; return 1
    fi
    mv "${partial}" "${out_bam}"
    # v2.0.15: how many primary, fully mapped records did the gate remove? Counting is a
    # reporting step and must never fail the sample: "NA" is written when it does.
    if [[ "$DEDUP_PROPER_PAIR" == true ]]; then
        local n_gate=""
        n_gate="$(samtools view -c -F 2316 -@ "${vthreads}" "${gate_bam}" 2>> "${LOGFILE}" || true)"
        [[ "$n_gate" =~ ^[0-9]+$ ]] || n_gate="NA"
        printf 'gate_dropped\t%s\n' "$n_gate" > "${gate_stats}" \
            || warn "[${sample}] could not write ${gate_stats} (non-fatal)"
    fi
    rm -f "${gate_bam}"
    return 0
}

# Log + MultiQC table (non-fatal). Reads: awk statistics, picard metrics, flagstat of the input BAM.
#   dedup_umi_summary SAMPLE IN_BAM QC TMP THREADS
dedup_umi_summary() {
    local sample="$1" in_bam="$2" qc="$3" tmp="$4" threads="$5"
    local stats="${tmp}/${sample}_umi_canon.stats" metrics="${qc}/${sample}_dedup.markdup_metrics.txt"
    local fs="${tmp}/${sample}_13D_input.flagstat.tmp"
    local n_in="NA" n_sp="NA" n_grp="NA" n_fam="NA" n_rx="NA" n_oth="NA" pct_rx="NA"
    local ex="NA" dup="NA" pdup="NA" uniq="NA" n_sec n_sup
    local n_gate="0" pct_gate="NA" gate_txt="gate OFF (--no-dedup-proper-pair)" gate_words="gate off"
    [[ -s "$stats" ]] || { warn "[${sample}] UMI summary skipped: no statistics file (non-fatal)"; return 0; }
    n_grp="$(awk -F'\t' '$1=="records"{print $2}'      "$stats" 2>/dev/null || true)"; n_grp="${n_grp:-NA}"
    n_fam="$(awk -F'\t' '$1=="molecules"{print $2}'    "$stats" 2>/dev/null || true)"; n_fam="${n_fam:-NA}"
    n_rx="$(awk -F'\t' '$1=="rx_rewritten"{print $2}'  "$stats" 2>/dev/null || true)"; n_rx="${n_rx:-NA}"
    # v2.0.15: primary, fully mapped records removed by the proper-pair gate (counted in dedup_umi_group)
    if [[ "$DEDUP_PROPER_PAIR" == true ]]; then
        gate_txt="$(_pp_gate_text)"; gate_words="$(_pp_gate_words)"
        n_gate="$(awk -F'\t' '$1=="gate_dropped"{print $2}' "${tmp}/${sample}_gate.stats" 2>/dev/null || true)"
        n_gate="${n_gate:-NA}"
    fi
    # one flagstat pass gives total + secondary + supplementary (needed to explain what fgbio left out)
    if samtools flagstat -@ "$(( threads < 4 ? threads : 4 ))" "${in_bam}" > "$fs" 2>> "${LOGFILE}" && [[ -s "$fs" ]]; then
        n_in="$(_fs_total "$fs")";  n_in="${n_in:-NA}"
        n_sec="$(_fs_secondary "$fs")"; n_sup="$(_fs_supplementary "$fs")"
        if [[ "${n_sec:-x}" =~ ^[0-9]+$ && "${n_sup:-x}" =~ ^[0-9]+$ ]]; then n_sp=$(( n_sec + n_sup )); fi
    fi
    rm -f "$fs"
    if [[ "$n_in" =~ ^[0-9]+$ && "$n_sp" =~ ^[0-9]+$ && "$n_grp" =~ ^[0-9]+$ ]]; then
        n_oth=$(( n_in - n_sp - n_grp )); (( n_oth < 0 )) && n_oth=0
        # the gate's share is reported on its own line; what is left is N-in-UMI + unmapped/half-mapped
        if [[ "$n_gate" =~ ^[0-9]+$ ]]; then
            n_oth=$(( n_oth - n_gate )); (( n_oth < 0 )) && n_oth=0
            if (( n_in > n_sp )); then
                pct_gate="$(awk -v a="$n_gate" -v b="$(( n_in - n_sp ))" 'BEGIN{printf "%.2f", 100*a/b}')"
            fi
        fi
    fi
    if [[ "$n_rx" =~ ^[0-9]+$ && "$n_grp" =~ ^[0-9]+$ && "$n_grp" -gt 0 ]]; then
        pct_rx="$(awk -v a="$n_rx" -v b="$n_grp" 'BEGIN{printf "%.2f", 100*a/b}')"
    fi
    if [[ -s "$metrics" ]]; then
        local row
        row="$(awk -F'\t' '/^LIBRARY/{for(i=1;i<=NF;i++)h[$i]=i; if ((getline) > 0) print $h["READ_PAIRS_EXAMINED"] "\t" $h["READ_PAIR_DUPLICATES"] "\t" $h["PERCENT_DUPLICATION"]; exit}' "$metrics" 2>/dev/null || true)"
        if [[ -n "$row" ]]; then
            IFS=$'\t' read -r ex dup pdup <<< "$row" || true
            if [[ "$ex" =~ ^[0-9]+$ && "$dup" =~ ^[0-9]+$ ]]; then uniq=$(( ex - dup )); fi
            if [[ "$pdup" =~ ^[0-9.]+$ ]]; then pdup="$(awk -v p="$pdup" 'BEGIN{printf "%.2f", 100*p}')"; else pdup="NA"; fi
        fi
    fi
    log "  [${sample}] UMI-tolerant duplicate marking  (edits <= ${GROUP_EDITS}, strands = ${DEDUP_STRANDS})"
    log "      records into step 13D                : ${n_in}"
    log "      secondary + supplementary, left out  : ${n_sp}   (fgbio default; the dedup BAM holds primary alignments only)"
    log "      not properly paired, dropped (gate)  : ${n_gate}   (${pct_gate} % of the primary records; ${gate_txt})"
    log "      dropped (N in UMI, unmapped/half-mapped): ${n_oth}"
    log "      records grouped                      : ${n_grp}"
    log "      UMI families (molecules)             : ${n_fam}"
    log "      records whose RX was rewritten       : ${n_rx}  (${pct_rx} %; OX keeps the UMI as sequenced)"
    log "      picard read pairs examined           : ${ex}"
    log "      picard read-pair duplicates removed  : ${dup}   (${pdup} %)"
    log "      unique read pairs in the dedup BAM   : ${uniq}"
    {
        printf '# id: "dedup_umi"\n'
        printf '# section_name: "UMI-tolerant duplicate marking (step 13D)"\n'
        printf '# description: "fgbio GroupReadsByUmi (paired, --umi-edits %s) + one UMI per family + picard MarkDuplicates (--dedup-strands %s). Left out = secondary + supplementary alignments. Not_proper_pair_removed (and _pct) = primary records removed by the proper-pair gate before grouping (%s; 0 = gate off). Dropped = templates with an N in the UMI, or with an unmapped read or mate. Sample name = {SAMPLE}_dedup."\n' "$GROUP_EDITS" "$DEDUP_STRANDS" "$gate_words"
        printf '# plot_type: "table"\n'
        printf 'Sample\tInput_records\tSecondary_supplementary_left_out\tNot_proper_pair_removed\tNot_proper_pair_pct\tDropped_N_UMI_or_unmapped\tUMI_families\tRX_rewritten\tRX_rewritten_pct\tPairs_examined\tPair_duplicates\tUnique_pairs\tPercent_duplication\n'
        printf '%s_dedup\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$sample" "$n_in" "$n_sp" "$n_gate" "$pct_gate" "$n_oth" "$n_fam" "$n_rx" "$pct_rx" "$ex" "$dup" "$uniq" "$pdup"
    } > "${qc}/${sample}_dedup_umi_mqc.tsv" || warn "[${sample}] could not write ${qc}/${sample}_dedup_umi_mqc.tsv (non-fatal)"
    return 0
}

dedup_step() {
    local sample="$1" in_bam="$2" out_bam="$3" qc="$4" tmp="$5" threads="$6" sort_threads="$7" umi_mode="$8"
    local mark_in="$in_bam" canon_bam=""
    local dup_flag=true; [[ "$DEDUP_STRANDS" == "keep" ]] && dup_flag=false
    [[ -s "$in_bam" ]] \
        || die "[${sample}] Step 13D: input BAM not found (${in_bam}). Was it removed by --cleanup-intermediate of an earlier run? Re-run with --force."
    rm -f "${out_bam}" "${tmp}/${sample}_markdup.bai"

    if (( GROUP_EDITS > 0 )); then
        canon_bam="${tmp}/${sample}_umi_canon.bam"
        activate_tools fgbio_samtools
        dedup_umi_group "$in_bam" "$canon_bam" "$sample" "$qc" "$tmp" "$threads" "$sort_threads" \
            || die "[${sample}] Step 13D: UMI-tolerant grouping failed (see ${LOGFILE}). To fall back to exact-UMI duplicate marking (the v2.0.13 behaviour) use --umi-edits 0."
        mark_in="$canon_bam"
    else
        log "  --umi-edits 0: exact UMI match as in v2.0.13 (no fgbio grouping)"
    fi

    activate_tools picard
    local -a rn=()
    # READ_NAME_REGEX=null: fastp-processed reads (header UMI mode) append the UMI to the read
    # name, which breaks picard's numeric tile:x:y regex. null also switches optical-duplicate
    # detection off (UMI de-duplication covers the real duplicates).
    [[ "$umi_mode" == "header" ]] && rn=(READ_NAME_REGEX=null)
    log "  -> MarkDuplicates (BARCODE_TAG=RX, DUPLEX_UMI=${dup_flag}, REMOVE_DUPLICATES=true)"
    if ! java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" MarkDuplicates \
            I="${mark_in}" O="${out_bam}" M="${qc}/${sample}_dedup.markdup_metrics.txt" \
            BARCODE_TAG=RX DUPLEX_UMI="${dup_flag}" \
            REMOVE_DUPLICATES=true CREATE_INDEX=true \
            "${rn[@]+"${rn[@]}"}" TMP_DIR="${tmp}" VERBOSITY=WARNING >> "${LOGFILE}" 2>&1
    then
        rm -f "${out_bam}"
        die "[${sample}] Step 13D: picard MarkDuplicates failed (see ${LOGFILE})"
    fi
    samtools quickcheck -v "${out_bam}" >> "${LOGFILE}" 2>&1 \
        || { rm -f "${out_bam}"; die "[${sample}] Step 13D: MarkDuplicates output failed samtools quickcheck (truncated?)"; }
    check_output "$out_bam" "UMI-deduplicated BAM"

    if (( GROUP_EDITS > 0 )); then
        dedup_umi_summary "$sample" "$in_bam" "$qc" "$tmp" "$threads" || true
        do_intermediate_cleanup "step 13D (UMI-canonical BAM)" "$canon_bam"
    fi
    return 0
}


# ------------------------------------------------------------------------------
# invalidate_post_dedup_checkpoints SAMPLE
#   Called when step 13D (re)runs. Everything computed from the PREVIOUS final BAM is
#   stale: the sweep (13E), the post-dedup QC (steps 19, 20, 21, 22a-c), the diagnostics
#   (24) and the VCR step (23*). Normally there is nothing to clear. It matters when an
#   output directory of v2.0.13 (or of a run with another --umi-edits) is re-used: 13D runs
#   again, and without this the old QC files would stay in MultiQC next to the new BAM.
#   v2.0.16: 21_* (ErrorRateByReadPosition post) was missing from this list in v2.0.15, so
#   a stale post error-rate result could survive a re-run of 13D; the sweep marker (13E_*),
#   the diagnostics (24_*) and the un-swept copy of the old BAM belong here too.
# ------------------------------------------------------------------------------
invalidate_post_dedup_checkpoints() {
    local sample="$1" dir="${CHECKPOINT_BASE}/${1}" f n=0
    for f in "${dir}"/13E_*.done "${dir}"/19_*.done "${dir}"/20_*.done "${dir}"/21_*.done "${dir}"/22*.done \
             "${dir}"/23*.done "${dir}"/24_*.done; do
        [[ -e "$f" ]] || continue
        rm -f "$f"
        n=$(( n + 1 ))
    done
    # the pre-sweep copy belongs to the old 13D output
    rm -f "${OUTPUT_DIR}/tmp/${sample}/${sample}.dedup.pre_endsweep.bam" "${OUTPUT_DIR}/tmp/${sample}/${sample}.dedup.pre_endsweep.bai"
    if (( n > 0 )); then
        warn "[${sample}] step 13D runs again: ${n} checkpoint(s) of the later steps (sweep 13E, post-dedup QC, 24, step 23) were cleared; they are recomputed on the new BAM"
    fi
    if [[ -e "${OUTPUT_DIR}/${sample}.dedup.vcr.bam" && "${DO_VCR}" != true ]]; then
        warn "[${sample}] ${sample}.dedup.vcr.bam from an earlier run is still in the output directory and does NOT match the new BAM (run with --vcr to rebuild it, or delete it)"
    fi
    return 0
}

# ==============================================================================
# STEP 13E -- END-TOLERANT DUPLICATE SWEEP   [dedup mode, v2.0.16]
#   end_sweep_step SAMPLE FINAL_BAM QC_DIR TMP_DIR THREADS
#
#   WHY: picard MarkDuplicates and fgbio GroupReadsByUmi call two read pairs copies of ONE molecule only when
#   the UNCLIPPED 5' positions of BOTH reads are identical (and the UMIs agree). Variable 5' soft-clips (junction
#   junk, 5-26 bp in the IGV dumps) shift that position by a few bases per copy, so PCR copies of one molecule
#   end up in different families and every copy counts as an independent molecule (class C2).
#   WHAT: templates with the same canonical UMI pair on the same contig whose two unclipped 5' ends are both
#   within --end-tolerance bases (single linkage) are ONE molecule: the best template is kept (highest MAPQ,
#   then fewest 5' clipped bases, then the smallest read name), the others are removed with both mates.
#   --dedup-strands collapse: top and bottom strand of a molecule share a key; keep: one key per strand.
#   Never touched (counted, never merged): mate on another contig, no MC tag, pairs that are not in FR orientation,
#   an N in the UMI, records that are secondary, supplementary, unmapped or flagged duplicate.
#   NOT corrected: copies whose UMI carries a sequencing error (the UMI must match exactly here; step 13D already
#   merged UMIs within --umi-edits), and classes B / EBF1-like independent molecules / mismapping.
#   COST: a real molecule is lost when it starts within T bp of another real molecule with the SAME UMI pair
#   (sensitivity only, never a false positive). Simulated at T = 5 with 1,024 UMI pairs, uniform fragment ends and
#   cfDNA-like lengths: 0.4 % of the unique molecules at 1,000x, 1.4 % at 3,000x, 2.5 % at 6,000x, 5.0 % at 12,000x
#   (about a third of that for FFPE-like lengths; T = 3 would cost 0.16 / 0.57 / 1.02 / 2.07 %).
#
#   Pipeline (3 passes over the BAM, nothing written to the final BAM before everything was verified):
#     1. samtools view -f 65 -F 3340 | awk scan | sort | awk cluster  ->  list of read names to remove
#     2. samtools view -h | awk apply | samtools view -b               ->  partial BAM (+ index)
#     3. verify (quickcheck, record counts from the indexes), then the BAM is replaced:
#          {SAMPLE}.dedup.bam  ->  tmp/{SAMPLE}/{SAMPLE}.dedup.pre_endsweep.bam   (kept as the un-swept original;
#                                  removed again by --cleanup-intermediate / --cleanup)
#   Checkpoint 13E_end_sweep stores "<settings>|removed=<n>". Same settings: skipped. Other settings: the un-swept
#   BAM is put back first, so a sweep never runs on an already swept BAM. If it is gone the sample stops and
#   spells out the ways out. An interrupted replacement is repaired on the next run.
#   QC: {SAMPLE}_endsweep_mqc.tsv (MultiQC, sample name {SAMPLE}_endsweep),
#       {SAMPLE}_endsweep_merged_molecules.tsv.gz (every merged molecule: key, ends, kept and removed names)
#   Everything the sweep removed was a read pair that picard/fgbio had left in the BAM: --no-end-sweep (or
#   --end-tolerance 0) gives the v2.0.15 records again.
# ==============================================================================
write_end_sweep_awk() {
    END_SWEEP_SCAN_AWK="${OUTPUT_DIR}/tmp/end_sweep_scan.awk"
    END_SWEEP_CLUSTER_AWK="${OUTPUT_DIR}/tmp/end_sweep_cluster.awk"
    END_SWEEP_APPLY_AWK="${OUTPUT_DIR}/tmp/end_sweep_apply.awk"
    cat > "${END_SWEEP_SCAN_AWK}" <<'END_SWEEP_SCAN_AWK_EOF'
# end_sweep_scan.awk -- read-1 scan of a BAM (SAM text, header allowed), step 13E and the final-BAM diagnostics.
#
# A template is represented by its READ 1 record alone: the mate's position, strand and CIGAR are taken from
# PNEXT, flag 0x20 and the MC tag, so no mate lookup (and no queryname sort) is needed.
#
#   -v mode=emit    one tab-separated line per eligible template, for sort + end_sweep_cluster.awk:
#                       key  chrom  L  R  mapq_sum  clip5  qname
#                   key    the molecule: the UMI of the LEFT read, "-", the UMI of the RIGHT read
#                          (--dedup-strands collapse: top and bottom strand of one duplex molecule give the same key), or
#                          RX|F / RX|R (--dedup-strands keep: one key per strand)
#                   L, R   unclipped 5' position of the left (+ strand) and of the right (- strand) read
#                   mapq_sum  MAPQ of read 1 + MQ (MAPQ of the mate; read 1's own MAPQ when MQ is missing)
#                   clip5  soft/hard-clipped bases at the 5' ends of read 1 + mate
#   -v mode=diag    counts only (final-BAM diagnostics): MAPQ bins of all primary mapped reads and the share of
#                   templates with a 5' clip of at least -v clipmin bases on at least one read
#   -v strands=collapse|keep   (emit only; default collapse)
#   -v clipmin=N               5' clip length that counts as "clipped" (default 3)
#   -v stats=FILE              key<TAB>value lines, written at the end
#
# Not eligible (counted, never merged): mate on another contig, no MC tag, same-strand pair or RF ("outie") pair,
# RX that is not [ACGT]+-[ACGT]+ (an N in the UMI included), a CIGAR without reference bases, records that are
# secondary, supplementary, unmapped, flagged duplicate, or whose mate is unmapped.
# Only POSIX awk features are used (mawk, gawk, busybox, one-true-awk).
function cig_parse(s,   len, op, first) {
    CLC = 0; CTC = 0; CRS = 0; first = 1
    while (s != "" && match(s, /^[0-9]+[MIDNSHP=X]/)) {
        len = substr(s, 1, RLENGTH - 1) + 0
        op  = substr(s, RLENGTH, 1)
        s   = substr(s, RLENGTH + 1)
        if (op == "S" || op == "H") {
            if (first) CLC += len; else CTC += len
        } else {
            first = 0
            if (op == "M" || op == "D" || op == "N" || op == "=" || op == "X") CRS += len
        }
    }
}
BEGIN {
    FS = "\t"; OFS = "\t"
    if (mode == "") mode = "emit"
    if (clipmin == "") clipmin = 3
    if (strands == "") strands = "collapse"
}
/^@/ { next }
{
    fl = $2 + 0
    # primary, mapped records only (flag 0x4, 0x100, 0x800 all clear)
    if (int(fl / 4) % 2 == 1 || int(fl / 256) % 2 == 1 || int(fl / 2048) % 2 == 1) next
    if (mode == "diag") {
        n_reads++
        q = $5 + 0
        if (q == 0) b0++; else if (q < 20) b1++; else if (q < 60) b2++; else b3++
    }
    if (int(fl / 1) % 2 == 0 || int(fl / 64) % 2 == 0) next       # paired and first in pair
    if (int(fl / 8) % 2 == 1 || int(fl / 1024) % 2 == 1) next     # mate unmapped / flagged duplicate
    n_r1++
    rx = ""; mc = ""; mq = ""
    for (i = 12; i <= NF; i++) {
        t = substr($i, 1, 5)
        if (t == "RX:Z:") rx = substr($i, 6)
        else if (t == "MC:Z:") mc = substr($i, 6)
        else if (t == "MQ:i:") mq = substr($i, 6) + 0
    }
    if ($7 != "=" && $7 != $3) { n_skip_contig++; next }
    if (mc == "" || mc == "*")  { n_skip_nomc++; next }
    cig_parse($6); if (CRS == 0) { n_skip_cigar++; next }
    o_lc = CLC; o_tc = CTC; o_rs = CRS
    cig_parse(mc); if (CRS == 0) { n_skip_cigar++; next }
    m_lc = CLC; m_tc = CTC; m_rs = CRS
    o_rev = int(fl / 16) % 2; m_rev = int(fl / 32) % 2
    if (o_rev == m_rev) { n_skip_orient++; next }
    pos = $4 + 0; mpos = $8 + 0
    if (o_rev == 0) { o5 = pos - o_lc;            o5c = o_lc } else { o5 = pos + o_rs - 1 + o_tc;   o5c = o_tc }
    if (m_rev == 0) { m5 = mpos - m_lc;           m5c = m_lc } else { m5 = mpos + m_rs - 1 + m_tc;  m5c = m_tc }
    if (o_rev == 0) { L = o5; R = m5 } else { L = m5; R = o5 }
    if (R <= L) { n_skip_orient++; next }
    n_templ++
    if (o5c >= clipmin || m5c >= clipmin) n_clip++
    if (mode == "diag") next
    if (rx !~ /^[ACGT]+-[ACGT]+$/) { n_skip_umi++; next }
    p = index(rx, "-"); a = substr(rx, 1, p - 1); b = substr(rx, p + 1)
    if (strands == "keep") key = rx "|" (o_rev ? "R" : "F")
    else                   key = (o_rev ? b "-" a : a "-" b)
    ms = $5 + (mq != "" ? mq : $5)
    n_elig++
    print key, $3, L, R, ms, o5c + m5c, $1
}
END {
    if (stats != "") {
        printf "mode\t%s\nprimary_reads\t%d\nmapq_0\t%d\nmapq_1_19\t%d\nmapq_20_59\t%d\nmapq_60\t%d\n", mode, n_reads, b0, b1, b2, b3 > stats
        printf "r1_templates\t%d\ntemplates\t%d\ntemplates_clip5\t%d\neligible\t%d\n", n_r1, n_templ, n_clip, n_elig >> stats
        printf "skip_contig\t%d\nskip_nomc\t%d\nskip_cigar\t%d\nskip_orient\t%d\nskip_umi\t%d\n", n_skip_contig, n_skip_nomc, n_skip_cigar, n_skip_orient, n_skip_umi >> stats
        close(stats)
    }
}
END_SWEEP_SCAN_AWK_EOF
    cat > "${END_SWEEP_CLUSTER_AWK}" <<'END_SWEEP_CLUSTER_AWK_EOF'
# end_sweep_cluster.awk -- step 13E, stage 2: merge templates whose 5' ends are a few bases apart.
#
# Input : the lines of end_sweep_scan.awk (mode=emit), SORTED with  LC_ALL=C sort -t TAB -k1,1 -k2,2 -k3,3n -k4,4n
#         i.e. by key (= molecule UMI), chromosome, L, R.   Fields: key chrom L R mapq_sum clip5 qname
# Rule  : two templates with the same key and the same chromosome are ONE molecule when |L1-L2| <= T AND |R1-R2| <= T
#         (T = -v T=N, bases). Single linkage: a chain of templates, each within T of the next, is one molecule.
#         Why: picard and fgbio call two pairs copies of one molecule only when the unclipped 5' positions of BOTH reads
#         are identical, so PCR copies whose 5' ends are ragged (variable soft-clipped junk) are counted as separate
#         molecules.
# Keeps : ONE template per molecule: highest mapq_sum, then the fewest clipped 5' bases, then the smallest read name
#         (deterministic).  Every other template of the cluster is written to -v drop=FILE (one read name per line).
# Also  : -v audit=FILE   one line per merged molecule:
#                         key chrom L_min-L_max R_min-R_max size kept_name dropped_name,dropped_name,...
#         -v stats=FILE   key<TAB>value lines: templates, molecules, merged, removed, largest
# Only POSIX awk features are used. Run it with LC_ALL=C (read names are compared as strings).
function find(x,   r, y) {
    r = x
    while (par[r] != r) r = par[r]
    while (par[x] != r) { y = par[x]; par[x] = r; x = y }
    return r
}
function better(i, j) {
    if (S[i] != S[j]) return S[i] > S[j]
    if (C[i] != C[j]) return C[i] < C[j]
    return (Q[i] "") < (Q[j] "")
}
function flush(   i, r) {
    if (n == 0) return
    for (i = 1; i <= n; i++) {
        r = find(i)
        if (!(r in sz)) { sz[r] = 0; rep[r] = i; first[r] = i; lmin[r] = L[i]; lmax[r] = L[i]; rmin[r] = R[i]; rmax[r] = R[i] }
        sz[r]++
        if (better(i, rep[r])) rep[r] = i
        if (L[i] < lmin[r]) lmin[r] = L[i]
        if (L[i] > lmax[r]) lmax[r] = L[i]
        if (R[i] < rmin[r]) rmin[r] = R[i]
        if (R[i] > rmax[r]) rmax[r] = R[i]
    }
    for (i = 1; i <= n; i++) {
        r = find(i)
        if (rep[r] != i) {
            print Q[i] > drop
            dl[r] = (dl[r] == "" ? Q[i] : dl[r] "," Q[i])
        }
    }
    for (i = 1; i <= n; i++) {
        r = find(i)
        if (first[r] == i) {
            n_mol++
            if (sz[r] > 1) {
                n_merged++; n_removed += sz[r] - 1
                if (sz[r] > largest) largest = sz[r]
                if (audit != "") print gkey, gchrom, lmin[r] "-" lmax[r], rmin[r] "-" rmax[r], sz[r], Q[rep[r]], dl[r] > audit
            }
        }
    }
    n_templ += n
    n = 0
    split("", par); split("", L); split("", R); split("", S); split("", C); split("", Q)
    split("", sz); split("", rep); split("", first); split("", dl)
    split("", lmin); split("", lmax); split("", rmin); split("", rmax)
}
BEGIN {
    FS = "\t"; OFS = "\t"
    if (T == "") T = 5
    T = T + 0
    printf "" > drop                       # the file exists even when nothing is dropped
    if (audit != "") printf "#key\tchrom\tL_range\tR_range\tsize\tkept\tdropped\n" > audit
    n = 0; cur = "\001"
}
{
    g = $1 "\t" $2
    if (g != cur) { flush(); cur = g; gkey = $1; gchrom = $2 }
    n++
    L[n] = $3 + 0; R[n] = $4 + 0; S[n] = $5 + 0; C[n] = $6 + 0; Q[n] = $7; par[n] = n
    for (j = n - 1; j >= 1; j--) {
        if (L[n] - L[j] > T) break          # sorted by L: nothing further back can be within T
        d = R[n] - R[j]; if (d < 0) d = -d
        if (d <= T) {
            a = find(n); b = find(j)
            if (a != b) par[a] = b
        }
    }
}
END {
    flush()
    close(drop)
    if (audit != "") close(audit)
    if (stats != "") {
        printf "templates\t%d\nmolecules\t%d\nmerged\t%d\nremoved\t%d\nlargest\t%d\n", n_templ, n_mol, n_merged, n_removed, largest > stats
        close(stats)
    }
}
END_SWEEP_CLUSTER_AWK_EOF
    cat > "${END_SWEEP_APPLY_AWK}" <<'END_SWEEP_APPLY_AWK_EOF'
# end_sweep_apply.awk -- step 13E, stage 3: write the BAM again (as SAM text) without the dropped templates.
#
# Input : SAM text WITH header (samtools view -h). Records whose read name is in -v drop=FILE (one name per line,
#         from end_sweep_cluster.awk) are left out: BOTH mates and any secondary/supplementary record of that name.
#         Header lines and all other records pass through byte for byte.
# Stats : -v stats=FILE  records_kept / records_removed
# Only POSIX awk features are used.
BEGIN {
    while ((getline line < drop) > 0) D[line] = 1
    close(drop)
}
/^@/ { print; next }
{
    p = index($0, "\t")
    if (p > 0 && (substr($0, 1, p - 1) in D)) { n_removed++; next }
    n_kept++
    print
}
END {
    if (stats != "") {
        printf "records_kept\t%d\nrecords_removed\t%d\n", n_kept, n_removed > stats
        close(stats)
    }
}
END_SWEEP_APPLY_AWK_EOF
    [[ -s "${END_SWEEP_SCAN_AWK}" && -s "${END_SWEEP_CLUSTER_AWK}" && -s "${END_SWEEP_APPLY_AWK}" ]] \
        || die "Could not write the step-13E awk programs to ${OUTPUT_DIR}/tmp"
}

# sort for the scan output: molecule key, contig, left end, right end (numeric). One definition for the sweep
# and its self-test, so a sort that lacks -S / --parallel stops the run at start-up, not in the middle of a sample.
_sweep_sort() {
    LC_ALL=C sort -T "$1" -S 1G --parallel=2 -t $'\t' -k1,1 -k2,2 -k3,3n -k4,4n
}

# Self-test with the awk and sort of THIS node (mawk, gawk, busybox ... differ in corner cases), once at start-up.
# 14 hand-made read pairs: one molecule with four ragged copies (both strands), a far end, a UMI one edit away,
# a pair without an MC tag, and a chain of four copies each 4 bp from the next.
end_sweep_selftest() {
    local w="${OUTPUT_DIR}/tmp/end_sweep_selftest" got want
    rm -rf "$w"; mkdir -p "$w"
    _sw_row() { local IFS=$'\t'; printf '%s\n' "$*"; }
    # _sw_t NAME FLAG1 POS1 CIGAR1 FLAG2 POS2 CIGAR2 RX [nomc]   (read 1, read 2)
    _sw_t() {
        local mc1="MC:Z:$7"; [[ "${9:-}" == nomc ]] && mc1="XC:Z:none"
        _sw_row "$1" "$2" chr1 "$3" 60 "$4" = "$6" 0 '*' '*' "RX:Z:$8" "$mc1" 'MQ:i:60'
        _sw_row "$1" "$5" chr1 "$6" 60 "$7" = "$3" 0 '*' '*' "RX:Z:$8" "MC:Z:$4" 'MQ:i:60'
    }
    {
        _sw_row '@HD' 'VN:1.6' 'SO:unsorted'
        _sw_row '@SQ' 'SN:chr1' 'LN:100000'
        _sw_t t1  99 1000 100M 147 1101 100M   AAACCC-GGGTTT
        _sw_t t2  99 1009 6S94M 147 1101 100M  AAACCC-GGGTTT
        _sw_t t3  99 1000 100M 147 1105 98M2S  AAACCC-GGGTTT
        _sw_t t4  83 1102 99M1S 163 1002 100M  GGGTTT-AAACCC
        _sw_t t5  99 3000 100M 147 3201 100M   CCCAAA-TTTGGG
        _sw_t t5a 99 3000 100M 147 3211 100M   CCCAAA-TTTGGG
        _sw_t t6  99 5000 100M 147 5101 100M   ACGTAC-GTACGT
        _sw_t t7  99 5000 100M 147 5101 100M   ACGTAC-GTACGA
        _sw_t t8  99 9000 100M 147 9101 100M   GATTAC-ACATTA
        _sw_t t9  99 9000 100M 147 9101 100M   GATTAC-ACATTA nomc
        _sw_t t10 99 13000 100M 147 13201 100M GCGCGC-ATATAT
        _sw_t t11 99 13004 100M 147 13201 100M GCGCGC-ATATAT
        _sw_t t12 99 13008 100M 147 13201 100M GCGCGC-ATATAT
        _sw_t t13 99 13012 100M 147 13201 100M GCGCGC-ATATAT
    } > "${w}/in.sam"
    local strands names
    for strands in collapse keep; do
        if ! { awk -f "${END_SWEEP_SCAN_AWK}" -v mode=emit -v strands="${strands}" -v stats="${w}/scan.stats" "${w}/in.sam" \
                 | _sweep_sort "$w" \
                 | LC_ALL=C awk -f "${END_SWEEP_CLUSTER_AWK}" -v T=5 -v drop="${w}/drop_${strands}.txt" \
                        -v audit="${w}/audit_${strands}.tsv" -v stats="${w}/cluster_${strands}.stats"; } 2>> "${LOGFILE}"
        then
            die "end_sweep self-test: the scan | sort | cluster pipeline failed (strands=${strands}; awk = $(command -v awk), sort = $(command -v sort)); see ${LOGFILE}"
        fi
        names="$(tr -s ' \n' '\n\n' < "${w}/drop_${strands}.txt" | grep -v '^$' | LC_ALL=C sort | tr '\n' ' ' | sed 's/ $//' || true)"
        if [[ "$strands" == "collapse" ]]; then want="t11 t12 t13 t2 t3 t4"; else want="t11 t12 t13 t2 t3"; fi
        [[ "$names" == "$want" ]] \
            || die "end_sweep self-test failed (strands=${strands}): removed [${names}], expected [${want}]; awk = $(command -v awk)"
    done
    [[ "$(_kv "${w}/cluster_collapse.stats" removed)" == "6" && "$(_kv "${w}/cluster_collapse.stats" molecules)" == "7" \
       && "$(_kv "${w}/scan.stats" eligible)" == "13" && "$(_kv "${w}/scan.stats" skip_nomc)" == "1" ]] \
        || die "end_sweep self-test failed (statistics); awk = $(command -v awk)"
    # apply: both mates of every removed template go, header and the rest stay
    awk -f "${END_SWEEP_APPLY_AWK}" -v drop="${w}/drop_collapse.txt" -v stats="${w}/apply.stats" "${w}/in.sam" > "${w}/out.sam" 2>> "${LOGFILE}" \
        || die "end_sweep self-test: the apply program failed; awk = $(command -v awk)"
    [[ "$(_kv "${w}/apply.stats" records_removed)" == "12" && "$(_kv "${w}/apply.stats" records_kept)" == "16" \
       && "$(grep -c '^@' "${w}/out.sam" || true)" == "2" && "$(grep -c '^t11' "${w}/out.sam" || true)" == "0" ]] \
        || die "end_sweep self-test failed (apply); awk = $(command -v awk)"
    # diagnostics mode: counts only, nothing on stdout
    got="$(awk -f "${END_SWEEP_SCAN_AWK}" -v mode=diag -v clipmin=3 -v stats="${w}/diag.stats" "${w}/in.sam" | wc -c | tr -d ' ')"
    [[ "$got" == "0" && "$(_kv "${w}/diag.stats" primary_reads)" == "28" && "$(_kv "${w}/diag.stats" templates_clip5)" == "1" ]] \
        || die "end_sweep self-test failed (diagnostics mode); awk = $(command -v awk)"
    rm -rf "$w"
    log "End-tolerance sweep self-test passed (awk: $(command -v awk); sort: $(sort --version 2>/dev/null | head -n 1))"
}

# ---- settings, state helpers ---------------------------------------------------------------------------------
# the sweep runs only in dedup mode with the UMI-tolerant path (--umi-edits > 0, like the proper-pair gate) and T > 0
_endsweep_on() { [[ "$PIPELINE_MODE" == "dedup" ]] && (( GROUP_EDITS > 0 )) && (( END_TOLERANCE > 0 )); }
_endsweep_off_reason() {
    if   [[ "$PIPELINE_MODE" != "dedup" ]]; then printf '%s' 'consensus mode'
    elif (( GROUP_EDITS == 0 ));            then printf '%s' '--umi-edits 0 = the v2.0.13 path'
    else                                         printf '%s' '--no-end-sweep / --end-tolerance 0'; fi
}
# the settings the BAM depends on; stored in the 13E_end_sweep marker. If you add a setting that changes which
# templates are removed, add it here (and bump 'endsweep-v1').
_endsweep_signature() {
    if _endsweep_on; then printf 'endsweep-v1 T=%s strands=%s' "$END_TOLERANCE" "$DEDUP_STRANDS"
    else printf 'endsweep-v1 off'; fi
}
# _kv FILE KEY : value of a key<TAB>value statistics line ("" when missing); _kvn: the same, 0 unless it is a number
_kv()  { awk -F'\t' -v k="$2" '$1==k{print $2; exit}' "$1" 2>/dev/null || true; }
_kvn() { local v; v="$(_kv "$1" "$2")"; [[ "$v" =~ ^[0-9]+$ ]] || v=0; printf '%s' "$v"; }
# number of records of a BAM, from its index (no pass over the data); "" when it cannot be read
_bam_total_records() { samtools idxstats "$1" 2>> "${LOGFILE}" | awk '{s+=$3+$4} END{printf "%d", s}' || true; }
# index of the BAM that was put back from the pre-sweep copy (normally its picard index came back with it)
#   _ensure_index SAMPLE BAM BAI THREADS
_ensure_index() {
    [[ -s "$3" ]] && return 0
    log "  -> samtools index (no index came back with the un-swept BAM)"
    samtools index -@ "$4" "$2" "$3" >> "${LOGFILE}" 2>&1 || die "[$1] Step 13E: samtools index of ${2##*/} failed"
}

# The final BAM changed (or is about to): everything computed from the previous one is stale: post-final QC (19, 20,
# 21, 22a-c), the diagnostics (24) and the VCR BAM (23*). Step 13E has its own marker, handled by the step itself.
invalidate_post_sweep_checkpoints() {
    local sample="$1" dir="${CHECKPOINT_BASE}/${1}" f n=0
    for f in "${dir}"/19_*.done "${dir}"/20_*.done "${dir}"/21_*.done "${dir}"/22*.done "${dir}"/23*.done "${dir}"/24_*.done; do
        [[ -e "$f" ]] || continue
        rm -f "$f"
        n=$(( n + 1 ))
    done
    if (( n > 0 )); then
        warn "[${sample}] the final BAM changed: ${n} checkpoint(s) of the later steps (post-final QC, 24, 23) were cleared; they are recomputed on the new BAM"
    fi
    if [[ -e "${OUTPUT_DIR}/${sample}.dedup.vcr.bam" && "${DO_VCR}" != true ]]; then
        warn "[${sample}] ${sample}.dedup.vcr.bam from an earlier run is still in the output directory and does NOT match the new BAM (run with --vcr to rebuild it, or delete it)"
    fi
    return 0
}

# Log + MultiQC table of one sweep (non-fatal). Reads the statistics files of end_sweep_step.
#   end_sweep_report SAMPLE QC TMP
end_sweep_report() {
    local sample="$1" qc="$2" tmp="$3"
    local ss="${tmp}/${sample}_endsweep_scan.stats" cs="${tmp}/${sample}_endsweep_cluster.stats"
    local n_r1 n_templ n_clip n_elig n_mol n_merged n_rm largest s_contig s_nomc s_cigar s_orient s_umi n_skip n_left
    local pct_rm="NA" pct_clip="NA"
    n_r1="$(_kvn "$ss" r1_templates)";  n_templ="$(_kvn "$ss" templates)";  n_clip="$(_kvn "$ss" templates_clip5)"
    n_elig="$(_kvn "$ss" eligible)";    n_mol="$(_kvn "$cs" molecules)";    n_merged="$(_kvn "$cs" merged)"
    n_rm="$(_kvn "$cs" removed)";       largest="$(_kvn "$cs" largest)"
    s_contig="$(_kvn "$ss" skip_contig)"; s_nomc="$(_kvn "$ss" skip_nomc)"; s_cigar="$(_kvn "$ss" skip_cigar)"
    s_orient="$(_kvn "$ss" skip_orient)"; s_umi="$(_kvn "$ss" skip_umi)"
    n_skip=$(( n_r1 - n_elig )); (( n_skip < 0 )) && n_skip=0
    n_left=$(( n_r1 - n_rm ));   (( n_left < 0 )) && n_left=0
    if (( n_r1 > 0 ));    then pct_rm="$(awk -v a="$n_rm" -v b="$n_r1" 'BEGIN{printf "%.2f", 100*a/b}')"; fi
    if (( n_templ > 0 )); then pct_clip="$(awk -v a="$n_clip" -v b="$n_templ" 'BEGIN{printf "%.2f", 100*a/b}')"; fi
    log "  [${sample}] End-tolerant duplicate sweep  (T = ${END_TOLERANCE} bp, strands = ${DEDUP_STRANDS})"
    log "      templates scanned (read 1 of primary mapped pairs) : ${n_r1}"
    log "      not eligible, never merged                         : ${n_skip}   (mate on another contig ${s_contig}, no MC tag ${s_nomc}, odd orientation ${s_orient}, N in UMI / no UMI ${s_umi}, no reference bases ${s_cigar})"
    log "      molecules (templates after merging)                : ${n_mol} of ${n_elig} eligible templates"
    log "      merged molecules (>= 2 templates), largest         : ${n_merged}, ${largest} templates"
    log "      templates removed (both mates)                     : ${n_rm}   (${pct_rm} % of the templates scanned)"
    log "      templates left                                     : ${n_left}"
    log "      templates with a 5' clip >= 3 bp, before the sweep : ${n_clip} of ${n_templ}   (${pct_clip} %)"
    if (( n_r1 > 0 && n_elig * 10 < n_r1 * 9 )); then
        warn "[${sample}] step 13E: only ${n_elig} of ${n_r1} templates were eligible (less than 90 %). Is the MC tag missing, or are many mates on other contigs? The sweep can only merge eligible templates."
    fi
    {
        printf '# id: "end_sweep"\n'
        printf '# section_name: "End-tolerant duplicate sweep (step 13E)"\n'
        printf '# description: "Read pairs with the same UMI pair whose two unclipped 5-prime ends are all within End_tolerance_bp of each other (single linkage, --dedup-strands %s) are ONE molecule; the best pair is kept and the others are removed with both mates. They are PCR copies that picard and fgbio had left as separate molecules because variable 5-prime soft-clips shifted their duplicate key. Not_eligible (never merged) = mate on another contig, no MC tag, odd orientation, N in the UMI. Clipped_5prime_pct_before = templates with a clip of at least 3 bases at a 5-prime end, before the sweep. Sample name = {SAMPLE}_endsweep."\n' "$DEDUP_STRANDS"
        printf '# plot_type: "table"\n'
        printf 'Sample\tEnd_tolerance_bp\tTemplates_scanned\tNot_eligible\tMerged_molecules\tTemplates_removed\tTemplates_removed_pct\tLargest_merge\tClipped_5prime_pct_before\tTemplates_left\n'
        printf '%s_endsweep\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$sample" "$END_TOLERANCE" "$n_r1" "$n_skip" "$n_merged" "$n_rm" "$pct_rm" "$largest" "$pct_clip" "$n_left"
    } > "${qc}/${sample}_endsweep_mqc.tsv" || warn "[${sample}] could not write ${qc}/${sample}_endsweep_mqc.tsv (non-fatal)"
    return 0
}

end_sweep_step() {
    local SAMPLE="$1" FINAL_BAM="$2" QC="$3" TMP="$4" THREADS="$5"
    local FINAL_BAI="${FINAL_BAM%.bam}.bai"
    local PRE_BAM="${TMP}/${SAMPLE}.dedup.pre_endsweep.bam" PRE_BAI="${TMP}/${SAMPLE}.dedup.pre_endsweep.bai"
    local scan_stats="${TMP}/${SAMPLE}_endsweep_scan.stats" cl_stats="${TMP}/${SAMPLE}_endsweep_cluster.stats"
    local ap_stats="${TMP}/${SAMPLE}_endsweep_apply.stats"
    local drop="${TMP}/${SAMPLE}_endsweep_drop.txt" audit="${TMP}/${SAMPLE}_endsweep_audit.tsv"
    local partial="${TMP}/${SAMPLE}.endsweep.partial.bam" partial_bai="${TMP}/${SAMPLE}.endsweep.partial.bai"
    local want have="" have_removed="" marker="" note="" need_restore=false why=""
    local vthreads=$(( THREADS < 4 ? THREADS : 4 ))
    local -a ps=()
    want="$(_endsweep_signature)"

    step "[${SAMPLE}] Step 13E -- end-tolerant duplicate sweep"
    activate_tools samtools

    # (1) an earlier run died while the BAM was being replaced: PRE_BAM is the un-swept original, the BAM in place
    #     may be half-way. Put the original back and start again (the sweep always starts from the un-swept BAM).
    if ! _ckpt_exists "$SAMPLE" "13E_end_sweep" && [[ -s "$PRE_BAM" ]]; then
        warn "[${SAMPLE}] Step 13E: ${PRE_BAM##*/} exists but the step is not marked done: an earlier sweep was interrupted while the BAM was being replaced. The un-swept BAM is put back and the step starts again."
        mv -f "$PRE_BAM" "$FINAL_BAM" || die "[${SAMPLE}] Step 13E: could not put back ${PRE_BAM}"
        rm -f "$FINAL_BAI" "${FINAL_BAM}.bai"
        if [[ -f "$PRE_BAI" ]]; then mv -f "$PRE_BAI" "$FINAL_BAI" || die "[${SAMPLE}] Step 13E: could not put back ${PRE_BAI}"; fi
        _ensure_index "$SAMPLE" "$FINAL_BAM" "$FINAL_BAI" "$THREADS"
        invalidate_post_sweep_checkpoints "$SAMPLE"
    fi

    # (2) what did an earlier run record?
    if ckpt_done "$SAMPLE" "13E_end_sweep"; then
        marker="$(ckpt_value "$SAMPLE" "13E_end_sweep")"
        have="${marker%%|*}"
        if [[ "$marker" == *"|removed="* ]]; then have_removed="${marker##*|removed=}"; fi
    fi
    if [[ -n "$have" && "$have" == "$want" ]]; then
        log "Step 13E already done with the same settings, skipping  (${want#endsweep-v1 }; ${have_removed:-?} template(s) were removed)"
        # an earlier run may have been killed between the marker and the removal of the un-swept copy
        if [[ -e "$PRE_BAM" ]]; then do_intermediate_cleanup "step 13E (un-swept BAM)" "$PRE_BAM" "$PRE_BAI"; fi
        return 0
    fi
    if [[ -n "$have" ]]; then
        if [[ "$have" == "endsweep-v1 off" || "$have_removed" == "0" ]]; then
            note="settings changed (earlier: ${have#endsweep-v1 }; now: ${want#endsweep-v1 }); the earlier run left the BAM as it was"
        else
            need_restore=true
            note="settings changed (earlier: ${have#endsweep-v1 }; now: ${want#endsweep-v1 }) and the earlier run removed templates from the BAM"
        fi
        why="$note"
    else
        why="no finished sweep yet"
    fi

    # (3) the BAM an earlier sweep changed has to come back before anything else is done with it
    if [[ "$need_restore" == true ]]; then
        if [[ -s "$PRE_BAM" ]]; then
            warn "[${SAMPLE}] Step 13E: ${note}; the un-swept BAM ${PRE_BAM##*/} is put back first"
            mv -f "$PRE_BAM" "$FINAL_BAM" || die "[${SAMPLE}] Step 13E: could not put back ${PRE_BAM}"
            rm -f "$FINAL_BAI" "${FINAL_BAM}.bai"
            if [[ -f "$PRE_BAI" ]]; then mv -f "$PRE_BAI" "$FINAL_BAI" || die "[${SAMPLE}] Step 13E: could not put back ${PRE_BAI}"; fi
            _ensure_index "$SAMPLE" "$FINAL_BAM" "$FINAL_BAI" "$THREADS"
            ckpt_clear "$SAMPLE" "13E_end_sweep"
            invalidate_post_sweep_checkpoints "$SAMPLE"
        else
            error "[${SAMPLE}] Step 13E has to be redone (${why}), but the un-swept BAM no longer exists: ${PRE_BAM}"
            error "[${SAMPLE}]   (--cleanup-intermediate or --cleanup removed it after the earlier sweep; a sweep is never run twice on the same BAM.)"
            local _hT="${have#*T=}"; _hT="${_hT%% *}"; local _hS="${have##*strands=}"
            error "[${SAMPLE}]   Option 1: keep the earlier result: re-run with the settings it was built with: --end-tolerance ${_hT} --dedup-strands ${_hS}"
            error "[${SAMPLE}]   Option 2: recompute the sample from the FASTQs with the new settings: re-run with --force"
            die   "[${SAMPLE}] Step 13E: cannot be redone without the un-swept BAM"
        fi
    fi

    # (4) sweep off: nothing to compute
    if ! _endsweep_on; then
        ckpt_clear "$SAMPLE" "13E_end_sweep"
        rm -f "${QC}/${SAMPLE}_endsweep_mqc.tsv" "${QC}/${SAMPLE}_endsweep_merged_molecules.tsv.gz"
        log "[${SAMPLE}] Step 13E is off ($(_endsweep_off_reason)): the BAM keeps the records step 13D wrote"
        ckpt_mark "$SAMPLE" "13E_end_sweep" "${want}|removed=0"
        return 0
    fi

    # (5) the sweep needs the full BAM
    if [[ ! -s "$FINAL_BAM" ]]; then
        error "[${SAMPLE}] Step 13E has to run (${why}), but the full BAM no longer exists: ${FINAL_BAM}"
        error "[${SAMPLE}]   (--vcr-only or an earlier cleanup removed it.)"
        error "[${SAMPLE}]   Option 1: keep the existing results as they are: re-run with --no-end-sweep"
        error "[${SAMPLE}]   Option 2: recompute the sample from the FASTQs with the sweep: re-run with --force"
        die   "[${SAMPLE}] Step 13E: cannot run without the full BAM"
    fi
    if [[ -n "$have" ]]; then warn "[${SAMPLE}] Step 13E is redone: ${why}"; fi

    # (6) stage 1: which templates are copies of one molecule?
    ckpt_clear "$SAMPLE" "13E_end_sweep"
    rm -f "$scan_stats" "$cl_stats" "$ap_stats" "$drop" "$audit" "$partial" "$partial_bai" \
          "${QC}/${SAMPLE}_endsweep_mqc.tsv" "${QC}/${SAMPLE}_endsweep_merged_molecules.tsv.gz"
    log "  -> read-1 scan | sort by UMI pair and ends | single-linkage clustering (T = ${END_TOLERANCE} bp, strands = ${DEDUP_STRANDS})"
    if samtools view -@ "${vthreads}" -f 65 -F 3340 "${FINAL_BAM}" 2>> "${LOGFILE}" \
       | awk -v mode=emit -v strands="${DEDUP_STRANDS}" -v stats="${scan_stats}" -f "${END_SWEEP_SCAN_AWK}" 2>> "${LOGFILE}" \
       | _sweep_sort "${TMP}" 2>> "${LOGFILE}" \
       | LC_ALL=C awk -v T="${END_TOLERANCE}" -v drop="${drop}" -v audit="${audit}" -v stats="${cl_stats}" \
             -f "${END_SWEEP_CLUSTER_AWK}" 2>> "${LOGFILE}"
    then
        ps=(0 0 0 0)
    else
        ps=("${PIPESTATUS[@]}")
    fi
    local codes="" c bad=false
    for c in "${ps[@]}"; do codes+="${c} "; [[ "$c" != "0" ]] && bad=true; done
    if [[ "$bad" == true || ! -s "$scan_stats" || ! -s "$cl_stats" || ! -f "$drop" ]]; then
        rm -f "$drop" "$audit" "$scan_stats" "$cl_stats"
        die "[${SAMPLE}] Step 13E: the sweep pipeline failed (exit codes view/scan/sort/cluster: ${codes}) -- see ${LOGFILE}. The BAM was not changed. Use --no-end-sweep to skip this step."
    fi
    local n_removed
    n_removed="$(_kvn "$cl_stats" removed)"
    if [[ "$(wc -l < "$drop" | tr -d ' ')" != "$n_removed" ]]; then
        die "[${SAMPLE}] Step 13E: the removal list (${drop}) does not match the statistics (${n_removed} templates): not applied. The BAM was not changed."
    fi

    # (7) stage 2: write the BAM again without them, verify, replace
    if (( n_removed == 0 )); then
        log "  -> no template is a copy of another one at T = ${END_TOLERANCE}: the BAM is left as it is"
    else
        log "  -> removing ${n_removed} template(s) (both mates) from the BAM"
        if samtools view -h -@ "${vthreads}" "${FINAL_BAM}" 2>> "${LOGFILE}" \
           | awk -v drop="${drop}" -v stats="${ap_stats}" -f "${END_SWEEP_APPLY_AWK}" 2>> "${LOGFILE}" \
           | samtools view -b -@ "${THREADS}" -o "${partial}" - 2>> "${LOGFILE}"
        then
            ps=(0 0 0)
        else
            ps=("${PIPESTATUS[@]}")
        fi
        codes=""; bad=false
        for c in "${ps[@]}"; do codes+="${c} "; [[ "$c" != "0" ]] && bad=true; done
        if [[ "$bad" == true || ! -s "$partial" || ! -s "$ap_stats" ]]; then
            rm -f "$partial" "$partial_bai"
            die "[${SAMPLE}] Step 13E: writing the swept BAM failed (exit codes view/awk/view: ${codes}) -- see ${LOGFILE}. The BAM was not changed."
        fi
        samtools quickcheck -v "${partial}" >> "${LOGFILE}" 2>&1 \
            || { rm -f "$partial" "$partial_bai"; die "[${SAMPLE}] Step 13E: the swept BAM failed samtools quickcheck (truncated?). The BAM was not changed."; }
        samtools index -@ "${THREADS}" "${partial}" "${partial_bai}" >> "${LOGFILE}" 2>&1 \
            || { rm -f "$partial" "$partial_bai"; die "[${SAMPLE}] Step 13E: samtools index of the swept BAM failed. The BAM was not changed."; }
        # the records add up: before = kept + removed, after = kept, and every removed template took at least one record
        local n_old n_new n_kept n_rec_rm
        n_old="$(_bam_total_records "$FINAL_BAM")"; n_new="$(_bam_total_records "$partial")"
        n_kept="$(_kvn "$ap_stats" records_kept)";  n_rec_rm="$(_kvn "$ap_stats" records_removed)"
        if [[ ! "$n_old" =~ ^[0-9]+$ || ! "$n_new" =~ ^[0-9]+$ ]] \
           || (( n_old != n_kept + n_rec_rm || n_new != n_kept || n_rec_rm < n_removed )); then
            rm -f "$partial" "$partial_bai"
            die "[${SAMPLE}] Step 13E: the record counts do not add up (BAM before ${n_old:-?}, kept ${n_kept}, removed ${n_rec_rm}, BAM after ${n_new:-?}, templates to remove ${n_removed}). The BAM was not changed."
        fi
        if (( n_rec_rm != 2 * n_removed )); then
            warn "[${SAMPLE}] step 13E: ${n_rec_rm} records were removed for ${n_removed} templates (2 per template expected): some templates had no mate record in the BAM"
        fi
        # replace: the un-swept BAM moves aside (kept until --cleanup-intermediate), the swept one takes its place
        rm -f "$PRE_BAM" "$PRE_BAI"
        mv "$FINAL_BAM" "$PRE_BAM" || { rm -f "$partial" "$partial_bai"; die "[${SAMPLE}] Step 13E: could not move ${FINAL_BAM} aside"; }
        if [[ -f "$FINAL_BAI" ]]; then mv "$FINAL_BAI" "$PRE_BAI" || true; fi
        rm -f "${FINAL_BAM}.bai"
        if ! mv "$partial" "$FINAL_BAM" || ! mv "$partial_bai" "$FINAL_BAI"; then
            rm -f "$FINAL_BAM" "$FINAL_BAI"
            mv -f "$PRE_BAM" "$FINAL_BAM" || true
            if [[ -f "$PRE_BAI" ]]; then mv -f "$PRE_BAI" "$FINAL_BAI" || true; fi
            die "[${SAMPLE}] Step 13E: could not move the swept BAM into place; the un-swept BAM was put back"
        fi
        check_output "$FINAL_BAM" "swept final BAM"
        invalidate_post_sweep_checkpoints "$SAMPLE"
        if [[ -s "$audit" ]]; then
            gzip -c "$audit" > "${QC}/${SAMPLE}_endsweep_merged_molecules.tsv.gz" \
                || warn "[${SAMPLE}] could not write ${QC}/${SAMPLE}_endsweep_merged_molecules.tsv.gz (non-fatal)"
        fi
    fi

    end_sweep_report "$SAMPLE" "$QC" "$TMP" || true
    ckpt_mark "$SAMPLE" "13E_end_sweep" "${want}|removed=${n_removed}"
    rm -f "$drop" "$audit"
    # The un-swept copy goes only NOW, after the marker: a run that is killed before this point finds the copy but no marker
    # and repairs the BAM from it (see (1)); the other order could leave a swept BAM that no marker vouches for.
    if (( n_removed > 0 )); then do_intermediate_cleanup "step 13E (un-swept BAM)" "$PRE_BAM" "$PRE_BAI"; fi
    return 0
}

# ==============================================================================
# STEP 24 -- FINAL-BAM DIAGNOSTICS   [both modes, v2.0.16; QC only, never fatal]
#   bam_diag_step SAMPLE FINAL_BAM QC_DIR TMP_DIR THREADS
#   One read-only pass over the final BAM: MAPQ classes of all primary mapped reads, and the share of templates that
#   have a soft/hard clip of >= 3 bases at the 5' end of at least one read (those clips shift the unclipped 5'
#   position that picard and fgbio use as duplicate key: class C2). Checkpoint 24_bam_diag.
#   QC files: {SAMPLE}_bam_diag_mqc.tsv (table), {SAMPLE}_bam_mapq_mqc.tsv (bar graph); sample name {SAMPLE}_final.
# ==============================================================================
bam_diag_step() {
    local SAMPLE="$1" FINAL_BAM="$2" QC="$3" TMP="$4" THREADS="$5"
    local tsv="${QC}/${SAMPLE}_bam_diag_mqc.tsv" tsv2="${QC}/${SAMPLE}_bam_mapq_mqc.tsv" stats="${TMP}/${SAMPLE}_bam_diag.stats"
    local vthreads=$(( THREADS < 4 ? THREADS : 4 ))
    local -a ps=()
    step "[${SAMPLE}] Step 24 -- final-BAM diagnostics (MAPQ classes, 5' clips)"
    if ckpt_done "$SAMPLE" "24_bam_diag" && [[ -s "$tsv" && -s "$tsv2" ]]; then
        log "Step 24 already done, skipping"; return 0
    fi
    ckpt_clear "$SAMPLE" "24_bam_diag"
    if [[ ! -s "$FINAL_BAM" ]]; then
        warn "[${SAMPLE}] Step 24 skipped: the full BAM is not available (QC only, non-fatal)"; return 0
    fi
    activate_tools samtools
    rm -f "$stats" "$tsv" "$tsv2"
    if samtools view -@ "${vthreads}" -F 2308 "${FINAL_BAM}" 2>> "${LOGFILE}" \
       | awk -v mode=diag -v clipmin=3 -v stats="${stats}" -f "${END_SWEEP_SCAN_AWK}" 2>> "${LOGFILE}"
    then
        ps=(0 0)
    else
        ps=("${PIPESTATUS[@]}")
    fi
    if [[ "${ps[0]}" != "0" || "${ps[1]}" != "0" || ! -s "$stats" ]]; then
        warn "[${SAMPLE}] Step 24: the diagnostics pass failed (exit codes view/awk: ${ps[*]}); QC only, non-fatal, it is retried on the next run"
        rm -f "$stats"; return 0
    fi
    local n_reads b0 b1 b2 b3 n_templ n_clip p0="NA" p1="NA" p2="NA" p3="NA" pc="NA"
    n_reads="$(_kvn "$stats" primary_reads)"; b0="$(_kvn "$stats" mapq_0)"; b1="$(_kvn "$stats" mapq_1_19)"
    b2="$(_kvn "$stats" mapq_20_59)"; b3="$(_kvn "$stats" mapq_60)"
    n_templ="$(_kvn "$stats" templates)"; n_clip="$(_kvn "$stats" templates_clip5)"
    if (( n_reads > 0 )); then
        p0="$(awk -v a="$b0" -v t="$n_reads" 'BEGIN{printf "%.2f", 100*a/t}')"; p1="$(awk -v a="$b1" -v t="$n_reads" 'BEGIN{printf "%.2f", 100*a/t}')"
        p2="$(awk -v a="$b2" -v t="$n_reads" 'BEGIN{printf "%.2f", 100*a/t}')"; p3="$(awk -v a="$b3" -v t="$n_reads" 'BEGIN{printf "%.2f", 100*a/t}')"
    fi
    if (( n_templ > 0 )); then pc="$(awk -v a="$n_clip" -v t="$n_templ" 'BEGIN{printf "%.2f", 100*a/t}')"; fi
    log "  [${SAMPLE}] Final-BAM diagnostics"
    log "      primary mapped reads                    : ${n_reads}"
    log "      MAPQ 0 / 1-19 / 20-59 / 60              : ${p0} % / ${p1} % / ${p2} % / ${p3} %"
    log "      templates with a 5' clip >= 3 bp        : ${n_clip} of ${n_templ}   (${pc} %)"
    {
        printf '# id: "bam_diag"\n'
        printf '# section_name: "Final BAM diagnostics (step 24)"\n'
        printf '# description: "Mapping quality and 5-prime ends of the final BAM. MAPQ columns = share of the primary mapped reads. Clipped_5prime_pct = templates with a soft or hard clip of at least 3 bases at the 5-prime end of at least one read: such clips shift the unclipped 5-prime position that picard and fgbio use as duplicate key (class C2). Templates_scanned = read 1 of primary mapped pairs with an MC tag. Sample name = {SAMPLE}_final."\n'
        printf '# plot_type: "table"\n'
        printf 'Sample\tPrimary_reads\tMAPQ_0_pct\tMAPQ_1_19_pct\tMAPQ_20_59_pct\tMAPQ_60_pct\tTemplates_scanned\tClipped_5prime_pct\n'
        printf '%s_final\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$SAMPLE" "$n_reads" "$p0" "$p1" "$p2" "$p3" "$n_templ" "$pc"
    } > "$tsv" || warn "[${SAMPLE}] could not write ${tsv} (non-fatal)"
    {
        printf '# id: "bam_mapq"\n'
        printf '# section_name: "MAPQ of the final BAM (step 24)"\n'
        printf '# description: "Mapping quality of all primary mapped reads in the final BAM, in four classes (MAPQ 0 = multi-mapped, ambiguous). Sample name = {SAMPLE}_final."\n'
        printf '# plot_type: "bargraph"\n'
        printf '# pconfig:\n'
        printf '#     id: "bam_mapq_plot"\n'
        printf '#     title: "MAPQ of the final BAM"\n'
        printf '#     ylab: "Reads"\n'
        printf '#     cpswitch_c_active: false\n'
        printf 'Sample\tMAPQ_0\tMAPQ_1_to_19\tMAPQ_20_to_59\tMAPQ_60\n'
        printf '%s_final\t%s\t%s\t%s\t%s\n' "$SAMPLE" "$b0" "$b1" "$b2" "$b3"
    } > "$tsv2" || warn "[${SAMPLE}] could not write ${tsv2} (non-fatal)"
    rm -f "$stats"
    if [[ -s "$tsv" && -s "$tsv2" ]]; then ckpt_mark "$SAMPLE" "24_bam_diag"; fi
    return 0
}

# ==============================================================================
# STEP 23 -- VARIANT-CALLING-READY (VCR) BAM   [optional, v2.0.13]
#   vcr_step SAMPLE FINAL_BAM QC_DIR TMP_DIR THREADS
#
#   {SAMPLE}.{mode}.vcr.bam  =  FINAL_BAM
#                               minus records with flag 0x800 and/or 0x100  (--vcr-drop)
#                               minus records with MAPQ < --vcr-min-mapq    (0 = off)
#                               minus pairs that are not properly paired    (--vcr-proper-pair,
#                                 v2.0.15: flag 0x2 and |TLEN| <= --max-insert)
#   done in ONE 'samtools view -F <mask> [-q N] [-f 2 -e ...]' pass. Primary records of
#   chimeric reads are kept (soft clip + SA tag intact); only the second
#   half-alignment (supplementary record) is removed.
#
#   Order of work: create + index + verify (fatal if it fails)
#                  -> flagstat (needed for the summary)
#                  -> samtools stats + CollectHsMetrics in the background (non-fatal)
#                  -> optional deletion of the full BAM (--vcr-only)
#   Checkpoints: 23_vcr_bam, 23b_vcr_flagstat, 23c_vcr_stats, 23d_vcr_hsmetrics
#   QC files   : {SAMPLE}_vcr.flagstat.txt, {SAMPLE}_vcr.samtools_stats.txt,
#                {SAMPLE}_vcr.hs_metrics.txt, {SAMPLE}_vcr_filter_mqc.tsv
#                (every name carries the _vcr stage tag: never a bare sample name)
#
#   v2.0.15 -- the 23_vcr_bam marker STORES the settings (--vcr-drop, --vcr-min-mapq,
#   --vcr-proper-pair, --max-insert). Same settings -> step 23 is skipped. Changed settings, or a
#   marker from v2.0.13/14 (empty; those runs had no gate) -> only step 23 is redone from the full
#   BAM, together with 23b/c/d and the filter table, and a warning says why. If the full BAM is
#   gone (--vcr-only) the sample stops with the two ways out spelled out. A v2.0.13/14 marker is
#   kept as it is when the gate is off (--no-vcr-proper-pair), because that is what it contains.
#   To add or change the VCR BAM of a finished run: re-run the SAME command with the new options.
# ==============================================================================
# flagstat lines read "<QC-passed> + <QC-failed> <label>"; the sum of both is used
_fs_total()         { awk '/ in total /{print $1+$3; exit}' "$1" 2>/dev/null || true; }
_fs_secondary()     { awk '/ secondary$/{print $1+$3; exit}' "$1" 2>/dev/null || true; }
_fs_supplementary() { awk '/ supplementary$/{print $1+$3; exit}' "$1" 2>/dev/null || true; }
_fs_mapped()        { awk '/^[0-9]+ \+ [0-9]+ mapped \(/{print $1+$3; exit}' "$1" 2>/dev/null || true; }

# checkpoint marker present on disk (ckpt_done() answers false under --force)
_ckpt_exists() { [[ -f "${CHECKPOINT_BASE}/${1}/${2}.done" ]]; }

# v2.0.15: the settings a VCR BAM depends on, stored in the 23_vcr_bam checkpoint. If you add a
# setting that changes the VCR BAM, add it here (and bump 'vcr-sig-v1') so old BAMs are rebuilt.
_vcr_signature() {
    local pp="off" es=""
    [[ "$VCR_PROPER_PAIR" == true ]] && pp="on:${MAX_INSERT}"
    # v2.0.16: with the end-tolerant sweep on, the VCR BAM is made from the swept BAM. Appended only then,
    # so a VCR BAM written with the sweep off (or by v2.0.15) keeps its marker when the sweep stays off.
    if _endsweep_on; then es=" endsweep=${END_TOLERANCE}:${DEDUP_STRANDS}"; fi
    printf 'vcr-sig-v1 drop=%s minmapq=%s proper_pair=%s%s' "$VCR_DROP" "$VCR_MIN_MAPQ" "$pp" "$es"
}

# VCR filter summary: log + MultiQC custom-content table. Non-fatal: a problem only skips it.
#   vcr_filter_summary SAMPLE FINAL_BAM QC TMP THREADS MASK
# Every removed record is counted ONCE, so the columns add up:
#   input = supplementary + secondary + unmapped + MAPQ + not_proper_pair + output
# v2.0.15: with the proper-pair gate on, the records the OLD filters (-F MASK [-q N]) alone would keep
# are counted in one extra read-only pass over the full BAM; the gate's share is that number minus
# the output. With the gate off the arithmetic is the v2.0.13/14 one (flagstat of final and VCR BAM).
vcr_filter_summary() {
    local SAMPLE="$1" FINAL_BAM="$2" QC="$3" TMP="$4" THREADS="$5" mask="$6"
    local fs_vcr="${QC}/${SAMPLE}_vcr.flagstat.txt"
    local fs_fin="${QC}/${SAMPLE}_final.flagstat.txt"
    local mqc_tsv="${QC}/${SAMPLE}_vcr_filter_mqc.tsv"
    local -a q_args=()
    if (( VCR_MIN_MAPQ > 0 )); then q_args=(-q "${VCR_MIN_MAPQ}"); fi
    if [[ ! -s "$fs_fin" && -s "$FINAL_BAM" ]]; then
        activate_tools samtools
        samtools flagstat -@ "${THREADS}" "${FINAL_BAM}" > "${TMP}/${SAMPLE}_final.flagstat.tmp" 2>> "${LOGFILE}" \
            && fs_fin="${TMP}/${SAMPLE}_final.flagstat.tmp" || true
    fi
    if [[ ! -s "$fs_fin" || ! -s "$fs_vcr" ]]; then
        warn "[${SAMPLE}] VCR filter summary skipped: flagstat of final and/or VCR BAM unavailable (non-fatal)"
        return 0
    fi
    local n_in n_out n_sup n_sec m_in m_out
    n_in="$(_fs_total "$fs_fin")";          n_in="${n_in:-0}"
    n_out="$(_fs_total "$fs_vcr")";         n_out="${n_out:-0}"
    n_sup="$(_fs_supplementary "$fs_fin")"; n_sup="${n_sup:-0}"
    n_sec="$(_fs_secondary "$fs_fin")";     n_sec="${n_sec:-0}"
    m_in="$(_fs_mapped "$fs_fin")";         m_in="${m_in:-$n_in}"
    m_out="$(_fs_mapped "$fs_vcr")";        m_out="${m_out:-$n_out}"
    local rm_sup=0 rm_sec=0
    [[ "$VCR_DROP" != "secondary"     ]] && rm_sup="$n_sup"
    [[ "$VCR_DROP" != "supplementary" ]] && rm_sec="$n_sec"
    local rm_other rm_unm rm_mapq rm_pp=0 pp_txt="gate off" pp_words="gate off"
    if [[ "$VCR_PROPER_PAIR" == true ]]; then
        pp_txt="$(_pp_gate_text)"; pp_words="$(_pp_gate_words)"
        local n_pass12=""
        if [[ -s "$FINAL_BAM" ]]; then
            activate_tools samtools
            n_pass12="$(samtools view -@ "${THREADS}" -c -F "${mask}" "${q_args[@]+"${q_args[@]}"}" "${FINAL_BAM}" 2>> "${LOGFILE}" || true)"
        fi
        if [[ ! "$n_pass12" =~ ^[0-9]+$ ]]; then
            warn "[${SAMPLE}] VCR filter summary skipped: the full BAM is needed to count what the gate removed and it is not available (non-fatal)"
            return 0
        fi
        rm_pp=$(( n_pass12 - n_out )); (( rm_pp < 0 )) && rm_pp=0
        rm_other=$(( n_in - rm_sup - rm_sec - n_pass12 ))     # primary records the MAPQ filter removed
        (( rm_other < 0 )) && rm_other=0
        # unmapped records (MAPQ 0) are swept out by any -q >= 1; with -q 0 the gate takes them
        rm_unm=0
        if (( VCR_MIN_MAPQ >= 1 )); then rm_unm=$(( n_in - m_in )); fi
        (( rm_unm > rm_other )) && rm_unm="$rm_other"
    else
        rm_other=$(( n_in - rm_sup - rm_sec - n_out ))
        (( rm_other < 0 )) && rm_other=0
        # unmapped records (MAPQ 0) are swept out by any -q >= 1 filter
        rm_unm=$(( (n_in - m_in) - (n_out - m_out) ))
        (( rm_unm < 0 )) && rm_unm=0
        (( rm_unm > rm_other )) && rm_unm="$rm_other"
    fi
    rm_mapq=$(( rm_other - rm_unm ))
    local pct
    pct="$(awk -v a="$n_out" -v b="$n_in" 'BEGIN{ if (b>0) printf "%.2f", 100*a/b; else print "NA" }')"
    log "  [${SAMPLE}] VCR filter summary  (drop=${VCR_DROP}, min MAPQ=${VCR_MIN_MAPQ}, proper-pair gate: ${pp_txt})"
    log "      input records          : ${n_in}"
    log "      supplementary removed  : ${rm_sup}   (flag 0x800)"
    log "      secondary removed      : ${rm_sec}   (flag 0x100)"
    log "      unmapped removed       : ${rm_unm}   (MAPQ 0, only if min MAPQ >= 1)"
    log "      MAPQ-filtered (mapped) : ${rm_mapq}   (MAPQ < ${VCR_MIN_MAPQ}: ambiguous multi-mappers)"
    log "      not properly paired    : ${rm_pp}   (proper-pair gate; 0 when the gate is off)"
    log "      output records         : ${n_out}   (${pct} % of input)"
    if [[ "$n_out" -eq 0 ]]; then
        warn "[${SAMPLE}] VCR BAM contains no records -- check --vcr-drop / --vcr-min-mapq"
    fi
    {
        printf '# id: "vcr_filter"\n'
        printf '# section_name: "VCR filter (step 23)"\n'
        printf '# description: "Records removed from the final BAM to make the variant-calling-ready BAM (drop=%s, min MAPQ=%s, proper-pair gate: %s). Not_proper_pair_removed = records that passed the other filters but were removed by the gate (0 = gate off). Sample name = {SAMPLE}_vcr."\n' "$VCR_DROP" "$VCR_MIN_MAPQ" "$pp_words"
        printf '# plot_type: "table"\n'
        printf 'Sample\tInput_records\tSupplementary_removed\tSecondary_removed\tUnmapped_removed\tMAPQ_removed\tNot_proper_pair_removed\tOutput_records\tPercent_kept\n'
        printf '%s_vcr\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$SAMPLE" "$n_in" "$rm_sup" "$rm_sec" "$rm_unm" "$rm_mapq" "$rm_pp" "$n_out" "$pct"
    } > "$mqc_tsv" || warn "[${SAMPLE}] could not write ${mqc_tsv} (non-fatal)"
    return 0
}

vcr_step() {
    local SAMPLE="$1" FINAL_BAM="$2" QC="$3" TMP="$4" THREADS="$5"
    local VCR_BAM="${FINAL_BAM%.bam}.vcr.bam"
    local VCR_BAI="${VCR_BAM%.bam}.bai"
    local mask
    case "$VCR_DROP" in
        supplementary) mask=2048 ;;
        secondary)     mask=256  ;;
        *)             mask=2304 ;;
    esac

    step "[${SAMPLE}] Step 23 -- variant-calling-ready BAM"
    # v2.0.15: the checkpoint stores the settings the VCR BAM was built with. The BAM is reused
    # only if they equal the settings requested now; otherwise (and for a v2.0.13/14 marker, which
    # stores nothing and never had the gate) step 23 - and only step 23 - is redone.
    local sig stored="" why_rebuild="" have_old=false
    sig="$(_vcr_signature)"
    if ckpt_done "$SAMPLE" "23_vcr_bam" && [[ -s "$VCR_BAM" ]]; then
        have_old=true
        stored="$(ckpt_value "$SAMPLE" "23_vcr_bam")"
        if [[ "$stored" == "$sig" ]]; then
            log "Step 23 already done with the same settings, skipping  (${sig#vcr-sig-v1 })"
        elif [[ -z "$stored" && "$VCR_PROPER_PAIR" != true ]]; then
            # legacy marker (v2.0.13/14) and the gate is off now: that is what v2.0.14 built. Its drop /
            # min-MAPQ values are not recorded, so they are taken to be the ones requested now.
            warn "[${SAMPLE}] Step 23: the VCR BAM was written by v2.0.13/14 (settings not recorded); kept as it is, assuming it was built with the settings requested now. To rebuild it: --force, or delete ${VCR_BAM##*/} and ${CHECKPOINT_BASE}/${SAMPLE}/23_vcr_bam.done"
        elif [[ -z "$stored" ]]; then
            why_rebuild="the existing VCR BAM was written by v2.0.13/14, without the proper-pair gate"
        else
            why_rebuild="the settings changed (built with: ${stored#vcr-sig-v1 }; requested now: ${sig#vcr-sig-v1 })"
        fi
    else
        why_rebuild="no finished VCR BAM yet"
    fi

    if [[ -n "$why_rebuild" ]]; then
        if [[ "$have_old" == true ]]; then
            if [[ ! -s "$FINAL_BAM" ]]; then
                local gate_cmd="-f 2"
                (( MAX_INSERT > 0 )) && gate_cmd+=" -e 'tlen >= -${MAX_INSERT} && tlen <= ${MAX_INSERT}'"
                error "[${SAMPLE}] Step 23 has to be redone (${why_rebuild}), but the full BAM no longer exists: ${FINAL_BAM}"
                error "[${SAMPLE}]   (--vcr-only or an earlier cleanup removed it, so the VCR BAM cannot be rebuilt from it.)"
                if [[ -z "$stored" ]]; then
                    error "[${SAMPLE}]   Option 1: keep the existing VCR BAM as it is: re-run with --no-vcr-proper-pair"
                else
                    error "[${SAMPLE}]   Option 1: keep the existing VCR BAM as it is: re-run with the settings it was built with (${stored#vcr-sig-v1 })"
                fi
                error "[${SAMPLE}]   Option 2: apply the gate to the existing VCR BAM yourself. This gives the same records as a rebuild"
                error "[${SAMPLE}]             as long as that BAM was built with the same or a weaker --vcr-drop / --vcr-min-mapq:"
                error "[${SAMPLE}]               samtools view -b ${gate_cmd} -o ${VCR_BAM%.bam}.gated.bam ${VCR_BAM} && samtools index ${VCR_BAM%.bam}.gated.bam"
                die "[${SAMPLE}] Step 23: cannot be redone without the full BAM"
            fi
            warn "[${SAMPLE}] Step 23 is redone: ${why_rebuild}"
        fi
        ckpt_clear "$SAMPLE" "23_vcr_bam"
        # everything derived from the old VCR BAM is stale: its QC checkpoints and files, and the filter table
        ckpt_clear "$SAMPLE" "23b_vcr_flagstat"; ckpt_clear "$SAMPLE" "23c_vcr_stats"; ckpt_clear "$SAMPLE" "23d_vcr_hsmetrics"
        rm -f "${QC}/${SAMPLE}_vcr.flagstat.txt" "${QC}/${SAMPLE}_vcr.samtools_stats.txt" \
              "${QC}/${SAMPLE}_vcr.hs_metrics.txt" "${QC}/${SAMPLE}_vcr.per_target_coverage.txt" \
              "${QC}/${SAMPLE}_vcr_filter_mqc.tsv"
        [[ -s "$FINAL_BAM" ]] \
            || die "[${SAMPLE}] Step 23: final BAM not found (${FINAL_BAM}); cannot build the VCR BAM. Re-run with --force."
        activate_tools samtools
        local partial="${TMP}/${SAMPLE}.vcr.partial.bam"
        local -a q_args=() gate_args=()
        (( VCR_MIN_MAPQ > 0 )) && q_args=(-q "${VCR_MIN_MAPQ}")
        local gate_txt=""
        if [[ "$VCR_PROPER_PAIR" == true ]]; then
            _pp_gate_args; gate_args=("${PP_GATE_ARGS[@]}"); gate_txt=" + $(_pp_gate_text)"
        fi
        rm -f "$partial" "$VCR_BAM" "$VCR_BAI"
        log "  -> samtools view -F ${mask}${q_args[0]:+ -q ${VCR_MIN_MAPQ}}${gate_txt}   (drop=${VCR_DROP}, min MAPQ=${VCR_MIN_MAPQ})"
        if ! samtools view -@ "${THREADS}" -b -F "${mask}" "${q_args[@]+"${q_args[@]}"}" \
                "${gate_args[@]+"${gate_args[@]}"}" \
                -o "${partial}" "${FINAL_BAM}" >> "${LOGFILE}" 2>&1; then
            rm -f "${partial}"
            die "[${SAMPLE}] Step 23: samtools view (VCR filter) failed"
        fi
        samtools quickcheck -v "${partial}" >> "${LOGFILE}" 2>&1 \
            || die "[${SAMPLE}] Step 23: VCR BAM failed samtools quickcheck (truncated?)"
        mv "${partial}" "${VCR_BAM}"
        if ! samtools index -@ "${THREADS}" "${VCR_BAM}" "${VCR_BAI}" >> "${LOGFILE}" 2>&1; then
            die "[${SAMPLE}] Step 23: samtools index of the VCR BAM failed"
        fi
        check_output "$VCR_BAM" "VCR BAM"
        ckpt_mark "$SAMPLE" "23_vcr_bam" "$sig"
    fi

    # ---- 23b: flagstat of the VCR BAM (foreground, quick; needed for the summary)
    local fs_vcr="${QC}/${SAMPLE}_vcr.flagstat.txt"
    local fs_fin="${QC}/${SAMPLE}_final.flagstat.txt"
    if ! ckpt_done "$SAMPLE" "23b_vcr_flagstat" || [[ ! -s "$fs_vcr" ]]; then
        ckpt_clear "$SAMPLE" "23b_vcr_flagstat"
        activate_tools samtools
        if samtools flagstat -@ "${THREADS}" "${VCR_BAM}" > "${fs_vcr}" 2>> "${LOGFILE}" && [[ -s "$fs_vcr" ]]; then
            ckpt_mark "$SAMPLE" "23b_vcr_flagstat"
        else
            warn "[${SAMPLE}] samtools flagstat (VCR) failed (non-fatal)"
        fi
    fi

    # ---- filter summary: log + MultiQC custom-content table (non-fatal)
    if [[ ! -s "${QC}/${SAMPLE}_vcr_filter_mqc.tsv" ]]; then
        vcr_filter_summary "$SAMPLE" "$FINAL_BAM" "$QC" "$TMP" "$THREADS" "$mask" || true
    fi

    # ---- 23c/23d: samtools stats + CollectHsMetrics on the VCR BAM (background, non-fatal)
    local -a vp=() vn=() vl=()
    local need_stats=true need_hs=true
    if ckpt_done "$SAMPLE" "23c_vcr_stats" && [[ -s "${QC}/${SAMPLE}_vcr.samtools_stats.txt" ]]; then need_stats=false; fi
    if ckpt_done "$SAMPLE" "23d_vcr_hsmetrics" && [[ -s "${QC}/${SAMPLE}_vcr.hs_metrics.txt" ]]; then need_hs=false; fi

    if [[ "$need_stats" == true ]]; then
        ckpt_clear "$SAMPLE" "23c_vcr_stats"
        local lg_c="${TMP}/bg_23c_vcr_stats.log"
        local _sam="$MOD_SAMTOOLS"
        log "  -> samtools stats (VCR) [background]"
        (
            set -euo pipefail
            module purge 2>/dev/null || true
            _load_base_modules
            module load "$_sam"
            samtools stats "${VCR_BAM}" > "${QC}/${SAMPLE}_vcr.samtools_stats.txt"
        ) >> "$lg_c" 2>&1 &
        vp+=($!); vn+=("samtools stats VCR"); vl+=("$lg_c")
    fi
    if [[ "$need_hs" == true ]]; then
        ckpt_clear "$SAMPLE" "23d_vcr_hsmetrics"
        activate_tools picard
        local lg_d="${TMP}/bg_23d_vcr_hs.log"
        local _ebrp="$EBROOTPICARD" _jm="$JAVA_MEM"
        log "  -> CollectHsMetrics (VCR) [background]"
        (
            java -Xmx"${_jm}" -jar "${_ebrp}/picard.jar" CollectHsMetrics \
                I="${VCR_BAM}" \
                O="${QC}/${SAMPLE}_vcr.hs_metrics.txt" \
                R="${REFERENCE}" \
                BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                PER_TARGET_COVERAGE="${QC}/${SAMPLE}_vcr.per_target_coverage.txt" \
                VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}" VERBOSITY=WARNING \
                COVERAGE_CAP=100000
        ) >> "$lg_d" 2>&1 &
        vp+=($!); vn+=("CollectHsMetrics VCR"); vl+=("$lg_d")
    fi
    if [[ ${#vp[@]} -gt 0 ]]; then
        local i
        for i in "${!vp[@]}"; do
            if wait "${vp[$i]}"; then
                log "  [OK] ${vn[$i]}"
                case "${vn[$i]}" in
                    "samtools stats VCR")
                        if [[ -s "${QC}/${SAMPLE}_vcr.samtools_stats.txt" ]]; then ckpt_mark "$SAMPLE" "23c_vcr_stats"
                        else warn "[${SAMPLE}] samtools stats (VCR): output missing (non-fatal)"; fi ;;
                    "CollectHsMetrics VCR")
                        if [[ -s "${QC}/${SAMPLE}_vcr.hs_metrics.txt" ]]; then ckpt_mark "$SAMPLE" "23d_vcr_hsmetrics"
                        else warn "[${SAMPLE}] CollectHsMetrics (VCR): output missing (non-fatal)"; fi ;;
                esac
            else
                warn "  ${vn[$i]} FAILED (non-fatal)"
            fi
            [[ -f "${vl[$i]}" ]] && { cat "${vl[$i]}" >> "${LOGFILE}"; rm -f "${vl[$i]}"; }
        done
    fi

    # ---- --vcr-only: remove the full final BAM, but only when it is safe
    if [[ "$VCR_ONLY" == true ]]; then
        if [[ ! -e "$FINAL_BAM" ]]; then
            log "[${SAMPLE}] --vcr-only: full BAM already removed earlier"
        else
            local blockers=""
            [[ -s "$VCR_BAM" && -s "$VCR_BAI" ]] || blockers+="VCR BAM/index missing; "
            samtools quickcheck "$VCR_BAM" >/dev/null 2>&1 || blockers+="VCR BAM fails samtools quickcheck; "
            _ckpt_exists "$SAMPLE" "23_vcr_bam"         || blockers+="step 23 not marked done; "
            local _ck
            for _ck in 19_hs_metrics_post 20_flagstat 22a_aln_summary_final 22b_insert_size_final 22c_samtools_stats_final; do
                _ckpt_exists "$SAMPLE" "$_ck" || blockers+="${_ck} not finished; "
            done
            if [[ "$DO_ERROR_RATE" == true ]]; then
                _ckpt_exists "$SAMPLE" "21_error_rate_post" || blockers+="21_error_rate_post not finished; "
            fi
            # v2.0.16: the sweep (dedup mode) and the final-BAM diagnostics need the full BAM too
            if [[ "$PIPELINE_MODE" == "dedup" ]]; then
                _ckpt_exists "$SAMPLE" "13E_end_sweep" || blockers+="13E_end_sweep not finished; "
            fi
            _ckpt_exists "$SAMPLE" "24_bam_diag" || blockers+="24_bam_diag not finished; "
            if [[ -z "$blockers" ]]; then
                local sz
                sz="$(du -sh "$FINAL_BAM" 2>/dev/null | awk '{print $1}')" || sz="?"
                rm -f "$FINAL_BAM" "${FINAL_BAM%.bam}.bai" "${FINAL_BAM}.bai"
                log "[${SAMPLE}] --vcr-only: removed full BAM ${FINAL_BAM##*/} [${sz}]; kept ${VCR_BAM##*/}"
            else
                warn "[${SAMPLE}] --vcr-only: full BAM KEPT (${FINAL_BAM##*/}) because: ${blockers%; }"
                warn "[${SAMPLE}]   Re-run the same command: finished steps are skipped and the removal is retried."
            fi
        fi
    fi
}

# ==============================================================================
# CHECKPOINT SYSTEM
# ==============================================================================
ckpt_done()  { [[ "$FORCE" == true ]] && return 1; [[ -f "${CHECKPOINT_BASE}/${1}/${2}.done" ]]; }
# ckpt_mark SAMPLE STEP [VALUE]   (v2.0.15: an optional VALUE, e.g. a settings signature, is stored
#                                  in the marker; without it the marker is an empty file as before)
ckpt_mark()  {
    mkdir -p "${CHECKPOINT_BASE}/${1}"
    if [[ $# -ge 3 ]]; then printf '%s\n' "$3" > "${CHECKPOINT_BASE}/${1}/${2}.done"
    else touch "${CHECKPOINT_BASE}/${1}/${2}.done"; fi
    log "  [DONE] checkpoint: ${2}"
}
# ckpt_value SAMPLE STEP : first line stored in the marker ("" for an empty or missing marker)
ckpt_value() {
    local f="${CHECKPOINT_BASE}/${1}/${2}.done" v=""
    if [[ -f "$f" ]]; then IFS= read -r v < "$f" || true; fi
    printf '%s' "$v"
}
ckpt_clear() { rm -f "${CHECKPOINT_BASE}/${1}/${2}.done"; }

# ==============================================================================
# DISK SPACE CHECK
# ==============================================================================
check_disk_space() {
    local target_dir="$1" required_gb="${2:-150}"
    mkdir -p "$target_dir"
    local avail_kb avail_gb mount_point
    avail_kb=$(df --output=avail "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || avail_kb=0
    avail_gb=$(( avail_kb / 1048576 ))
    mount_point=$(df --output=target "$target_dir" 2>/dev/null | tail -1 | tr -d ' ') || mount_point="?"
    if [[ $avail_gb -lt $required_gb ]]; then
        warn "LOW DISK SPACE on ${mount_point}: ${avail_gb} GB available"
    else
        log "Disk space OK: ${avail_gb} GB available on ${mount_point}"
    fi
}

# ==============================================================================
# INTERVAL LIST PREPARATION
# ==============================================================================
prepare_interval_lists() {
    local scratch="${OUTPUT_DIR}/tmp/intervals"
    mkdir -p "$scratch"
    TARGET_INTERVAL_LIST="${scratch}/target.interval_list"
    BAIT_INTERVAL_LIST="${scratch}/bait.interval_list"

    if [[ -f "$TARGET_INTERVAL_LIST" && -f "$BAIT_INTERVAL_LIST" && "$FORCE" != true ]]; then
        log "Interval lists already present, skipping"; return
    fi

    activate_tools picard
    log "Converting BED -> Picard interval lists..."
    local -A BEDS=(  [target]="$TARGET_BED"           [bait]="$BAIT_BED" )
    local -A ILISTS=([target]="$TARGET_INTERVAL_LIST" [bait]="$BAIT_INTERVAL_LIST" )
    for key in target bait; do
        local bed="${BEDS[$key]}" ilist="${ILISTS[$key]}" clean_bed="${scratch}/${key}_clean.bed"
        tr -d '\r' < "$bed" \
            | grep -v -E '^[[:space:]]*(browser|track)[[:space:]]' \
            | grep -v '^[[:space:]]*$' \
            > "$clean_bed"
        run_tool "BedToIntervalList (${key})" \
            java -Xmx4g -jar "${EBROOTPICARD}/picard.jar" BedToIntervalList \
                I="$clean_bed" O="$ilist" SD="$REFERENCE_DICT"
        check_output "$ilist" "interval list (${key})"
        log "  ${key}: ${ilist}"
    done
}

# ==============================================================================
# FASTQ DISCOVERY
# ==============================================================================
R1_FILES=()
R2_FILES=()

# v2.0.15 -- does this sample still have to READ its raw FASTQs?   raw_fastq_need SAMPLE
# Pure function: it only sets two globals, nothing is logged, created or cleared.
#   _RAW_NEED_WHY     ""  = the raw FASTQs are not needed; otherwise the reason, in words
#   _RAW_NEED_REDO01  true = step 01 is marked done but its product (the merged FASTQs that steps
#                     02/03 read) is gone, so step 01 has to be redone
# The raw FASTQs are read in exactly three places: step 01 (symlink / concatenate the lanes); the
# merged FASTQs made there, which steps 02 and 03 read (for ONE lane the merged file is a symlink to
# the raw file, so it dangles when the raw file was moved); and step 06 (--umi-mode auto reads the
# first raw R1). Nothing after step 06 touches them. v2.0.14 looked them up always, so a finished
# run could not be extended (e.g. with --vcr) once the FASTQs were moved or deleted.
_RAW_NEED_WHY=""
_RAW_NEED_REDO01=false
raw_fastq_need() {
    local s="$1" m1 m2
    m1="${OUTPUT_DIR}/tmp/${s}/${s}_R1.fastq.gz"     # the same paths as MERGED_R1 / MERGED_R2 in process_sample()
    m2="${OUTPUT_DIR}/tmp/${s}/${s}_R2.fastq.gz"
    _RAW_NEED_WHY=""
    _RAW_NEED_REDO01=false
    if ! ckpt_done "$s" "01_merge_fastqs"; then
        _RAW_NEED_WHY="step 01 (merge the FASTQ lanes) has to run"
        return 0
    fi
    # step 03 (cutadapt) reads the merged FASTQs. Step 02 (FastQC raw) does too, but it is QC only:
    # when only step 02 is open and the merged FASTQs are gone, process_sample() skips it with a
    # warning (non-fatal) instead of asking for the raw FASTQs.
    if ! ckpt_done "$s" "03_cutadapt" && { [[ ! -s "$m1" ]] || [[ ! -s "$m2" ]]; }; then
        _RAW_NEED_WHY="step 03 (cutadapt) still has to run and the merged FASTQs it reads are gone (a symlink to a moved FASTQ?), so step 01 has to be redone"
        _RAW_NEED_REDO01=true
        return 0
    fi
    if [[ "$UMI_MODE" == "auto" ]] && ! ckpt_done "$s" "06_copy_umi"; then
        _RAW_NEED_WHY="step 06 has to run and --umi-mode auto reads the first raw R1 FASTQ to detect the UMI format"
    fi
    return 0
}

#   find_fastqs SAMPLE [WHY]    WHY (from raw_fastq_need) only makes the error message more helpful
find_fastqs() {
    local sample="$1" why="${2:-}"
    mapfile -t R1_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" 2>/dev/null \
        | grep -F "_${sample}_" | grep -E '_R1\.fastq\.gz$' | sort
    )
    mapfile -t R2_FILES < <(
        find "$INPUT_DIR" -maxdepth 1 -type f -name "*.fastq.gz" 2>/dev/null \
        | grep -F "_${sample}_" | grep -E '_R2\.fastq\.gz$' | sort
    )
    if [[ ${#R1_FILES[@]} -eq 0 ]]; then
        error "[${sample}] No R1 FASTQ found matching *_${sample}_*_R1.fastq.gz in ${INPUT_DIR}"
        [[ -n "$why" ]] && error "[${sample}]   The raw FASTQs are needed because: ${why}."
        error "[${sample}]   Put the FASTQs back (or point --input-dir at them) and re-run the same command."
        if [[ "$FORCE" == true ]]; then
            error "[${sample}]   --force redoes every step, step 01 included. To only add a step to a finished run, leave out --force:"
            error "[${sample}]   the raw FASTQs are then not needed any more."
        else
            error "[${sample}]   They are read only by step 01 and, with --umi-mode auto, by step 06. Every finished step is skipped"
            error "[${sample}]   through ${CHECKPOINT_BASE}/${sample}/*.done, so nothing is recomputed."
        fi
        [[ "$UMI_MODE" == "auto" && "$why" == "step 06 "* ]] \
            && error "[${sample}]   If step 06 is the only reason: --umi-mode header (or inline) skips the auto-detect and needs no FASTQ."
        die "[${sample}] Raw FASTQs not found"
    fi
    [[ ${#R1_FILES[@]} -eq ${#R2_FILES[@]} ]] \
        || die "[${sample}] R1/R2 count mismatch: ${#R1_FILES[@]} vs ${#R2_FILES[@]}"
    log "[${sample}] Found ${#R1_FILES[@]} lane(s):"
    for i in "${!R1_FILES[@]}"; do
        log "  R1: $(basename "${R1_FILES[$i]}")"
        log "  R2: $(basename "${R2_FILES[$i]}")"
    done
}

# ==============================================================================
# UMI MODE DETECTION
# Inspects the first read name of the sample's first R1 FASTQ to determine
# whether the UMI has been extracted to the read name header (by fastp etc.)
# or is still physically inline in the read sequence.
#
# Header UMI (CopyUmiFromReadName):
#   Read name ends with a colon-delimited field that contains only ACGTN
#   characters plus a '+' or '-' separator, e.g.:  ....:GNATA+CGAAT
#
# Inline UMI (ExtractUmisFromBam):
#   Last colon-delimited field is numeric (standard Illumina y-coord) and
#   no UMI is embedded in the name, e.g.:  ...:1101:10004:11992
#
# Returns (via stdout): "header" or "inline"
# ==============================================================================
# Global set by detect_umi_mode_for_sample(); read by step 06.
# Using a global avoids command substitution $() which would capture
# log() stdout and corrupt the returned mode string.
_DETECTED_UMI_MODE=""

detect_umi_mode_for_sample() {
    local sample="$1"
    # Diagnostic helper: writes to logfile only (no stdout).
    # "local function()" is invalid bash; nested functions are global-scoped.
    _dlog() { printf "[%s INFO ]  %s\n" "$(date '+%H:%M:%S')" "$*" \
                  >> "${LOGFILE:-/dev/null}"; }

    # R1_FILES is populated by find_fastqs() at the top of process_sample() whenever this function
    # will run: raw_fastq_need() asks for the raw FASTQs if --umi-mode is auto and step 06 is not
    # done (v2.0.15; v2.0.14 called find_fastqs() unconditionally).
    local r1="${R1_FILES[0]:-}"
    if [[ ! -f "$r1" ]]; then
        warn "[${sample}] UMI auto-detect: no R1 FASTQ in R1_FILES, defaulting to header"
        _DETECTED_UMI_MODE="header"; return
    fi

    # Read the first read name from the FASTQ.
    # SIGPIPE guard: "zcat | head -1" causes zcat to exit with SIGPIPE (141)
    # when head closes the pipe after reading one line. Under set -euo pipefail
    # this kills the subshell silently. We disable pipefail for this one
    # pipeline only and re-enable it immediately after.
    local first_name
    set +o pipefail
    first_name=$(zcat "$r1" 2>/dev/null | head -1 | sed 's/^@//' | awk '{print $1}') || true
    set -o pipefail

    if [[ -z "$first_name" ]]; then
        warn "[${sample}] UMI auto-detect: could not read first read name, defaulting to header"
        _DETECTED_UMI_MODE="header"; return
    fi

    # Extract the last colon-delimited field of the read name
    local last_field
    last_field=$(printf '%s' "$first_name" | awk -F: '{print $NF}')

    # UMI pattern: only ACGTN chars with exactly one + separator
    # (e.g. "GNATA+CGAAT" from fastp). Pure numeric = Illumina y-coordinate.
    if printf '%s' "$last_field" | grep -qE '^[ACGTNacgtn]{2,15}[+][ACGTNacgtn]{2,15}$'; then
        _dlog "[${sample}] UMI auto-detect: UMI in read name ('${last_field}') -> header mode"
        _DETECTED_UMI_MODE="header"
    else
        _dlog "[${sample}] UMI auto-detect: no UMI in read name ('${last_field}') -> inline mode"
        _DETECTED_UMI_MODE="inline"
    fi
}

# ==============================================================================
# PIPELINE FLOWCHART GENERATOR
# Writes pipeline_flowchart.md  (Mermaid source + step/MultiQC tables)
#        pipeline_flowchart.html (self-contained; open in browser to render)
#
# Node labels use <br/> for line breaks (htmlLabels:true renders these).
# HTML passes diagram source as a JS string to mermaid.render() -- NOT as
# <pre class="mermaid"> -- so the browser does not pre-process <br/> tags.
# ==============================================================================
generate_flowchart() {
    local md_out="${OUTPUT_DIR}/pipeline_flowchart.md"
    local html_out="${OUTPUT_DIR}/pipeline_flowchart.html"
    log "Generating pipeline flowchart: ${md_out}"
    log "                               ${html_out}"

    local aln_v sam_v fqc_v cut_v pic_v fgb_v gat_v
    aln_v="${ALIGNER} ${ALIGNER_VERSION}"
    local vcr_mask=2304 vcr_q=""
    [[ "$VCR_DROP" == "supplementary" ]] && vcr_mask=2048
    [[ "$VCR_DROP" == "secondary"     ]] && vcr_mask=256
    [[ "$VCR_MIN_MAPQ" -gt 0 ]] && vcr_q=" -q ${VCR_MIN_MAPQ}"
    # v2.0.15: vcr_q also carries the proper-pair gate, so the node and both tables show it
    if [[ "$VCR_PROPER_PAIR" == true ]]; then vcr_q+=" + $(_pp_gate_words)"; fi
    sam_v=$(echo "$MOD_SAMTOOLS" | sed 's|.*/||;s/-.*//')
    fqc_v=$(echo "$MOD_FASTQC"   | sed 's|.*/||;s/-.*//')
    cut_v=$(echo "$MOD_CUTADAPT" | sed 's|.*/||;s/-.*//')
    pic_v=$(echo "$MOD_PICARD"   | sed 's|.*/||;s/-.*//')
    fgb_v=$(echo "$MOD_FGBIO"    | sed 's|.*/||;s/-.*//')
    gat_v=$(echo "$MOD_GATK"     | sed 's|.*/||;s/-.*//')

    local mode_label
    [[ "$PIPELINE_MODE" == "consensus" ]] \
        && mode_label="consensus (fgbio duplex)" \
        || mode_label="dedup (UMI-tolerant: fgbio GroupReadsByUmi + picard MarkDuplicates)"
    [[ "$PIPELINE_MODE" == "dedup" && "$GROUP_EDITS" -eq 0 ]] \
        && mode_label="dedup (picard MarkDuplicates, exact UMI)" || true

    # v2.0.14: text of the step-13D node / table row (depends on --umi-edits, --dedup-strands)
    local _dup_flag=true; [[ "$DEDUP_STRANDS" == "keep" ]] && _dup_flag=false
    local _s13d_txt _s13d_title _s13d_files_html _s13d_files_md _s13d_tools_md
    if (( GROUP_EDITS > 0 )); then
        # v2.0.15: stage 0 keeps mapped pairs and, by default, only properly paired ones
        local _s13d_gate="samtools ${sam_v} view -F 12: mapped pairs only"
        if [[ "$DEDUP_PROPER_PAIR" == true ]]; then _s13d_gate="samtools ${sam_v} view -F 12 -f 2: $(_pp_gate_words)"; fi
        _s13d_title="13D UMI-tolerant duplicate marking"
        _s13d_txt="${_s13d_gate}<br/>fgbio ${fgb_v} GroupReadsByUmi (paired, max ${GROUP_EDITS} edit(s), min-map-q 0; primary alignments only)<br/>RX canonicalisation (awk; OX = UMI as sequenced) + samtools ${sam_v} sort<br/>picard ${pic_v} MarkDuplicates<br/>BARCODE_TAG=RX DUPLEX_UMI=${_dup_flag} REMOVE_DUPLICATES=true"
        _s13d_files_html="<code>{SAMPLE}.dedup.bam</code> FINAL (tags MI, RX, OX)<br/><code>*_dedup.markdup_metrics.txt</code><br/><code>*_grouped.family_size_histogram.txt</code>, <code>*_dedup_umi_mqc.tsv</code>"
        _s13d_files_md='`{SAMPLE}.dedup.bam` FINAL (tags MI, RX, OX), `*_dedup.markdup_metrics.txt`, `*_grouped.family_size_histogram.txt`, `*_dedup_umi_mqc.tsv`'
        _s13d_tools_md="fgbio ${fgb_v} (GroupReadsByUmi, --umi-edits ${GROUP_EDITS}) + picard ${pic_v} (MarkDuplicates, DUPLEX_UMI=${_dup_flag})"
    else
        _s13d_title="13D duplicate marking (exact UMI, --umi-edits 0)"
        _s13d_txt="picard ${pic_v} MarkDuplicates (exact UMI, --umi-edits 0)<br/>BARCODE_TAG=RX DUPLEX_UMI=${_dup_flag}<br/>REMOVE_DUPLICATES=true"
        _s13d_files_html="<code>{SAMPLE}.dedup.bam</code> FINAL<br/><code>*_dedup.markdup_metrics.txt</code>"
        _s13d_files_md='`{SAMPLE}.dedup.bam` FINAL, `*_dedup.markdup_metrics.txt`'
        _s13d_tools_md="picard ${pic_v} (MarkDuplicates, DUPLEX_UMI=${_dup_flag})"
    fi

    # v2.0.16: step 13E (dedup mode, only when the sweep is on) sits between 13D and everything that reads
    # the final BAM; _dedup_last is the node that produces the final dedup BAM.
    local _dedup_last="S13D" _s13e_node_txt="" _s13e_files_html="" _s13e_files_md="" _s13e_tools_md="" _s13e_mode_label="off"
    local _e13_txt
    if [[ "$PIPELINE_MODE" == "dedup" ]] && _endsweep_on; then
        _dedup_last="S13E"
        _e13_txt="same UMI pair + both unclipped 5-prime ends within ${END_TOLERANCE} bp = one molecule (strands ${DEDUP_STRANDS})"
        _s13e_mode_label="ON, T = ${END_TOLERANCE} bp"
        _s13e_node_txt="awk scan of read 1 + sort + single-linkage clustering<br/>${_e13_txt}<br/>best template kept, copies removed with both mates<br/>un-swept BAM kept in tmp until --cleanup-intermediate"
        _s13e_files_html="<code>{SAMPLE}.dedup.bam</code> FINAL (swept)<br/><code>*_endsweep_mqc.tsv</code>, <code>*_endsweep_merged_molecules.tsv.gz</code>"
        _s13e_files_md='`{SAMPLE}.dedup.bam` FINAL (swept), `*_endsweep_mqc.tsv`, `*_endsweep_merged_molecules.tsv.gz`'
        _s13e_tools_md="samtools ${sam_v} view + awk + sort: ${_e13_txt}"
    fi

    # Build Mermaid source into $mmd. <br/> = multi-line label separator.
    local mmd
    mmd='flowchart TD
    classDef fg   fill:#2d7dd2,color:#fff,stroke:#1a5fa8,stroke-width:2px
    classDef bg   fill:#e07000,color:#fff,stroke:#a05000,stroke-width:2px
    classDef opt  fill:#4a8c0f,color:#fff,stroke:#366008,stroke-width:2px
    classDef io   fill:#f0f0ed,stroke:#888,color:#333,stroke-width:1px

    IN(["INPUT<br/>{SAMPLE}_*_R1/R2.fastq.gz"]):::io

    S01["01 Merge FASTQ lanes [FG]<br/>cat / ln -s<br/>merged_R1/R2.fastq.gz"]:::fg
    S02["02 FastQC raw [BG]<br/>FastQC '"${fqc_v}"'<br/>*_fastqc.html/zip"]:::bg
    S03["03 Cutadapt [FG]<br/>cutadapt '"${cut_v}"'<br/>trimmed_R1/R2.fastq.gz<br/>*.cutadapt.json"]:::fg
    S04["04 FastQC trimmed [BG]<br/>FastQC '"${fqc_v}"'<br/>trimmed_*_fastqc.html/zip"]:::bg
    S05["05 FastqToSam [FG]<br/>picard '"${pic_v}"'<br/>unaligned.bam"]:::fg
    S06["06 UMI extraction [FG]<br/>fgbio '"${fgb_v}"'<br/>auto: header→CopyUmiFromReadName<br/>or inline→ExtractUmisFromBam<br/>unaligned_umi.bam"]:::fg
    S07["07 SamToFastq [FG]<br/>picard '"${pic_v}"'<br/>align_R1/R2.fastq.gz"]:::fg
    S08["08 '"${ALIGNER}"' mem + samtools sort [FG]<br/>'"${aln_v}"' + samtools '"${sam_v}"'<br/>aligned.bam"]:::fg
    S08b["08b samtools stats [BG]<br/>samtools '"${sam_v}"'<br/>{S}.samtools_stats.txt"]:::bg
    S09["09 MergeBamAlignment [FG]<br/>picard '"${pic_v}"'<br/>merged.bam"]:::fg'

    [[ "$DO_BQSR" == true ]] && mmd+="
    S10[\"10 GATK BQSR [OPT]<br/>GATK ${gat_v}<br/>recalibrated.bam\"]:::opt"

    mmd+="
    S11[\"11 CollectHsMetrics pre [BG]<br/>picard ${pic_v}<br/>{S}_pre.hs_metrics.txt\"]:::bg
    S12[\"12 AlignmentSummary + InsertSize [BG]<br/>picard ${pic_v}<br/>{S}.alignment_summary_metrics.txt\"]:::bg"

    [[ "$DO_ERROR_RATE" == true ]] && mmd+="
    S12b[\"12b ErrorRateByReadPosition pre [BG]<br/>fgbio ${fgb_v}<br/>{S}_pre.error_rate_by_read_position.txt\"]:::bg"

    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        mmd+="
    S13[\"13 GroupReadsByUmi [FG]<br/>fgbio ${fgb_v}<br/>grouped.bam<br/>{S}_grouped.family_size_histogram.txt\"]:::fg
    S14[\"14 CallDuplexConsensusReads [FG]<br/>fgbio ${fgb_v}<br/>consensus_unaligned.bam\"]:::fg
    S15[\"15 SamToFastq consensus [FG]<br/>picard ${pic_v}<br/>consensus_R1/R2.fastq.gz\"]:::fg
    S16[\"16 ${ALIGNER} mem consensus [FG]<br/>${aln_v} + samtools ${sam_v}<br/>consensus_aligned.bam\"]:::fg
    S17[\"17 MergeBamAlignment consensus [FG]<br/>picard ${pic_v}<br/>consensus_merged.bam\"]:::fg
    S18[\"18 AddOrReplaceReadGroups [FG]<br/>picard ${pic_v}<br/>{SAMPLE}.consensus.bam FINAL\"]:::fg"
    else
        mmd+="
    S13D[\"${_s13d_title} [FG]<br/>${_s13d_txt}<br/>{SAMPLE}.dedup.bam FINAL\"]:::fg"
        [[ "$_dedup_last" == "S13E" ]] && mmd+="
    S13E[\"13E End-tolerant duplicate sweep [FG]<br/>${_s13e_node_txt}<br/>{SAMPLE}.dedup.bam FINAL\"]:::fg"
    fi

    mmd+="
    S19[\"19 CollectHsMetrics post [BG]<br/>picard ${pic_v}<br/>{S}_post.hs_metrics.txt\"]:::bg
    S20[\"20 flagstat + idxstats [BG]<br/>samtools ${sam_v}<br/>{S}_final.flagstat.txt / idxstats.txt\"]:::bg
    S22[\"22a/b/c metrics on FINAL BAM [BG]<br/>picard ${pic_v} AlignmentSummary + InsertSize<br/>samtools ${sam_v} stats<br/>{S}_final.*\"]:::bg
    S24[\"24 Final-BAM diagnostics [FG]<br/>samtools ${sam_v} view + awk, read only<br/>MAPQ classes, share of templates with a 5-prime clip<br/>{S}_bam_diag_mqc.tsv, {S}_bam_mapq_mqc.tsv\"]:::fg"

    [[ "$DO_ERROR_RATE" == true ]] && mmd+="
    S21[\"21 ErrorRateByReadPosition post [BG]<br/>fgbio ${fgb_v}<br/>{S}_post.error_rate_by_read_position.txt\"]:::bg"

    mmd+="
    OUT([\"FINAL BAM + MultiQC report\"]):::io

    IN --> S01
    S01 --> S02 & S03
    S02 -.-> S03
    S03 --> S04 & S05
    S04 -.-> S05
    S05 --> S06 --> S07 --> S08
    S08 --> S08b & S09
    S08b -.-> S09"

    if [[ "$DO_BQSR" == true ]]; then
        mmd+="
    S09 --> S10"
        if [[ "$DO_ERROR_RATE" == true ]]; then
            mmd+="
    S10 --> S11 & S12 & S12b"
        else
            mmd+="
    S10 --> S11 & S12"
        fi
    else
        if [[ "$DO_ERROR_RATE" == true ]]; then
            mmd+="
    S09 --> S11 & S12 & S12b"
        else
            mmd+="
    S09 --> S11 & S12"
        fi
    fi

    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        if [[ "$DO_ERROR_RATE" == true ]]; then
            mmd+="
    S11 & S12 & S12b -.-> S13"
        else
            mmd+="
    S11 & S12 -.-> S13"
        fi
        mmd+="
    S13 --> S14 --> S15 --> S16 --> S17 --> S18"
        if [[ "$DO_ERROR_RATE" == true ]]; then
            mmd+="
    S18 --> S19 & S20 & S21"
        else
            mmd+="
    S18 --> S19 & S20"
        fi
    else
        [[ "$_dedup_last" == "S13E" ]] && mmd+="
    S13D --> S13E"
        if [[ "$DO_ERROR_RATE" == true ]]; then
            mmd+="
    S11 & S12 & S12b -.-> S13D
    ${_dedup_last} --> S19 & S20 & S21"
        else
            mmd+="
    S11 & S12 -.-> S13D
    ${_dedup_last} --> S19 & S20"
        fi
    fi

    mmd+="
    S19 & S20 -.-> OUT"
    [[ "$DO_ERROR_RATE" == true ]] && mmd+="
    S21 -.-> OUT"
    local _final_node="S18"
    [[ "$PIPELINE_MODE" == "dedup" ]] && _final_node="${_dedup_last}"
    mmd+="
    ${_final_node} --> S22 & S24
    S22 -.-> OUT
    S24 -.-> OUT"
    if [[ "$DO_VCR" == true ]]; then
        mmd+="
    S23[\"23 VCR BAM [OPT]<br/>samtools ${sam_v} view -F ${vcr_mask}${vcr_q}<br/>{SAMPLE}.${PIPELINE_MODE}.vcr.bam<br/>+ {S}_vcr flagstat / stats / HsMetrics<br/>keep full BAM: $( [[ "$VCR_ONLY" == true ]] && echo no || echo yes )\"]:::opt
    S19 & S20 & S22 & S24 -.-> S23
    S23 -.-> OUT"
    fi

    # Build HTML step rows
    local step_rows=""
    step_rows+="<tr><td>01</td><td>cat/ln-s</td><td>shared</td><td><code>merged_R1/R2.fastq.gz</code></td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>02</td><td>FastQC ${fqc_v}</td><td>shared</td><td><code>*_fastqc.html/zip</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>03</td><td>cutadapt ${cut_v}</td><td>shared</td><td><code>trimmed_R1/R2.fastq.gz</code>, <code>*.cutadapt.json</code></td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>04</td><td>FastQC ${fqc_v}</td><td>shared</td><td><code>trimmed_*_fastqc.html/zip</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>05</td><td>picard ${pic_v} FastqToSam</td><td>shared</td><td><code>unaligned.bam</code></td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>06</td><td>fgbio ${fgb_v}<br/>auto: CopyUmiFromReadName (header)<br/>or ExtractUmisFromBam (inline)</td><td>shared</td><td><code>unaligned_umi.bam</code><br/>RX, ZA, ZB tags set</td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>07</td><td>picard ${pic_v} SamToFastq</td><td>shared</td><td><code>align_R1/R2.fastq.gz</code></td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>08</td><td>${aln_v} + samtools ${sam_v}</td><td>shared</td><td><code>aligned.bam</code></td><td class='fg-cell'>fg</td></tr>"
    step_rows+="<tr><td>08b</td><td>samtools ${sam_v} stats</td><td>shared</td><td><code>*.samtools_stats.txt</code></td><td class='bg-cell'>bg w/09</td></tr>"
    step_rows+="<tr><td>09</td><td>picard ${pic_v} MergeBamAlignment</td><td>shared</td><td><code>merged.bam</code></td><td class='fg-cell'>fg</td></tr>"
    [[ "$DO_BQSR" == true ]] && \
        step_rows+="<tr><td>10</td><td>GATK ${gat_v} BQSR</td><td>shared (opt)</td><td><code>recalibrated.bam</code></td><td class='opt-cell'>opt fg</td></tr>"
    step_rows+="<tr><td>11</td><td>picard ${pic_v} CollectHsMetrics</td><td>shared</td><td><code>*_pre.hs_metrics.txt</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>12</td><td>picard ${pic_v} AlignmentSummary+InsertSize</td><td>shared</td><td><code>*.alignment_summary_metrics.txt</code></td><td class='bg-cell'>bg</td></tr>"
    [[ "$DO_ERROR_RATE" == true ]] && \
        step_rows+="<tr><td>12b</td><td>fgbio ${fgb_v} ErrorRateByReadPosition</td><td>shared (opt)</td><td><code>*_pre.error_rate_by_read_position.txt</code></td><td class='bg-cell'>bg</td></tr>"
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        step_rows+="<tr><td>13</td><td>fgbio ${fgb_v} GroupReadsByUmi</td><td>consensus</td><td><code>grouped.bam</code>, <code>*_grouped.family_size_histogram.txt</code></td><td class='fg-cell'>fg</td></tr>"
        step_rows+="<tr><td>14</td><td>fgbio ${fgb_v} CallDuplexConsensusReads</td><td>consensus</td><td><code>consensus_unaligned.bam</code></td><td class='fg-cell'>fg</td></tr>"
        step_rows+="<tr><td>15</td><td>picard ${pic_v} SamToFastq</td><td>consensus</td><td><code>consensus_R1/R2.fastq.gz</code></td><td class='fg-cell'>fg</td></tr>"
        step_rows+="<tr><td>16</td><td>${aln_v} + samtools ${sam_v}</td><td>consensus</td><td><code>consensus_aligned.bam</code></td><td class='fg-cell'>fg</td></tr>"
        step_rows+="<tr><td>17</td><td>picard ${pic_v} MergeBamAlignment</td><td>consensus</td><td><code>consensus_merged.bam</code></td><td class='fg-cell'>fg</td></tr>"
        step_rows+="<tr><td>18</td><td>picard ${pic_v} AddOrReplaceReadGroups</td><td>consensus</td><td><code>{SAMPLE}.consensus.bam</code> FINAL</td><td class='fg-cell'>fg</td></tr>"
    else
        step_rows+="<tr><td>13D</td><td>${_s13d_txt}</td><td>dedup</td><td>${_s13d_files_html}</td><td class='fg-cell'>fg</td></tr>"
        [[ "$_dedup_last" == "S13E" ]] && \
            step_rows+="<tr><td>13E</td><td>${_s13e_node_txt}</td><td>dedup</td><td>${_s13e_files_html}</td><td class='fg-cell'>fg</td></tr>"
    fi
    step_rows+="<tr><td>19</td><td>picard ${pic_v} CollectHsMetrics</td><td>shared</td><td><code>*_post.hs_metrics.txt</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>20</td><td>samtools ${sam_v} flagstat/idxstats</td><td>shared</td><td><code>*_final.flagstat.txt</code>, <code>*_final.idxstats.txt</code></td><td class='bg-cell'>bg</td></tr>"
    [[ "$DO_ERROR_RATE" == true ]] && \
        step_rows+="<tr><td>21</td><td>fgbio ${fgb_v} ErrorRateByReadPosition</td><td>shared (opt)</td><td><code>*_post.error_rate_by_read_position.txt</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>22a</td><td>picard ${pic_v} CollectAlignmentSummaryMetrics</td><td>shared</td><td><code>*_final.alignment_summary_metrics.txt</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>22b</td><td>picard ${pic_v} CollectInsertSizeMetrics</td><td>shared</td><td><code>*_final.insert_size_metrics.txt</code>, <code>*_final.insert_size_histogram.pdf</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>22c</td><td>samtools ${sam_v} stats</td><td>shared</td><td><code>*_final.samtools_stats.txt</code></td><td class='bg-cell'>bg</td></tr>"
    step_rows+="<tr><td>24</td><td>samtools ${sam_v} view + awk (read only): MAPQ classes, share of templates with a 5-prime clip</td><td>shared</td><td><code>*_bam_diag_mqc.tsv</code>, <code>*_bam_mapq_mqc.tsv</code></td><td class='fg-cell'>fg</td></tr>"
    [[ "$DO_VCR" == true ]] && \
        step_rows+="<tr><td>23</td><td>samtools ${sam_v} view -F ${vcr_mask}${vcr_q}<br/>(drop=${VCR_DROP}, min MAPQ=${VCR_MIN_MAPQ})<br/>+ flagstat, stats, picard ${pic_v} HsMetrics</td><td>shared (opt)</td><td><code>{SAMPLE}.${PIPELINE_MODE}.vcr.bam</code><br/><code>*_vcr.flagstat.txt</code>, <code>*_vcr.samtools_stats.txt</code>, <code>*_vcr.hs_metrics.txt</code>, <code>*_vcr_filter_mqc.tsv</code></td><td class='opt-cell'>opt fg + bg</td></tr>"

    # Write .md
    {
        cat <<MDHEADER
# Pipeline Flowchart — v${SCRIPT_VERSION}

| Parameter | Value |
|-----------|-------|
| Version | ${SCRIPT_VERSION} |
| Author | ${SCRIPT_AUTHOR} |
| Generated | $(date '+%Y-%m-%dT%H:%M:%S') |
| Command | \`${_PIPELINE_CMD}\` |
| Mode | ${mode_label} |
| Aligner | ${ALIGNER} ${ALIGNER_VERSION} (${ALIGNER_REASON}) |
| VCR BAM (step 23) | ${DO_VCR} (drop=${VCR_DROP}, min MAPQ=${VCR_MIN_MAPQ}, keep full BAM: $( [[ "$VCR_ONLY" == true ]] && echo no || echo yes )) |
| End-tolerant sweep (step 13E) | ${_s13e_mode_label} |
| BQSR | ${DO_BQSR} |
| ErrorRateByReadPosition | ${DO_ERROR_RATE} |
| Background QC | ${DO_BG_QC} |
| Parallel samples | ${PARALLEL_SAMPLES} |
| Threads (total) | ${THREADS} |
| Java heap | ${JAVA_MEM} |
| Reference | ${REFERENCE} |
| Target BED | ${TARGET_BED} |

> **Legend:** Blue = foreground · Orange = background · Green = optional  
> Dashed arrows (\`-..->\`): background job completes before downstream node starts.  
> \`{S}\` = sample ID prefix. For a rendered view open \`pipeline_flowchart.html\` in a browser.

\`\`\`mermaid
MDHEADER
        printf '%s\n' "$mmd"
        printf '```\n\n'

        echo "## Step summary"
        echo ""
        echo "| Step | Tool | Mode | Output files | fg/bg |"
        echo "|------|------|------|--------------|-------|"
        echo "| 01 Merge FASTQ | cat/ln-s | shared | \`merged_R1/R2.fastq.gz\` | fg |"
        echo "| 02 FastQC raw | FastQC ${fqc_v} | shared | \`*_fastqc.html/zip\` | bg |"
        echo "| 03 Cutadapt | cutadapt ${cut_v} | shared | \`trimmed_R1/R2.fastq.gz\`, \`*.cutadapt.json\` | fg |"
        echo "| 04 FastQC trimmed | FastQC ${fqc_v} | shared | \`trimmed_*_fastqc.html/zip\` | bg |"
        echo "| 05 FastqToSam | picard ${pic_v} | shared | \`unaligned.bam\` | fg |"
        echo "| 06 UMI extraction (auto-detect) | fgbio ${fgb_v} CopyUmiFromReadName OR ExtractUmisFromBam | shared | \`unaligned_umi.bam\` (RX/ZA/ZB set) | fg |"
        echo "| 07 SamToFastq | picard ${pic_v} | shared | \`align_R1/R2.fastq.gz\` | fg |"
        echo "| 08 ${ALIGNER} mem + sort | ${aln_v}, samtools ${sam_v} | shared | \`aligned.bam\` | fg |"
        echo "| **08b samtools stats** | samtools ${sam_v} | shared | \`*.samtools_stats.txt\` | **bg w/09** |"
        echo "| 09 MergeBamAlignment | picard ${pic_v} | shared | \`merged.bam\` | fg |"
        [[ "$DO_BQSR" == true ]] && \
            echo "| **10 GATK BQSR** | GATK ${gat_v} | shared (opt) | \`recalibrated.bam\` | fg |"
        echo "| 11 CollectHsMetrics pre | picard ${pic_v} | shared | \`*_pre.hs_metrics.txt\` | bg |"
        echo "| 12 AlignmentSummary+InsertSize | picard ${pic_v} | shared | \`*.alignment_summary_metrics.txt\`, \`*.insert_size_metrics.txt\` | bg |"
        [[ "$DO_ERROR_RATE" == true ]] && \
            echo "| **12b ErrorRateByReadPosition pre** | fgbio ${fgb_v} | shared (opt) | \`*_pre.error_rate_by_read_position.txt\` | bg |"
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            echo "| 13 GroupReadsByUmi | fgbio ${fgb_v} | consensus | \`grouped.bam\`, \`*_grouped.family_size_histogram.txt\` | fg |"
            echo "| 14 CallDuplexConsensusReads | fgbio ${fgb_v} | consensus | \`consensus_unaligned.bam\` | fg |"
            echo "| 15 SamToFastq (consensus) | picard ${pic_v} | consensus | \`consensus_R1/R2.fastq.gz\` | fg |"
            echo "| 16 ${ALIGNER} mem (consensus) | ${aln_v}, samtools ${sam_v} | consensus | \`consensus_aligned.bam\` | fg |"
            echo "| 17 MergeBamAlignment (consensus) | picard ${pic_v} | consensus | \`consensus_merged.bam\` | fg |"
            echo "| 18 AddOrReplaceReadGroups | picard ${pic_v} | consensus | \`{SAMPLE}.consensus.bam\` FINAL | fg |"
        else
            echo "| **${_s13d_title}** | ${_s13d_tools_md} | dedup | ${_s13d_files_md} | fg |"
            [[ "$_dedup_last" == "S13E" ]] && \
                echo "| **13E End-tolerant duplicate sweep** | ${_s13e_tools_md} | dedup | ${_s13e_files_md} | fg |"
        fi
        echo "| 19 CollectHsMetrics post | picard ${pic_v} | shared | \`*_post.hs_metrics.txt\` | bg |"
        echo "| 20 flagstat + idxstats | samtools ${sam_v} | shared | \`*_final.flagstat.txt\`, \`*_final.idxstats.txt\` | bg |"
        [[ "$DO_ERROR_RATE" == true ]] && \
            echo "| **21 ErrorRateByReadPosition post** | fgbio ${fgb_v} | shared (opt) | \`*_post.error_rate_by_read_position.txt\` | bg |"
        echo "| 22a-c AlignmentSummary / InsertSize / stats (final) | picard ${pic_v}, samtools ${sam_v} | shared | \`*_final.alignment_summary_metrics.txt\`, \`*_final.insert_size_metrics.txt\`, \`*_final.samtools_stats.txt\` | bg |"
        echo "| 24 Final-BAM diagnostics | samtools ${sam_v} view + awk (read only) | shared | \`*_bam_diag_mqc.tsv\`, \`*_bam_mapq_mqc.tsv\` | fg |"
        [[ "$DO_VCR" == true ]] && \
            echo "| **23 VCR BAM** | samtools ${sam_v} view -F ${vcr_mask}${vcr_q} (drop=${VCR_DROP}, min MAPQ=${VCR_MIN_MAPQ}) | shared (opt) | \`{SAMPLE}.${PIPELINE_MODE}.vcr.bam\`, \`*_vcr.flagstat.txt\`, \`*_vcr.samtools_stats.txt\`, \`*_vcr.hs_metrics.txt\`, \`*_vcr_filter_mqc.tsv\` | opt fg+bg |"

        echo ""
        echo "## MultiQC sections"
        echo ""
        echo "| MultiQC section | Source files |"
        echo "|-----------------|--------------|"
        echo "| FastQC | \`*_fastqc.{html,zip}\` |"
        echo "| Cutadapt | \`*.cutadapt.json\` |"
        echo "| samtools stats | \`*.samtools_stats.txt\` |"
        echo "| Picard HsMetrics | \`*.hs_metrics_{pre,post}.txt\` |"
        echo "| Picard AlignmentSummaryMetrics | \`*.alignment_summary_metrics.txt\` |"
        echo "| Picard InsertSizeMetrics | \`*.insert_size_metrics.txt\` |"
        [[ "$PIPELINE_MODE" == "consensus" ]] && \
            echo "| fgbio GroupByUmi family size | \`*_grouped.family_size_histogram.txt\` |"
        [[ "$PIPELINE_MODE" == "dedup" ]] && \
            echo "| Picard MarkDuplicates | \`*_dedup.markdup_metrics.txt\` |"
        [[ "$PIPELINE_MODE" == "dedup" && "$GROUP_EDITS" -gt 0 ]] && {
            echo "| fgbio GroupByUmi family size (dedup) | \`*_grouped.family_size_histogram.txt\` |"
            echo "| UMI-tolerant dedup table (custom content) | \`*_dedup_umi_mqc.tsv\` |"
        }
        [[ "$_dedup_last" == "S13E" ]] && \
            echo "| End-tolerant duplicate sweep table (custom content) | \`*_endsweep_mqc.tsv\` |"
        echo "| samtools flagstat | \`*_final.flagstat.txt\` |"
        echo "| samtools idxstats | \`*_final.idxstats.txt\` |"
        echo "| Final BAM diagnostics: table and MAPQ bar graph (custom content) | \`*_bam_diag_mqc.tsv\`, \`*_bam_mapq_mqc.tsv\` |"
        [[ "$DO_VCR" == true ]] && \
            echo "| VCR BAM QC (samtools flagstat / stats, Picard HsMetrics, VCR filter table) | \`*_vcr.flagstat.txt\`, \`*_vcr.samtools_stats.txt\`, \`*_vcr.hs_metrics.txt\`, \`*_vcr_filter_mqc.tsv\` |"
        [[ "$DO_BQSR" == true ]] && \
            echo "| GATK BQSR | \`*_bqsr_recal.table\` |"
        [[ "$DO_ERROR_RATE" == true ]] && \
            echo "| fgbio ErrorRateByReadPosition | \`*.{pre,post}.error_rate_by_read_position.txt\` |"

        echo ""
        echo "## PDF conversion"
        echo ""
        echo "1. **Browser (recommended):** Open \`pipeline_flowchart.html\` → File → Print → Save as PDF"
        echo "2. **Chromium headless:** \`chromium-browser --headless --print-to-pdf=pipeline_flowchart.pdf ${html_out}\`"
        echo "3. **pandoc** (check: \`module spider pandoc\`): \`pandoc ${html_out} -o pipeline_flowchart.pdf\`"
    } > "$md_out"

    # Write .html
    cat > "$html_out" <<HTMLEOF
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Pipeline Flowchart v${SCRIPT_VERSION}</title>
<style>
  body{font-family:Arial,Helvetica,sans-serif;margin:0;padding:24px;background:#f4f4f2;color:#333;font-size:14px}
  h1{color:#2d7dd2;margin:0 0 4px}
  h2{color:#444;margin:16px 0 8px;font-size:16px}
  .subtitle{color:#777;font-size:13px;margin:0 0 20px}
  .card{background:#fff;border-radius:8px;padding:20px;margin-bottom:20px;box-shadow:0 1px 5px rgba(0,0,0,.1)}
  table{border-collapse:collapse;width:100%}
  td,th{border:1px solid #ddd;padding:6px 10px;text-align:left;font-size:13px;vertical-align:top}
  th{background:#2d7dd2;color:#fff}
  tr:nth-child(even){background:#f8f8f8}
  .fg-cell{color:#2d7dd2;font-weight:bold}
  .bg-cell{color:#e07000;font-weight:bold}
  .opt-cell{color:#4a8c0f;font-weight:bold}
  code{background:#eee;padding:1px 4px;border-radius:3px;font-size:12px}
  .legend{display:flex;gap:20px;font-size:13px;margin-bottom:14px;flex-wrap:wrap;align-items:center}
  .dot{width:14px;height:14px;border-radius:3px;display:inline-block;vertical-align:middle;margin-right:4px}
  .fg-dot{background:#2d7dd2}.bg-dot{background:#e07000}.opt-dot{background:#4a8c0f}
  #diagram-wrap{width:100%;overflow-x:auto;min-height:200px}
  .pdf-note{background:#fffbe6;border:1px solid #ffe566;border-radius:6px;padding:12px;font-size:13px;margin-top:12px}
</style>
</head>
<body>
<h1>Pipeline Flowchart &mdash; v${SCRIPT_VERSION}</h1>
<p class="subtitle">
  <strong>Author = ${SCRIPT_AUTHOR}</strong> &nbsp;|&nbsp;
  Generated: $(date '+%Y-%m-%dT%H:%M:%S') &nbsp;|&nbsp;
  Mode: <strong>${mode_label}</strong> &nbsp;|&nbsp;
  Parallel samples: ${PARALLEL_SAMPLES} &nbsp;|&nbsp;
  Threads: ${THREADS} &nbsp;|&nbsp;
  Java heap: ${JAVA_MEM}
</p>
<p class="subtitle" style="font-size:11px;color:#999;word-break:break-all">
  <strong>Command:</strong> ${_PIPELINE_CMD}
</p>

<div class="card">
  <h2>Configuration</h2>
  <table>
    <tr><th>Parameter</th><th>Value</th></tr>
    <tr><td><strong>Script version</strong></td><td>${SCRIPT_VERSION}</td></tr>
    <tr><td><strong>Author</strong></td><td>${SCRIPT_AUTHOR}</td></tr>
    <tr><td><strong>Started</strong></td><td>${SCRIPT_START}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Paths</td></tr>
    <tr><td>Input directory</td><td>${INPUT_DIR}</td></tr>
    <tr><td>Output directory</td><td>${OUTPUT_DIR}</td></tr>
    <tr><td>Sample sheet</td><td>${SAMPLE_SHEET}</td></tr>
    <tr><td>Reference FASTA</td><td>${REFERENCE}</td></tr>
    <tr><td>Target BED</td><td>${TARGET_BED}</td></tr>
    <tr><td>Bait BED</td><td>${BAIT_BED}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Processing mode</td></tr>
    <tr><td>Pipeline mode</td><td>${mode_label}</td></tr>
    <tr><td>UMI mode</td><td>${UMI_MODE}</td></tr>
    <tr><td>Read structure (inline)</td><td>${READ_STRUCTURE}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Resources</td></tr>
    <tr><td>Parallel samples</td><td>${PARALLEL_SAMPLES}</td></tr>
    <tr><td>Threads (total)</td><td>${THREADS}</td></tr>
    <tr><td>Threads per sample</td><td>$(( THREADS / PARALLEL_SAMPLES < 1 ? 1 : THREADS / PARALLEL_SAMPLES ))</td></tr>
    <tr><td>Java heap</td><td>${JAVA_MEM}</td></tr>
    <tr><td>SLURM job ID</td><td>${SLURM_JOB_ID:-N/A}</td></tr>
    <tr><td>SLURM memory</td><td>${SLURM_MEM_PER_NODE:-N/A} MB</td></tr>
    <tr><td>SLURM CPUs</td><td>${SLURM_CPUS_PER_TASK:-N/A}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Optional analyses</td></tr>
    <tr><td>BQSR</td><td>${DO_BQSR}$(  [[ "${DO_BQSR}" == true ]] && printf " (%d VCF(s))" "${#KNOWN_SITES_LIST[@]}" )</td></tr>
    <tr><td>Error rate analysis</td><td>${DO_ERROR_RATE}$(  [[ "${DO_ERROR_RATE}" == true ]] && printf " (%d SNP VCF(s))" "${#SNP_VCF_LIST[@]}" )</td></tr>
    <tr><td>VCR BAM (step 23)</td><td>${DO_VCR}$(  [[ "${DO_VCR}" == true ]] && printf " (drop=%s, min MAPQ=%s, keep full BAM: %s)" "$VCR_DROP" "$VCR_MIN_MAPQ" "$( [[ "$VCR_ONLY" == true ]] && echo no || echo yes )" )</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Pipeline parameters</td></tr>
    <tr><td>Min reads (consensus)</td><td>${MIN_READS}</td></tr>
    <tr><td>Aligner</td><td>${ALIGNER} ${ALIGNER_VERSION} (${ALIGNER_REASON})</td></tr>
    <tr><td>Aligner -K chunk</td><td>${BWA_CHUNK}</td></tr>
    <tr><td>GROUP_MIN_MAPQ</td><td>${GROUP_MIN_MAPQ}</td></tr>
    <tr><td>GROUP_EDITS (--umi-edits)</td><td>${GROUP_EDITS}</td></tr>
    <tr><td>DEDUP_STRANDS (--dedup-strands)</td><td>${DEDUP_STRANDS}</td></tr>
    <tr><td>END_TOLERANCE (--end-tolerance, step 13E)</td><td>${END_TOLERANCE} (${_s13e_mode_label})</td></tr>
    <tr><td>CUTADAPT_QUALITY</td><td>${CUTADAPT_QUALITY}</td></tr>
    <tr><td>CUTADAPT_MIN_LENGTH</td><td>${CUTADAPT_MIN_LENGTH}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Flags</td></tr>
    <tr><td>Background QC</td><td>${DO_BG_QC}</td></tr>
    <tr><td>Cleanup tmp (end)</td><td>${DO_CLEANUP}</td></tr>
    <tr><td>Cleanup intermediate</td><td>${DO_INTERMEDIATE_CLEANUP}</td></tr>
    <tr><td>Force re-run</td><td>${FORCE}</td></tr>
    <tr><td colspan="2" style="background:#f0f0f0;font-weight:bold;padding:4px 10px">Module versions</td></tr>
    <tr><td>BWA (classic)</td><td>${MOD_BWA}</td></tr>
    <tr><td>bwa-mem2 module / binary</td><td>${MOD_BWAMEM2:-auto-detect} / ${BWAMEM2_BIN:-none}</td></tr>
    <tr><td>SAMtools</td><td>${MOD_SAMTOOLS}</td></tr>
    <tr><td>FastQC</td><td>${MOD_FASTQC}</td></tr>
    <tr><td>cutadapt</td><td>${MOD_CUTADAPT}</td></tr>
    <tr><td>picard</td><td>${MOD_PICARD}</td></tr>
    <tr><td>fgbio</td><td>${MOD_FGBIO}</td></tr>
    <tr><td>GATK</td><td>${MOD_GATK}</td></tr>
    <tr><td>MultiQC</td><td>${MOD_MULTIQC}</td></tr>
    <tr><td>R</td><td>${MOD_R:-not configured}</td></tr>
  </table>
</div>

<div class="card">
  <h2>Flow diagram (1 sample)</h2>
  <div class="legend">
    <span><span class="dot fg-dot"></span>Foreground step</span>
    <span><span class="dot bg-dot"></span>Background step</span>
    <span><span class="dot opt-dot"></span>Optional step</span>
    <span style="color:#666">Dashed arrow (-..-&gt;): bg job completes before downstream starts</span>
  </div>
  <div id="diagram-wrap"><div id="diagram"></div></div>
</div>

<div class="card">
  <h2>Step summary</h2>
  <table>
    <tr><th>Step</th><th>Tool</th><th>Mode</th><th>Output files</th><th>fg/bg</th></tr>
    ${step_rows}
  </table>
</div>

<div class="card pdf-note">
  <strong>To save as PDF:</strong>
  <ol style="margin:8px 0 0;padding-left:20px">
    <li><strong>Browser:</strong> File &rarr; Print &rarr; Save as PDF &nbsp;<em>(landscape recommended)</em></li>
    <li><strong>Chromium headless:</strong> <code>chromium-browser --headless --print-to-pdf=flowchart.pdf ${html_out}</code></li>
    <li><strong>pandoc</strong> (check: <code>module spider pandoc</code>): <code>pandoc ${html_out} -o flowchart.pdf</code></li>
  </ol>
</div>

<script src="https://cdn.jsdelivr.net/npm/mermaid@10/dist/mermaid.min.js"></script>
<script>
(async function() {
  mermaid.initialize({
    startOnLoad: false,
    theme: 'default',
    flowchart: { useMaxWidth: true, htmlLabels: true, curve: 'linear' },
    securityLevel: 'loose'
  });
  const src = \`${mmd}\`;
  try {
    const { svg } = await mermaid.render('mermaid-graph', src);
    document.getElementById('diagram').innerHTML = svg;
  } catch(e) {
    document.getElementById('diagram').innerHTML =
      '<pre style="color:red">Mermaid render error: ' + e + '\n\nSource:\n' + src + '</pre>';
  }
})();
</script>
</body>
</html>
HTMLEOF

    log "[OK] Flowchart .md  : ${md_out}"
    log "[OK] Flowchart .html: ${html_out}"
    log "     Open HTML in any browser for rendered diagram + print-to-PDF."
}

# ==============================================================================
# PER-SAMPLE PROCESSING
# ==============================================================================
process_sample() {
    local SAMPLE="$1"

    _LAST_TOOLSET=""
    _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

    local EFF_THREADS=$(( THREADS / PARALLEL_SAMPLES ))
    EFF_THREADS=$(( EFF_THREADS < 1 ? 1 : EFF_THREADS ))
    local EFF_SORT=$(( EFF_THREADS / 2 ))
    EFF_SORT=$(( EFF_SORT < 1 ? 1 : EFF_SORT ))
    EFF_SORT=$(( EFF_SORT > 10 ? 10 : EFF_SORT ))
    local EFF_CONSENSUS=$(( EFF_THREADS < 8 ? EFF_THREADS : 8 ))

    local TMP="${OUTPUT_DIR}/tmp/${SAMPLE}"
    local QC="${OUTPUT_DIR}/qc/${SAMPLE}"
    mkdir -p "$TMP" "$QC"

    local FINAL_BAM
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.consensus.bam"
    else
        FINAL_BAM="${OUTPUT_DIR}/${SAMPLE}.dedup.bam"
    fi

    # UMI mode resolved at step 06 and stored here so step 13D can use it
    local _SAMPLE_UMI_MODE="header"   # conservative default before step 06 runs

    step "SAMPLE: ${SAMPLE}  [mode=${PIPELINE_MODE}  aligner=${ALIGNER}/${EFF_THREADS}T  sort=${EFF_SORT}T  consensus=${EFF_CONSENSUS}T]"

    local MERGED_R1="${TMP}/${SAMPLE}_R1.fastq.gz"
    local MERGED_R2="${TMP}/${SAMPLE}_R2.fastq.gz"
    local TRIMMED_R1="${TMP}/${SAMPLE}_trimmed_R1.fastq.gz"
    local TRIMMED_R2="${TMP}/${SAMPLE}_trimmed_R2.fastq.gz"
    local UBAM="${TMP}/${SAMPLE}_unaligned.bam"
    local UBAM_UMI="${TMP}/${SAMPLE}_unaligned_umi.bam"
    local ALIGN_R1="${TMP}/${SAMPLE}_align_R1.fastq.gz"
    local ALIGN_R2="${TMP}/${SAMPLE}_align_R2.fastq.gz"
    local ALIGNED_BAM="${TMP}/${SAMPLE}_aligned.bam"
    local MERGED_BAM="${TMP}/${SAMPLE}_merged.bam"
    local RECAL_BAM="${TMP}/${SAMPLE}_recalibrated.bam"
    local PRE_CONS_BAM="$MERGED_BAM"
    local GROUPED_BAM="${TMP}/${SAMPLE}_grouped.bam"
    local CONS_UBAM="${TMP}/${SAMPLE}_consensus_unaligned.bam"
    local CONS_UBAM_QS="${TMP}/${SAMPLE}_consensus_unaligned_qs.bam"
    local CONS_R1="${TMP}/${SAMPLE}_consensus_R1.fastq.gz"
    local CONS_R2="${TMP}/${SAMPLE}_consensus_R2.fastq.gz"
    local CONS_ALIGNED="${TMP}/${SAMPLE}_consensus_aligned.bam"
    local CONS_MERGED="${TMP}/${SAMPLE}_consensus_merged.bam"
    local DEDUP_BAM_TMP="${TMP}/${SAMPLE}_markdup.bam"

    # picard shorthand: sub-command first, then args, then TMP_DIR+VERBOSITY
    picard_common() {
        java -Xmx"${JAVA_MEM}" -jar "${EBROOTPICARD}/picard.jar" \
            "$@" TMP_DIR="${TMP}" VERBOSITY=WARNING
    }

    # --------------------------------------------------------------------------
    # STEP 01 -- Merge FASTQ lanes
    # v2.0.15: the raw FASTQs are looked up only when something still reads them (raw_fastq_need():
    # step 01 itself, the merged FASTQs of steps 02/03, or the step-06 UMI auto-detect), so R1_FILES /
    # R2_FILES are populated exactly when step 01 or detect_umi_mode_for_sample() uses them.
    # (v2.0.14 looked them up always: a finished run could not be extended, e.g. with --vcr, after
    # the raw FASTQs had been moved away.)
    # --------------------------------------------------------------------------
    raw_fastq_need "$SAMPLE"
    if [[ -n "$_RAW_NEED_WHY" ]]; then
        if [[ "$_RAW_NEED_REDO01" == true ]]; then
            warn "[${SAMPLE}] ${_RAW_NEED_WHY}"
            ckpt_clear "$SAMPLE" "01_merge_fastqs"
        fi
        find_fastqs "$SAMPLE" "$_RAW_NEED_WHY"
    else
        R1_FILES=(); R2_FILES=()
        log "[${SAMPLE}] Raw FASTQs are not needed (step 01 is done and nothing after it reads them): lookup skipped"
    fi

    step "[${SAMPLE}] Step 01 -- Merge FASTQ lanes"
    if ckpt_done "$SAMPLE" "01_merge_fastqs"; then log "Step 01 already done, skipping"
    else
        if [[ ${#R1_FILES[@]} -eq 1 ]]; then
            ln -sf "$(realpath "${R1_FILES[0]}")" "$MERGED_R1"
            ln -sf "$(realpath "${R2_FILES[0]}")" "$MERGED_R2"
            log "[${SAMPLE}] Single lane -- symlinked"
        else
            log "[${SAMPLE}] Multiple lanes -- concatenating"
            cat "${R1_FILES[@]}" > "$MERGED_R1"
            cat "${R2_FILES[@]}" > "$MERGED_R2"
        fi
        ckpt_mark "$SAMPLE" "01_merge_fastqs"
    fi

    # --------------------------------------------------------------------------
    # STEPS 02 + 03 -- FastQC (raw) [bg] + Cutadapt [fg]
    # --------------------------------------------------------------------------
    local need02=true need03=true skip02=false
    ckpt_done "$SAMPLE" "02_fastqc_raw" && need02=false || true
    ckpt_done "$SAMPLE" "03_cutadapt"   && need03=false || true
    # v2.0.15: FastQC (raw) is QC only. If it is the only one of the two still open and the merged
    # FASTQs it reads are gone (the raw FASTQs were moved away; raw_fastq_need() did not ask for them),
    # skip it with a warning instead of failing the sample. Its checkpoint stays open: it runs when
    # the FASTQs are back.
    if [[ "$need02" == true && "$need03" == false ]] && { [[ ! -s "$MERGED_R1" ]] || [[ ! -s "$MERGED_R2" ]]; }; then
        warn "[${SAMPLE}] Step 02 -- FastQC (raw) skipped: the raw FASTQs are not available (QC only, non-fatal; it runs when they are back)"
        need02=false; skip02=true
    fi

    if [[ "$DO_BG_QC" == true && "$need02" == true && "$need03" == true ]]; then
        step "[${SAMPLE}] Steps 02+03 -- FastQC raw [bg] + Cutadapt [fg]"
        activate_tools fastqc
        local bg02_log="${TMP}/bg_02_fastqc.log"
        bg_submit "FastQC raw" "$bg02_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"

        activate_tools cutadapt
        log "  R1 adapter: ${ADAPTER_R1}  |  R2 adapter: ${ADAPTER_R2}"
        log "  Quality: ${CUTADAPT_QUALITY}  |  Min length: ${CUTADAPT_MIN_LENGTH}  |  Cores: ${EFF_THREADS}"
        run_tool "cutadapt" \
            cutadapt -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
                --quality-cutoff "${CUTADAPT_QUALITY}" \
                --minimum-length "${CUTADAPT_MIN_LENGTH}" \
                --cores "${EFF_THREADS}" \
                --json "${QC}/${SAMPLE}_trim.cutadapt.json" \
                -o "${TRIMMED_R1}" -p "${TRIMMED_R2}" \
                "${MERGED_R1}" "${MERGED_R2}"
        check_output "$TRIMMED_R1" "trimmed R1"
        ckpt_mark "$SAMPLE" "03_cutadapt"

        if bg_wait_all --nonfatal; then ckpt_mark "$SAMPLE" "02_fastqc_raw"
        else warn "[${SAMPLE}] FastQC raw failed -- will retry on re-run"; fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"
    else
        if [[ "$need02" == true ]]; then
            step "[${SAMPLE}] Step 02 -- FastQC (raw)"
            activate_tools fastqc
            # non-fatal, as with --bg-qc (v2.0.17: run_tool now returns the tool's status)
            if run_tool "FastQC (raw)" \
                    fastqc --quiet --threads 2 --outdir "$QC" "$MERGED_R1" "$MERGED_R2"; then
                ckpt_mark "$SAMPLE" "02_fastqc_raw"
            else
                warn "[${SAMPLE}] FastQC raw failed -- will retry on re-run"
            fi
        elif [[ "$skip02" == true ]]; then log "[${SAMPLE}] Step 02 -- skipped (see the warning above)"
        else log "[${SAMPLE}] Step 02 -- already done"; fi

        if [[ "$need03" == true ]]; then
            step "[${SAMPLE}] Step 03 -- Cutadapt"
            activate_tools cutadapt
            log "  Cutadapt cores: ${EFF_THREADS}"
            run_tool "cutadapt" \
                cutadapt -a "${ADAPTER_R1}" -A "${ADAPTER_R2}" \
                    --quality-cutoff "${CUTADAPT_QUALITY}" \
                    --minimum-length "${CUTADAPT_MIN_LENGTH}" \
                    --cores "${EFF_THREADS}" \
                    --json "${QC}/${SAMPLE}_trim.cutadapt.json" \
                    -o "${TRIMMED_R1}" -p "${TRIMMED_R2}" \
                    "${MERGED_R1}" "${MERGED_R2}"
            check_output "$TRIMMED_R1" "trimmed R1"
            ckpt_mark "$SAMPLE" "03_cutadapt"
        else log "[${SAMPLE}] Step 03 -- already done"; fi
        do_intermediate_cleanup "step 02+03" "$MERGED_R1" "$MERGED_R2"
    fi
    if _stop_here "$SAMPLE" "03"; then return 0; fi

    # --------------------------------------------------------------------------
    # STEPS 04 + 05 -- FastQC (trimmed) [bg] + FastqToSam [fg]
    # --------------------------------------------------------------------------
    local need04=true need05=true
    ckpt_done "$SAMPLE" "04_fastqc_trimmed" && need04=false || true
    ckpt_done "$SAMPLE" "05_fastq_to_ubam"  && need05=false || true

    if [[ "$DO_BG_QC" == true && "$need04" == true && "$need05" == true ]]; then
        step "[${SAMPLE}] Steps 04+05 -- FastQC trimmed [bg] + FastqToSam [fg]"
        activate_tools fastqc
        local bg04_log="${TMP}/bg_04_fastqc.log"
        bg_submit "FastQC trimmed" "$bg04_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"

        activate_tools picard
        run_tool "FastqToSam" \
            picard_common FastqToSam \
                F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" SORT_ORDER=queryname
        check_output "$UBAM" "unaligned BAM"
        ckpt_mark "$SAMPLE" "05_fastq_to_ubam"

        if bg_wait_all --nonfatal; then ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
        else warn "[${SAMPLE}] FastQC trimmed failed -- will retry on re-run"; fi
        do_intermediate_cleanup "step 04+05" "$TRIMMED_R1" "$TRIMMED_R2"
    else
        if [[ "$need04" == true ]]; then
            step "[${SAMPLE}] Step 04 -- FastQC (trimmed)"
            activate_tools fastqc
            # non-fatal, as with --bg-qc (v2.0.17: run_tool now returns the tool's status)
            if run_tool "FastQC (trimmed)" \
                    fastqc --quiet --threads 2 --outdir "$QC" "$TRIMMED_R1" "$TRIMMED_R2"; then
                ckpt_mark "$SAMPLE" "04_fastqc_trimmed"
            else
                warn "[${SAMPLE}] FastQC trimmed failed -- will retry on re-run"
            fi
        else log "[${SAMPLE}] Step 04 -- already done"; fi

        if [[ "$need05" == true ]]; then
            step "[${SAMPLE}] Step 05 -- picard FastqToSam"
            activate_tools picard
            run_tool "FastqToSam" \
                picard_common FastqToSam \
                    F1="${TRIMMED_R1}" F2="${TRIMMED_R2}" O="${UBAM}" \
                    SM="${SAMPLE}" LB="lib_${SAMPLE}" PU="unit_${SAMPLE}" \
                    PL=ILLUMINA READ_GROUP_NAME="${SAMPLE}" SORT_ORDER=queryname
            check_output "$UBAM" "unaligned BAM"
            ckpt_mark "$SAMPLE" "05_fastq_to_ubam"
            do_intermediate_cleanup "step 05" "$TRIMMED_R1" "$TRIMMED_R2"
        else log "[${SAMPLE}] Step 05 -- already done"; fi
    fi

    # --------------------------------------------------------------------------
    # STEP 06 -- UMI extraction -> RX tag
    #
    # Two modes depending on how the sequencing provider delivered the data:
    #
    #   header (CopyUmiFromReadName):
    #     UMI already in read name by fastp: @...:ATCGT+GCATC
    #     fgbio copies it to the RX BAM tag. Read sequence unchanged.
    #
    #   inline (ExtractUmisFromBam):
    #     Raw sequencer output; UMI is physically in the first bases of each
    #     read (Twist structure: 5M2S+T = 5bp UMI, 2bp skip, template).
    #     fgbio extracts the UMI, sets ZA/ZB/RX tags, and trims UMI+skip
    #     from the read sequence so downstream tools see clean template bases.
    #
    # NOTE: "WARNING: Zero Bytes Written : 0" from Intel GKL IntelInflater is
    # benign — fires on empty gzip flush blocks, not data loss.
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 06 -- fgbio UMI extraction (mode: ${UMI_MODE})"
    if ckpt_done "$SAMPLE" "06_copy_umi"; then
        log "Step 06 already done, skipping"
        # v2.0.19: step 13D needs the UMI mode of step 06; it is kept in the checkpoint. Before, a run that resumed
        # after step 06 (a restart, or a later stage of a staged run) always used "header" in step 13D.
        local _stored_umi
        _stored_umi="$(ckpt_value "$SAMPLE" "06_copy_umi")"
        if [[ "$_stored_umi" == "header" || "$_stored_umi" == "inline" ]]; then
            _SAMPLE_UMI_MODE="$_stored_umi"
        elif [[ "$UMI_MODE" == "header" || "$UMI_MODE" == "inline" ]]; then
            _SAMPLE_UMI_MODE="$UMI_MODE"
        else
            warn "[${SAMPLE}] UMI mode of step 06 not recorded (checkpoint older than v2.0.19, --umi-mode auto): step 13D uses 'header', as before v2.0.19"
        fi
        log "[${SAMPLE}] UMI mode for step 13D: ${_SAMPLE_UMI_MODE}"
    else
        # Resolve effective UMI mode.
        # detect_umi_mode_for_sample() sets the global _DETECTED_UMI_MODE.
        # We do NOT use $() command substitution because log() writes to
        # stdout (via tee), which would be captured and corrupt the result.
        local _eff_umi_mode="$UMI_MODE"
        if [[ "$_eff_umi_mode" == "auto" ]]; then
            detect_umi_mode_for_sample "$SAMPLE"   # sets _DETECTED_UMI_MODE
            _eff_umi_mode="$_DETECTED_UMI_MODE"
        fi
        log "[${SAMPLE}] Step 06 effective UMI mode: ${_eff_umi_mode}"
        _SAMPLE_UMI_MODE="$_eff_umi_mode"   # persist for step 13D MarkDuplicates

        activate_tools fgbio

        if [[ "$_eff_umi_mode" == "header" ]]; then
            # UMI is in read name header (e.g. fastp-processed FASTQs)
            run_tool "CopyUmiFromReadName" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    CopyUmiFromReadName --input="${UBAM}" --output="${UBAM_UMI}"

        elif [[ "$_eff_umi_mode" == "inline" ]]; then
            # UMI is physically in the read sequence (raw Twist / Illumina output)
            # --read-structure: one argument per read (R1 and R2).
            # IFS NOTE: the script sets IFS=$'\n\t' globally so spaces
            # are not field separators. Use "IFS=' ' read -ra" to split
            # READ_STRUCTURE on spaces for this one call only.
            # --molecular-index-tags ZA ZB: per-strand UMI tags
            # --single-tag RX: combined UMI tag consumed by GroupReadsByUmi
            local -a _rs_arr=()
            IFS=' ' read -ra _rs_arr <<< "$READ_STRUCTURE"
            [[ ${#_rs_arr[@]} -ge 1 ]] \
                || die "[${SAMPLE}] READ_STRUCTURE is empty. Expected e.g. '5M2S+T 5M2S+T'"
            log "  Read structures (${#_rs_arr[@]}): ${_rs_arr[*]}"
            run_tool "ExtractUmisFromBam" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    ExtractUmisFromBam \
                    --input="${UBAM}" --output="${UBAM_UMI}" \
                    --read-structure "${_rs_arr[@]}" \
                    --molecular-index-tags ZA ZB \
                    --single-tag RX
        else
            die "[${SAMPLE}] Unknown UMI mode: ${_eff_umi_mode}. Use auto, header, or inline."
        fi

        check_output "$UBAM_UMI" "UMI-tagged unaligned BAM"

        activate_tools samtools
        local first_rx
        # SIGPIPE guard: samtools view | head -1 causes samtools to exit
        # with SIGPIPE (141) under set -euo pipefail. Disable pipefail for
        # this pipeline only.
        set +o pipefail
        first_rx=$(samtools view "${UBAM_UMI}" | head -1 \
                   | grep -o 'RX:Z:[^[:space:]]*' || true)
        set -o pipefail
        if [[ -n "$first_rx" ]]; then
            log "[${SAMPLE}] RX tag verified: ${first_rx}"
        else
            die "[${SAMPLE}] No RX tags found after UMI extraction (mode: ${_eff_umi_mode})."
        fi
        ckpt_mark "$SAMPLE" "06_copy_umi" "$_eff_umi_mode"   # v2.0.19: the mode is read back on resume
        do_intermediate_cleanup "step 06" "$UBAM"
    fi

    # --------------------------------------------------------------------------
    # STEP 07 -- picard SamToFastq -> R1 + R2 (non-interleaved)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 07 -- picard SamToFastq (R1 + R2)"
    if ckpt_done "$SAMPLE" "07_ubam_to_fastq"; then log "Step 07 already done, skipping"
    else
        activate_tools picard
        run_tool "SamToFastq" \
            picard_common SamToFastq \
                I="${UBAM_UMI}" F="${ALIGN_R1}" F2="${ALIGN_R2}" \
                INCLUDE_NON_PF_READS=true
        check_output "$ALIGN_R1" "R1 FASTQ for alignment"
        ckpt_mark "$SAMPLE" "07_ubam_to_fastq"
    fi
    if _stop_here "$SAMPLE" "07"; then return 0; fi

    # --------------------------------------------------------------------------
    # STEP 07b -- FastQC on alignment FASTQs [background during step 08]
    # Both ALIGN_R1/R2 read-only; FastQC (~1-3 min) always finishes before
    # bwa mem (~5-30 min). Wait before do_intermediate_cleanup of ALIGN files.
    # Skip automatically if step 08 is already done (files may be cleaned up).
    # --------------------------------------------------------------------------
    local need07b=true
    ckpt_done "$SAMPLE" "07b_fastqc_align" && need07b=false || true
    ckpt_done "$SAMPLE" "08_align"          && need07b=false || true
    if [[ "$need07b" == true && -f "$ALIGN_R1" ]]; then
        activate_tools fastqc
        local bg07b_log="${TMP}/bg_07b_fastqc_align.log"
        bg_submit "FastQC align FASTQs" "$bg07b_log" \
            fastqc --quiet --threads 2 --outdir "$QC" "$ALIGN_R1" "$ALIGN_R2"
    fi

    # --------------------------------------------------------------------------
    # STEP 08 -- <aligner> mem -Y -K + samtools sort   (bwa-mem2 or bwa, v2.0.13)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 08 -- ${ALIGNER} mem + samtools sort"
    if ckpt_done "$SAMPLE" "08_align"; then log "Step 08 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "08_align"
        activate_tools bwa
        local rg="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tLB:lib_${SAMPLE}\tPL:ILLUMINA\tPU:unit_${SAMPLE}"
        log "[${SAMPLE}] Aligning (${ALIGNER} ${ALIGNER_VERSION} mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
        align_and_sort "${EFF_THREADS}" "${EFF_SORT}" "${ALIGNED_BAM}" \
            "${TMP}/samtools_sort" "${ALIGN_R1}" "${ALIGN_R2}" "${rg}" \
        || die "[${SAMPLE}] ${ALIGNER} mem | samtools sort failed"
        check_output "$ALIGNED_BAM" "aligned BAM"
        ckpt_mark "$SAMPLE" "08_align"
        # Wait for FastQC 07b before removing ALIGN FASTQs
        if [[ "$need07b" == true && ${#_BG_PIDS[@]} -gt 0 ]]; then
            if bg_wait_all --nonfatal; then
                ckpt_mark "$SAMPLE" "07b_fastqc_align"
            else
                warn "[${SAMPLE}] FastQC align FASTQs (07b) failed (non-fatal)"
            fi
        fi
        do_intermediate_cleanup "step 07b+08" "$ALIGN_R1" "$ALIGN_R2"
    fi
    if _stop_here "$SAMPLE" "08"; then return 0; fi

    # --------------------------------------------------------------------------
    # STEP 08b -- samtools stats [always background during step 09]
    # Reads ALIGNED_BAM read-only; writes {SAMPLE}.samtools_stats.txt.
    # --------------------------------------------------------------------------
    local need08b=true
    ckpt_done "$SAMPLE" "08b_samtools_stats" && need08b=false || true
    if [[ "$need08b" == true ]]; then
        ckpt_clear "$SAMPLE" "08b_samtools_stats"
        local bg08b_log="${TMP}/bg_08b_stats.log"
        local _bam_for_stats="${ALIGNED_BAM}"
        local _stats_out="${QC}/${SAMPLE}_aligned.samtools_stats.txt"
        local _mod_sam_local="$MOD_SAMTOOLS"
        local _base_mod_local="$BASE_MODULES"
        log "  -> samtools stats [background]"
        (
            set -euo pipefail
            module purge 2>/dev/null || true
            # shellcheck disable=SC2086
            [[ -n "$_base_mod_local" ]] && module load $_base_mod_local
            module load "$_mod_sam_local"
            samtools stats "$_bam_for_stats" > "$_stats_out"
        ) >> "$bg08b_log" 2>&1 &
        _BG_PIDS+=($!); _BG_NAMES+=("samtools stats"); _BG_LOGS+=("$bg08b_log")
    else
        log "[${SAMPLE}] Step 08b (samtools stats) -- already done"
    fi

    # --------------------------------------------------------------------------
    # STEP 09 -- picard MergeBamAlignment (runs while step 08b is in background)
    # --------------------------------------------------------------------------
    step "[${SAMPLE}] Step 09 -- picard MergeBamAlignment"
    if ckpt_done "$SAMPLE" "09_merge_bam"; then log "Step 09 already done, skipping"
    else
        ckpt_clear "$SAMPLE" "09_merge_bam"
        activate_tools picard
        run_tool "MergeBamAlignment" \
            picard_common MergeBamAlignment \
                UNMAPPED="${UBAM_UMI}" ALIGNED="${ALIGNED_BAM}" \
                O="${MERGED_BAM}" R="${REFERENCE}" \
                CLIP_ADAPTERS=false VALIDATION_STRINGENCY=SILENT \
                CREATE_INDEX=true EXPECTED_ORIENTATIONS=FR \
                MAX_GAPS=-1 SO=coordinate ALIGNER_PROPER_PAIR_FLAGS=false
        check_output "$MERGED_BAM" "merged BAM"
        ckpt_mark "$SAMPLE" "09_merge_bam"
        do_intermediate_cleanup "step 09" "$UBAM_UMI" "$ALIGNED_BAM"
    fi

    # Wait for samtools stats (step 08b)
    if [[ "$need08b" == true ]]; then
        if bg_wait_all --nonfatal; then
            check_output "${QC}/${SAMPLE}_aligned.samtools_stats.txt" "samtools stats"
            ckpt_mark "$SAMPLE" "08b_samtools_stats"
        else
            warn "[${SAMPLE}] samtools stats aligned (step 08b) failed -- will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()
    fi

    # --------------------------------------------------------------------------
    # STEP 10 -- GATK BQSR [optional]
    #
    # FIX v2.0.2: --verbosity is a per-tool argument in GATK 4.3.0.0.
    # Correct syntax: gatk BaseRecalibrator --verbosity ERROR ...
    # Wrong syntax:   gatk --verbosity ERROR BaseRecalibrator ...
    # --------------------------------------------------------------------------
    if [[ "$DO_BQSR" == true ]]; then
        step "[${SAMPLE}] Step 10 -- GATK BQSR"
        if ckpt_done "$SAMPLE" "10_bqsr"; then
            log "Step 10 already done, skipping"; PRE_CONS_BAM="$RECAL_BAM"
        else
            ckpt_clear "$SAMPLE" "10_bqsr"
            activate_tools gatk
            local RECAL_TABLE="${TMP}/${SAMPLE}_bqsr_recal.table"
            local -a ks_args=()
            for vcf in "${KNOWN_SITES_LIST[@]}"; do ks_args+=("--known-sites" "$vcf"); done
            run_tool "BaseRecalibrator" \
                gatk BaseRecalibrator \
                    --verbosity ERROR \
                    -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    -O "${RECAL_TABLE}" "${ks_args[@]}"
            run_tool "ApplyBQSR" \
                gatk ApplyBQSR \
                    --verbosity ERROR \
                    -I "${MERGED_BAM}" -R "${REFERENCE}" \
                    --bqsr-recal-file "${RECAL_TABLE}" -O "${RECAL_BAM}"
            check_output "$RECAL_BAM" "recalibrated BAM"
            cp "${RECAL_TABLE}" "${QC}/${SAMPLE}_bqsr_recal.table" 2>/dev/null || true
            activate_tools samtools
            run_tool "samtools index (recal)" samtools index "${RECAL_BAM}"
            PRE_CONS_BAM="$RECAL_BAM"
            ckpt_mark "$SAMPLE" "10_bqsr"
            do_intermediate_cleanup "step 10" "$MERGED_BAM"
        fi
    else
        log "[${SAMPLE}] Step 10 -- BQSR skipped"
        PRE_CONS_BAM="$MERGED_BAM"
    fi

    # --------------------------------------------------------------------------
    # STEPS 11 + 12 + [12b] + 13/13D
    #
    # Background group (when --bg-qc):
    #   11: CollectHsMetrics pre
    #   12: CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics
    #   12b: ErrorRateByReadPosition pre (optional, --error-rate)
    #   All read PRE_CONS_BAM read-only; write to separate QC files.
    #
    # Foreground (runs in parallel with bg group):
    #   consensus -> 13: fgbio GroupReadsByUmi
    #   dedup     -> 13D: UMI-tolerant duplicate marking (v2.0.14): fgbio
    #                     GroupReadsByUmi -> one RX per family -> picard MarkDuplicates
    #                     (BARCODE_TAG=RX, DUPLEX_UMI, REMOVE_DUPLICATES=true); see dedup_step()
    # --------------------------------------------------------------------------
    local need11=true need12_aln=true need12_ins=true need12b=false need13=true
    ckpt_done "$SAMPLE" "11_hs_metrics_pre" && need11=false || true
    ckpt_done "$SAMPLE" "12_aln_summary"    && need12_aln=false || true
    ckpt_done "$SAMPLE" "12_insert_size"    && need12_ins=false || true
    # need12: combined trigger for bg mode (runs one subshell for both)
    local need12=false
    [[ "$need12_aln" == true || "$need12_ins" == true ]] && need12=true
    if [[ "$DO_ERROR_RATE" == true ]]; then
        need12b=true
        ckpt_done "$SAMPLE" "12b_error_rate_pre" && need12b=false || true
    fi
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then
        ckpt_done "$SAMPLE" "13_group_umi"  && need13=false || true
    else
        ckpt_done "$SAMPLE" "13D_umi_markdup" && need13=false || true
    fi

    local use_bg_metrics=false
    if [[ "$DO_BG_QC" == true && "$need13" == true \
          && ( "$need11" == true || "$need12" == true \
               || ( "$DO_ERROR_RATE" == true && "$need12b" == true ) ) ]]; then
        use_bg_metrics=true
    fi

    if [[ "$use_bg_metrics" == true ]]; then
        # --- Background mode ---
        local bg_label="11+12"; [[ "$DO_ERROR_RATE" == true ]] && bg_label+=" +12b"
        local fg_label; [[ "$PIPELINE_MODE" == "consensus" ]] && fg_label="13" || fg_label="13D"
        step "[${SAMPLE}] Steps ${bg_label}+${fg_label} -- Metrics [bg] + ${PIPELINE_MODE} [fg]"

        activate_tools picard
        local EBR_PICARD="$EBROOTPICARD"
        local bg1112_log="${TMP}/bg_metrics.log"

        (
            set -euo pipefail
            module purge 2>/dev/null || true
            # shellcheck disable=SC2086
            [[ -n "$BASE_MODULES" ]] && module load $BASE_MODULES
            module load "$MOD_PICARD" "$MOD_SAMTOOLS"

            if [[ "$need11" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" CollectHsMetrics \
                    I="${PRE_CONS_BAM}" O="${QC}/${SAMPLE}_pre.hs_metrics.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}_pre.per_target_coverage.txt" \
                    VALIDATION_STRINGENCY=SILENT TMP_DIR="${TMP}" VERBOSITY=WARNING \
                    COVERAGE_CAP=100000
            fi

            if [[ "$need12" == true ]]; then
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}_pre.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT \
                    TMP_DIR="${TMP}" VERBOSITY=WARNING
                load_r_module || true
                java -Xmx"${JAVA_MEM}" -jar "${EBR_PICARD}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}_pre.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}_pre.insert_size_histogram.pdf" \
                    TMP_DIR="${TMP}" VERBOSITY=WARNING 2>&1 || \
                    printf "[WARN] InsertSizeMetrics non-fatal failure\n"
            fi
        ) >> "$bg1112_log" 2>&1 &
        _BG_PIDS+=($!); _BG_NAMES+=("Metrics 11+12"); _BG_LOGS+=("$bg1112_log")

        # ErrorRateByReadPosition pre (background)
        if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
            ckpt_clear "$SAMPLE" "12b_error_rate_pre"
            local bg12b_log="${TMP}/bg_12b_errrate_pre.log"
            local _errpre_args=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpre_args+=("--variants" "$_v"); done
            local _mod_fgb_local="$MOD_FGBIO"
            local _base_mod_local2="$BASE_MODULES"
            log "  -> ErrorRateByReadPosition pre [background]"
            (
                set -euo pipefail
                module purge 2>/dev/null || true
                # shellcheck disable=SC2086
                [[ -n "$_base_mod_local2" ]] && module load $_base_mod_local2
                module load "$_mod_fgb_local"
                fgbio --tmp-dir="${TMP}" --log-level=Warning \
                    ErrorRateByReadPosition \
                    --input="${PRE_CONS_BAM}" \
                    --output="${QC}/${SAMPLE}_pre" \
                    --ref="${REFERENCE}" \
                    "${_errpre_args[@]}" \
                    --intervals="${TARGET_INTERVAL_LIST}"
            ) >> "$bg12b_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("ErrorRateByReadPosition pre"); _BG_LOGS+=("$bg12b_log")
        fi

        # Foreground step (mode-dependent)
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            ckpt_clear "$SAMPLE" "13_group_umi"
            activate_tools fgbio
            log "  -> GroupReadsByUmi (strategy=paired, min-map-q=${GROUP_MIN_MAPQ}, edits=${GROUP_EDITS})"
            run_tool "GroupReadsByUmi" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    GroupReadsByUmi \
                    --strategy=paired --input="${PRE_CONS_BAM}" \
                    --output="${GROUPED_BAM}" --raw-tag=RX \
                    --min-map-q="${GROUP_MIN_MAPQ}" --edits="${GROUP_EDITS}" \
                    --family-size-histogram="${QC}/${SAMPLE}_grouped.family_size_histogram.txt"
            check_output "$GROUPED_BAM" "grouped BAM"
        else
            # Step 13D (v2.0.14): UMI-tolerant duplicate marking. All details, the tool
            # chain and the failure handling are in dedup_step() above.
            ckpt_clear "$SAMPLE" "13D_umi_markdup"
            invalidate_post_dedup_checkpoints "$SAMPLE"
            dedup_step "$SAMPLE" "$PRE_CONS_BAM" "$DEDUP_BAM_TMP" "$QC" "$TMP" \
                "$EFF_THREADS" "$EFF_SORT" "$_SAMPLE_UMI_MODE"
        fi

        # Wait for background metrics group
        if bg_wait_all --nonfatal; then
            [[ "$need11" == true ]] && {
                check_output "${QC}/${SAMPLE}_pre.hs_metrics.txt" "pre HsMetrics"
                ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
            }
            if [[ "$need12" == true ]]; then
                ckpt_mark "$SAMPLE" "12_aln_summary"
                ckpt_mark "$SAMPLE" "12_insert_size"
            fi
            if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
                local _errpre_out="${QC}/${SAMPLE}_pre.error_rate_by_read_position.txt"
                if [[ -f "$_errpre_out" && -s "$_errpre_out" ]]; then
                    ckpt_mark "$SAMPLE" "12b_error_rate_pre"
                else
                    warn "[${SAMPLE}] ErrorRateByReadPosition pre: output missing or empty (non-fatal, will retry on re-run)"
                fi
            fi
        else
            warn "[${SAMPLE}] Background metrics (11+12) failed -- will retry on re-run"
        fi
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

        # Mark fg checkpoint; finalise dedup BAM if in dedup mode
        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            ckpt_mark "$SAMPLE" "13_group_umi"
        else
            mv "${DEDUP_BAM_TMP}" "${FINAL_BAM}"
            local _dedup_idx="${TMP}/${SAMPLE}_markdup.bai"
            if [[ -f "$_dedup_idx" ]]; then
                mv "$_dedup_idx" "${FINAL_BAM%.bam}.bai"
            else
                activate_tools samtools
                run_tool "samtools index (dedup final)" samtools index "${FINAL_BAM}"
            fi
            check_output "$FINAL_BAM" "deduplicated final BAM"
            ckpt_mark "$SAMPLE" "13D_umi_markdup"
            do_intermediate_cleanup "step 13D" "$PRE_CONS_BAM"
        fi

    else
        # --- Sequential mode ---
        if [[ "$need11" == true ]]; then
            step "[${SAMPLE}] Step 11 -- picard CollectHsMetrics (pre)"
            ckpt_clear "$SAMPLE" "11_hs_metrics_pre"
            activate_tools picard
            run_tool "CollectHsMetrics (pre)" \
                picard_common CollectHsMetrics \
                    I="${PRE_CONS_BAM}" O="${QC}/${SAMPLE}_pre.hs_metrics.txt" \
                    R="${REFERENCE}" \
                    BAIT_INTERVALS="${BAIT_INTERVAL_LIST}" \
                    TARGET_INTERVALS="${TARGET_INTERVAL_LIST}" \
                    PER_TARGET_COVERAGE="${QC}/${SAMPLE}_pre.per_target_coverage.txt" \
                    VALIDATION_STRINGENCY=SILENT COVERAGE_CAP=100000
            check_output "${QC}/${SAMPLE}_pre.hs_metrics.txt" "pre HsMetrics"
            ckpt_mark "$SAMPLE" "11_hs_metrics_pre"
        else log "[${SAMPLE}] Step 11 -- already done"; fi

        if [[ "$need12_aln" == true ]]; then
            step "[${SAMPLE}] Step 12a -- picard CollectAlignmentSummaryMetrics (pre)"
            ckpt_clear "$SAMPLE" "12_aln_summary"
            activate_tools picard
            run_tool "CollectAlignmentSummaryMetrics (pre)" \
                picard_common CollectAlignmentSummaryMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}_pre.alignment_summary_metrics.txt" \
                    R="${REFERENCE}" VALIDATION_STRINGENCY=LENIENT
            check_output "${QC}/${SAMPLE}_pre.alignment_summary_metrics.txt" "AlignmentSummaryMetrics"
            ckpt_mark "$SAMPLE" "12_aln_summary"
        else log "[${SAMPLE}] Step 12a (AlignmentSummary) -- already done"; fi

        if [[ "$need12_ins" == true ]]; then
            step "[${SAMPLE}] Step 12b -- picard CollectInsertSizeMetrics (pre)"
            ckpt_clear "$SAMPLE" "12_insert_size"
            activate_tools picard
            local r_available=false
            load_r_module && r_available=true
            log "  -> CollectInsertSizeMetrics (R: ${r_available})"
            if picard_common CollectInsertSizeMetrics \
                    I="${PRE_CONS_BAM}" \
                    O="${QC}/${SAMPLE}_pre.insert_size_metrics.txt" \
                    H="${QC}/${SAMPLE}_pre.insert_size_histogram.pdf" \
                    >> "${LOGFILE}" 2>&1; then
                log "  [OK] CollectInsertSizeMetrics"
                ckpt_mark "$SAMPLE" "12_insert_size"
            else
                warn "[${SAMPLE}] CollectInsertSizeMetrics non-zero (R unavail or too few reads)"
            fi
        else log "[${SAMPLE}] Step 12b (InsertSize) -- already done"; fi

        if [[ "$DO_ERROR_RATE" == true && "$need12b" == true ]]; then
            step "[${SAMPLE}] Step 12b -- fgbio ErrorRateByReadPosition (pre)"
            ckpt_clear "$SAMPLE" "12b_error_rate_pre"
            activate_tools fgbio
            local _errpre_seq=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpre_seq+=("--variants" "$_v"); done
            log "  -> ErrorRateByReadPosition pre (non-fatal)"
            local _errpre12b_ok=true
            if ! fgbio --tmp-dir="${TMP}" --log-level=Warning \
                    ErrorRateByReadPosition \
                    --input="${PRE_CONS_BAM}" \
                    --output="${QC}/${SAMPLE}_pre" \
                    --ref="${REFERENCE}" \
                    "${_errpre_seq[@]}" \
                    --intervals="${TARGET_INTERVAL_LIST}" \
                    >> "${LOGFILE}" 2>&1; then
                warn "[${SAMPLE}] ErrorRateByReadPosition pre failed (non-fatal)"
                _errpre12b_ok=false
            fi
            if [[ "$_errpre12b_ok" == true ]]; then
                local _ep12b_out="${QC}/${SAMPLE}_pre.error_rate_by_read_position.txt"
                if [[ -f "$_ep12b_out" && -s "$_ep12b_out" ]]; then
                    ckpt_mark "$SAMPLE" "12b_error_rate_pre"
                else
                    warn "[${SAMPLE}] ErrorRateByReadPosition pre: output missing (non-fatal)"
                fi
            fi
        elif [[ "$DO_ERROR_RATE" == true ]]; then
            log "[${SAMPLE}] Step 12b -- already done"
        fi

        if [[ "$PIPELINE_MODE" == "consensus" ]]; then
            if [[ "$need13" == true ]]; then
                step "[${SAMPLE}] Step 13 -- fgbio GroupReadsByUmi"
                ckpt_clear "$SAMPLE" "13_group_umi"
                activate_tools fgbio
                run_tool "GroupReadsByUmi" \
                    fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                        GroupReadsByUmi \
                        --strategy=paired --input="${PRE_CONS_BAM}" \
                        --output="${GROUPED_BAM}" --raw-tag=RX \
                        --min-map-q="${GROUP_MIN_MAPQ}" --edits="${GROUP_EDITS}" \
                        --family-size-histogram="${QC}/${SAMPLE}_grouped.family_size_histogram.txt"
                check_output "$GROUPED_BAM" "grouped BAM"
                ckpt_mark "$SAMPLE" "13_group_umi"
            else log "[${SAMPLE}] Step 13 -- already done"; fi
        else
            if [[ "$need13" == true ]]; then
                step "[${SAMPLE}] Step 13D -- UMI-tolerant duplicate marking (fgbio GroupReadsByUmi + picard MarkDuplicates)"
                ckpt_clear "$SAMPLE" "13D_umi_markdup"
                invalidate_post_dedup_checkpoints "$SAMPLE"
                dedup_step "$SAMPLE" "$PRE_CONS_BAM" "$DEDUP_BAM_TMP" "$QC" "$TMP" \
                    "$EFF_THREADS" "$EFF_SORT" "$_SAMPLE_UMI_MODE"
                mv "${DEDUP_BAM_TMP}" "${FINAL_BAM}"
                local _dedup_idx2="${TMP}/${SAMPLE}_markdup.bai"
                if [[ -f "$_dedup_idx2" ]]; then
                    mv "$_dedup_idx2" "${FINAL_BAM%.bam}.bai"
                else
                    activate_tools samtools
                    run_tool "samtools index (dedup)" samtools index "${FINAL_BAM}"
                fi
                check_output "$FINAL_BAM" "deduplicated final BAM"
                ckpt_mark "$SAMPLE" "13D_umi_markdup"
                do_intermediate_cleanup "step 13D" "$PRE_CONS_BAM"
            else log "[${SAMPLE}] Step 13D -- already done"; fi
        fi
    fi  # end sequential/bg metrics

    # ==========================================================================
    # DEDUP MODE ONLY: step 13E -- end-tolerant duplicate sweep (v2.0.16)
    # Runs on the finished 13D BAM, before everything that reads FINAL_BAM (steps 19-24).
    # See end_sweep_step() for what it does, its checkpoint and its resume rules. It is a
    # no-op ("off" marker) with --no-end-sweep / --end-tolerance 0 / --umi-edits 0.
    # ==========================================================================
    if [[ "$PIPELINE_MODE" == "dedup" ]]; then
        end_sweep_step "$SAMPLE" "$FINAL_BAM" "$QC" "$TMP" "$EFF_THREADS"
    fi

    # ==========================================================================
    # CONSENSUS MODE ONLY: steps 14-18
    # ==========================================================================
    if [[ "$PIPELINE_MODE" == "consensus" ]]; then

        step "[${SAMPLE}] Step 14 -- fgbio CallDuplexConsensusReads + SortSam"
        if ckpt_done "$SAMPLE" "14_call_consensus"; then log "Step 14 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "14_call_consensus"
            activate_tools fgbio
            local -a min_reads_args=()
            local _mr
            IFS=' ' read -ra _mr_vals <<< "$MIN_READS"
            for _mr in "${_mr_vals[@]}"; do min_reads_args+=(--min-reads "$_mr"); done
            log "  min-reads: ${MIN_READS}  |  error-rate-pre: ${ERROR_RATE_PRE_UMI}  |  post: ${ERROR_RATE_POST_UMI}  |  threads: ${EFF_CONSENSUS}"
            run_tool "CallDuplexConsensusReads" \
                fgbio --tmp-dir="${TMP}" --compression=1 --log-level=Warning \
                    CallDuplexConsensusReads \
                    --input="${GROUPED_BAM}" --output="${CONS_UBAM}" \
                    --error-rate-pre-umi="${ERROR_RATE_PRE_UMI}" \
                    --error-rate-post-umi="${ERROR_RATE_POST_UMI}" \
                    --min-input-base-quality="${MIN_BASE_QUALITY}" \
                    --threads="${EFF_CONSENSUS}" \
                    "${min_reads_args[@]}"
            check_output "$CONS_UBAM" "consensus unaligned BAM"
            activate_tools picard
            run_tool "SortSam (consensus, queryname)" \
                picard_common SortSam I="${CONS_UBAM}" O="${CONS_UBAM_QS}" SO=queryname
            check_output "$CONS_UBAM_QS" "queryname-sorted consensus unaligned BAM"
            ckpt_mark "$SAMPLE" "14_call_consensus"
            do_intermediate_cleanup "step 14" "$CONS_UBAM" "$GROUPED_BAM" "$PRE_CONS_BAM"
        fi

        activate_tools samtools
        local cons_count
        cons_count=$(samtools view -c "${CONS_UBAM_QS}" 2>>"${LOGFILE}") || cons_count=0
        if [[ "$cons_count" -eq 0 ]]; then
            warn "[${SAMPLE}] 0 consensus reads produced."
            warn "[${SAMPLE}] Skipping steps 15-21. Tip: use --min-reads '1 1 1' for toy data."
            return 0
        fi
        log "[${SAMPLE}] Consensus reads to align: ${cons_count}"

        step "[${SAMPLE}] Step 15 -- picard SamToFastq (consensus R1 + R2)"
        if ckpt_done "$SAMPLE" "15_consensus_to_fastq"; then log "Step 15 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "15_consensus_to_fastq"
            activate_tools picard
            run_tool "SamToFastq (consensus)" \
                picard_common SamToFastq \
                    I="${CONS_UBAM_QS}" F="${CONS_R1}" F2="${CONS_R2}" \
                    INCLUDE_NON_PF_READS=true
            check_output "$CONS_R1" "consensus R1 FASTQ"
            ckpt_mark "$SAMPLE" "15_consensus_to_fastq"
        fi

        # STEP 15b -- FastQC on consensus FASTQs [background during step 16]
        local need15b=true
        ckpt_done "$SAMPLE" "15b_fastqc_cons"     && need15b=false || true
        ckpt_done "$SAMPLE" "16_align_consensus"  && need15b=false || true
        if [[ "$need15b" == true && -f "$CONS_R1" ]]; then
            activate_tools fastqc
            local bg15b_log="${TMP}/bg_15b_fastqc_cons.log"
            bg_submit "FastQC consensus FASTQs" "$bg15b_log" \
                fastqc --quiet --threads 2 --outdir "$QC" "$CONS_R1" "$CONS_R2"
        fi

        step "[${SAMPLE}] Step 16 -- ${ALIGNER} mem (consensus) + samtools sort"
        if ckpt_done "$SAMPLE" "16_align_consensus"; then log "Step 16 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "16_align_consensus"
            activate_tools bwa
            log "[${SAMPLE}] Aligning consensus (${ALIGNER} ${ALIGNER_VERSION} mem -Y -K ${BWA_CHUNK} -t ${EFF_THREADS})..."
            align_and_sort "${EFF_THREADS}" "${EFF_SORT}" "${CONS_ALIGNED}" \
                "${TMP}/samtools_sort_cons" "${CONS_R1}" "${CONS_R2}" \
            || die "[${SAMPLE}] ${ALIGNER} mem (consensus) | samtools sort failed"
            check_output "$CONS_ALIGNED" "consensus aligned BAM"
            ckpt_mark "$SAMPLE" "16_align_consensus"
            # Wait for FastQC 15b before removing consensus FASTQs
            if [[ "$need15b" == true && ${#_BG_PIDS[@]} -gt 0 ]]; then
                if bg_wait_all --nonfatal; then
                    ckpt_mark "$SAMPLE" "15b_fastqc_cons"
                else
                    warn "[${SAMPLE}] FastQC consensus FASTQs (15b) failed (non-fatal)"
                fi
            fi
            do_intermediate_cleanup "step 15b+16" "$CONS_R1" "$CONS_R2"
        fi

        step "[${SAMPLE}] Step 17 -- picard MergeBamAlignment (consensus)"
        if ckpt_done "$SAMPLE" "17_merge_consensus"; then log "Step 17 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "17_merge_consensus"
            activate_tools picard
            run_tool "MergeBamAlignment (consensus)" \
                picard_common MergeBamAlignment \
                    VALIDATION_STRINGENCY=SILENT \
                    UNMAPPED="${CONS_UBAM_QS}" ALIGNED="${CONS_ALIGNED}" \
                    O="${CONS_MERGED}" R="${REFERENCE}" \
                    CLIP_ADAPTERS=false CREATE_INDEX=true \
                    EXPECTED_ORIENTATIONS=FR MAX_GAPS=-1 \
                    SORT_ORDER=coordinate ALIGNER_PROPER_PAIR_FLAGS=false \
                    ATTRIBUTES_TO_RETAIN=X0 \
                    ATTRIBUTES_TO_RETAIN=ZS ATTRIBUTES_TO_RETAIN=ZI \
                    ATTRIBUTES_TO_RETAIN=ZM ATTRIBUTES_TO_RETAIN=ZC \
                    ATTRIBUTES_TO_RETAIN=ZN \
                    ATTRIBUTES_TO_RETAIN=ad ATTRIBUTES_TO_RETAIN=bd \
                    ATTRIBUTES_TO_RETAIN=cd \
                    ATTRIBUTES_TO_RETAIN=ae ATTRIBUTES_TO_RETAIN=be \
                    ATTRIBUTES_TO_RETAIN=ce
            check_output "$CONS_MERGED" "consensus merged BAM"
            ckpt_mark "$SAMPLE" "17_merge_consensus"
            do_intermediate_cleanup "step 17" "$CONS_UBAM_QS" "$CONS_ALIGNED"
        fi

        step "[${SAMPLE}] Step 18 -- picard AddOrReplaceReadGroups -> ${FINAL_BAM}"
        if ckpt_done "$SAMPLE" "18_read_groups"; then log "Step 18 already done, skipping"
        else
            ckpt_clear "$SAMPLE" "18_read_groups"
            activate_tools picard
            run_tool "AddOrReplaceReadGroups" \
                picard_common AddOrReplaceReadGroups \
                    I="${CONS_MERGED}" O="${FINAL_BAM}" \
                    RGID="${SAMPLE}" RGLB="lib_${SAMPLE}" \
                    RGPL=ILLUMINA RGSM="${SAMPLE}" RGPU=NA \
                    CREATE_INDEX=true
            check_output "$FINAL_BAM" "final consensus BAM"
            ckpt_mark "$SAMPLE" "18_read_groups"
            do_intermediate_cleanup "step 18" "$CONS_MERGED"
        fi

    fi  # end consensus-only steps 14-18

    # ==========================================================================
    # STEPS 19 + 20 + [21] -- Post-final metrics [ALWAYS PARALLEL]
    # CollectHsMetrics (19), flagstat+idxstats (20), and optionally
    # ErrorRateByReadPosition post (21); all read FINAL_BAM read-only.
    # ==========================================================================
    local need19=true need20=true need21=false
    local need22a=true need22b=true need22c=true
    ckpt_done "$SAMPLE" "19_hs_metrics_post"        && need19=false  || true
    ckpt_done "$SAMPLE" "20_flagstat"               && need20=false  || true
    ckpt_done "$SAMPLE" "22a_aln_summary_final"     && need22a=false || true
    ckpt_done "$SAMPLE" "22b_insert_size_final"     && need22b=false || true
    ckpt_done "$SAMPLE" "22c_samtools_stats_final"  && need22c=false || true
    if [[ "$DO_ERROR_RATE" == true ]]; then
        need21=true
        ckpt_done "$SAMPLE" "21_error_rate_post" && need21=false || true
    fi

    local post_label="19+20+22abc"
    [[ "$DO_ERROR_RATE" == true ]] && post_label+=" +21"

    if [[ "$need19" == true || "$need20" == true \
          || "$need22a" == true || "$need22b" == true || "$need22c" == true \
          || ( "$DO_ERROR_RATE" == true && "$need21" == true ) ]]; then
        step "[${SAMPLE}] Steps ${post_label} -- post-final metrics [parallel]"

        local bg19_log="${TMP}/bg_19_hsmet.log"
        local bg20f_log="${TMP}/bg_20_flagstat.log"
        local bg20i_log="${TMP}/bg_20_idxstats.log"
        local bg21_log="${TMP}/bg_21_errrate_post.log"

        # Step 19: CollectHsMetrics post
        # All picard args captured into locals before fork to avoid subshell
        # scoping surprises; BAIT_INTERVALS and TARGET_INTERVALS are explicit
        # (no blank lines between continuation args -- v2.0.1 fix preserved).
        if [[ "$need19" == true ]]; then
            ckpt_clear "$SAMPLE" "19_hs_metrics_post"
            activate_tools picard
            local _ebrp="$EBROOTPICARD"
            local _jmem="$JAVA_MEM"
            local _ref="$REFERENCE"
            local _bait_il="$BAIT_INTERVAL_LIST"
            local _tgt_il="$TARGET_INTERVAL_LIST"
            local _qc="$QC"
            local _s="$SAMPLE"
            local _tmp="$TMP"
            log "  -> CollectHsMetrics post [background]"
            (
                java -Xmx"${_jmem}" -jar "${_ebrp}/picard.jar" \
                    CollectHsMetrics \
                    I="${FINAL_BAM}" \
                    O="${_qc}/${_s}_post.hs_metrics.txt" \
                    R="${_ref}" \
                    BAIT_INTERVALS="${_bait_il}" \
                    TARGET_INTERVALS="${_tgt_il}" \
                    PER_TARGET_COVERAGE="${_qc}/${_s}_post.per_target_coverage.txt" \
                    VALIDATION_STRINGENCY=SILENT \
                    TMP_DIR="${_tmp}" \
                    VERBOSITY=WARNING \
                    COVERAGE_CAP=100000
            ) >> "$bg19_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("CollectHsMetrics post"); _BG_LOGS+=("$bg19_log")
        fi

        # Step 20: flagstat + idxstats
        if [[ "$need20" == true ]]; then
            ckpt_clear "$SAMPLE" "20_flagstat"
            activate_tools samtools
            log "  -> samtools flagstat [background]"
            ( samtools flagstat "${FINAL_BAM}" > "${QC}/${SAMPLE}_final.flagstat.txt" ) \
                >> "$bg20f_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools flagstat"); _BG_LOGS+=("$bg20f_log")

            log "  -> samtools idxstats [background]"
            ( samtools idxstats "${FINAL_BAM}" > "${QC}/${SAMPLE}_final.idxstats.txt" ) \
                >> "$bg20i_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools idxstats"); _BG_LOGS+=("$bg20i_log")
        fi

        # Step 21: ErrorRateByReadPosition post
        if [[ "$DO_ERROR_RATE" == true && "$need21" == true ]]; then
            ckpt_clear "$SAMPLE" "21_error_rate_post"
            local _errpost_args=()
            for _v in "${SNP_VCF_LIST[@]}"; do _errpost_args+=("--variants" "$_v"); done
            local _mod_fgb_post="$MOD_FGBIO"
            local _base_mod_post="$BASE_MODULES"
            log "  -> ErrorRateByReadPosition post [background]"
            (
                set -euo pipefail
                module purge 2>/dev/null || true
                # shellcheck disable=SC2086
                [[ -n "$_base_mod_post" ]] && module load $_base_mod_post
                module load "$_mod_fgb_post"
                fgbio --tmp-dir="${TMP}" --log-level=Warning \
                    ErrorRateByReadPosition \
                    --input="${FINAL_BAM}" \
                    --output="${QC}/${SAMPLE}_post" \
                    --ref="${REFERENCE}" \
                    "${_errpost_args[@]}" \
                    --intervals="${TARGET_INTERVAL_LIST}"
            ) >> "$bg21_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("ErrorRateByReadPosition post"); _BG_LOGS+=("$bg21_log")
        fi

        # Steps 22a/22b/22c: metrics on FINAL_BAM (all background, all parallel)
        local bg22a_log="${TMP}/bg_22a_aln_final.log"
        local bg22b_log="${TMP}/bg_22b_ins_final.log"
        local bg22c_log="${TMP}/bg_22c_stats_final.log"

        if [[ "$need22a" == true ]]; then
            ckpt_clear "$SAMPLE" "22a_aln_summary_final"
            activate_tools picard
            local _ebrp22="$EBROOTPICARD"
            local _jmem22="$JAVA_MEM"
            local _ref22="$REFERENCE"
            local _qc22="$QC"
            local _s22="$SAMPLE"
            local _tmp22="$TMP"
            log "  -> CollectAlignmentSummaryMetrics final [background]"
            (
                java -Xmx"${_jmem22}" -jar "${_ebrp22}/picard.jar" \
                    CollectAlignmentSummaryMetrics \
                    I="${FINAL_BAM}" \
                    O="${_qc22}/${_s22}_final.alignment_summary_metrics.txt" \
                    R="${_ref22}" VALIDATION_STRINGENCY=LENIENT \
                    TMP_DIR="${_tmp22}" VERBOSITY=WARNING
            ) >> "$bg22a_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("AlignmentSummaryMetrics final"); _BG_LOGS+=("$bg22a_log")
        fi

        if [[ "$need22b" == true ]]; then
            ckpt_clear "$SAMPLE" "22b_insert_size_final"
            activate_tools picard
            local _ebrp22b="$EBROOTPICARD"
            local _jmem22b="$JAVA_MEM"
            local _qc22b="$QC"
            local _s22b="$SAMPLE"
            local _tmp22b="$TMP"
            log "  -> CollectInsertSizeMetrics final [background]"
            (
                load_r_module 2>/dev/null || true
                java -Xmx"${_jmem22b}" -jar "${_ebrp22b}/picard.jar" \
                    CollectInsertSizeMetrics \
                    I="${FINAL_BAM}" \
                    O="${_qc22b}/${_s22b}_final.insert_size_metrics.txt" \
                    H="${_qc22b}/${_s22b}_final.insert_size_histogram.pdf" \
                    TMP_DIR="${_tmp22b}" VERBOSITY=WARNING 2>&1 || \
                    printf "[WARN] InsertSizeMetrics final non-fatal\n"
            ) >> "$bg22b_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("InsertSizeMetrics final"); _BG_LOGS+=("$bg22b_log")
        fi

        if [[ "$need22c" == true ]]; then
            ckpt_clear "$SAMPLE" "22c_samtools_stats_final"
            local _mod_sam22="$MOD_SAMTOOLS"
            local _base_mod22="$BASE_MODULES"
            local _qc22c="$QC"
            local _s22c="$SAMPLE"
            log "  -> samtools stats final [background]"
            (
                set -euo pipefail
                module purge 2>/dev/null || true
                # shellcheck disable=SC2086
                [[ -n "$_base_mod22" ]] && module load $_base_mod22
                module load "$_mod_sam22"
                samtools stats "${FINAL_BAM}" > "${_qc22c}/${_s22c}_final.samtools_stats.txt"
            ) >> "$bg22c_log" 2>&1 &
            _BG_PIDS+=($!); _BG_NAMES+=("samtools stats final"); _BG_LOGS+=("$bg22c_log")
        fi

        local step19_ok=true step20_ok=true step21_ok=true
        local step22a_ok=true step22b_ok=true step22c_ok=true i
        for i in "${!_BG_PIDS[@]}"; do
            local pid="${_BG_PIDS[$i]}" name="${_BG_NAMES[$i]}" bg_log="${_BG_LOGS[$i]}"
            if wait "$pid"; then
                log "  [OK] ${name}"
            else
                warn "  ${name} FAILED (non-fatal)"
                case "$name" in
                    "CollectHsMetrics post")          step19_ok=false  ;;
                    "samtools flagstat"|"samtools idxstats") step20_ok=false ;;
                    "ErrorRateByReadPosition post")   step21_ok=false  ;;
                    "AlignmentSummaryMetrics final")  step22a_ok=false ;;
                    "InsertSizeMetrics final")        step22b_ok=false ;;
                    "samtools stats final")           step22c_ok=false ;;
                esac
            fi
            [[ -f "$bg_log" ]] && { cat "$bg_log" >> "${LOGFILE}"; rm -f "$bg_log"; }
        done
        _BG_PIDS=(); _BG_NAMES=(); _BG_LOGS=()

        if [[ "$step19_ok" == true && "$need19" == true ]]; then
            check_output "${QC}/${SAMPLE}_post.hs_metrics.txt" "post HsMetrics"
            ckpt_mark "$SAMPLE" "19_hs_metrics_post"
        fi
        if [[ "$step20_ok" == true && "$need20" == true ]]; then
            check_output "${QC}/${SAMPLE}_final.flagstat.txt"  "samtools flagstat"
            check_output "${QC}/${SAMPLE}_final.idxstats.txt" "samtools idxstats"
            ckpt_mark "$SAMPLE" "20_flagstat"
        fi
        if [[ "$DO_ERROR_RATE" == true && "$need21" == true ]]; then
            if [[ "$step21_ok" == true ]]; then
                local _ep21_out="${QC}/${SAMPLE}_post.error_rate_by_read_position.txt"
                if [[ -f "$_ep21_out" && -s "$_ep21_out" ]]; then
                    ckpt_mark "$SAMPLE" "21_error_rate_post"
                else
                    warn "[${SAMPLE}] ErrorRateByReadPosition post: output missing (non-fatal)"
                fi
            else
                warn "[${SAMPLE}] ErrorRateByReadPosition post failed (non-fatal)"
            fi
        fi
        if [[ "$step22a_ok" == true && "$need22a" == true ]]; then
            check_output "${QC}/${SAMPLE}_final.alignment_summary_metrics.txt" \
                         "AlignmentSummaryMetrics final" && \
            ckpt_mark "$SAMPLE" "22a_aln_summary_final" || \
            warn "[${SAMPLE}] AlignmentSummaryMetrics final: output missing (non-fatal)"
        fi
        if [[ "$step22b_ok" == true && "$need22b" == true ]]; then
            [[ -f "${QC}/${SAMPLE}_final.insert_size_metrics.txt" ]] \
                && ckpt_mark "$SAMPLE" "22b_insert_size_final" \
                || warn "[${SAMPLE}] InsertSizeMetrics final: output missing (non-fatal)"
        fi
        if [[ "$step22c_ok" == true && "$need22c" == true ]]; then
            check_output "${QC}/${SAMPLE}_final.samtools_stats.txt" \
                         "samtools stats final" && \
            ckpt_mark "$SAMPLE" "22c_samtools_stats_final" || \
            warn "[${SAMPLE}] samtools stats final: output missing (non-fatal)"
        fi
    else
        log "[${SAMPLE}] Steps ${post_label} -- already done"
    fi

    # ==========================================================================
    # STEP 24 -- final-BAM diagnostics (v2.0.16, both modes, QC only, never fatal)
    # Read-only pass over FINAL_BAM, so it sits before step 23 (--vcr-only removes the full BAM there).
    # ==========================================================================
    bam_diag_step "$SAMPLE" "$FINAL_BAM" "$QC" "$TMP" "$EFF_THREADS" || true

    # ==========================================================================
    # STEP 23 -- optional variant-calling-ready BAM (v2.0.13)
    # After all QC on the full BAM, so --vcr-only can safely remove it.
    # ==========================================================================
    local DELIVERED_BAM="${FINAL_BAM}"
    if [[ "$DO_VCR" == true ]]; then
        vcr_step "$SAMPLE" "$FINAL_BAM" "$QC" "$TMP" "$EFF_THREADS"
        if [[ ! -e "$FINAL_BAM" && -s "${FINAL_BAM%.bam}.vcr.bam" ]]; then
            DELIVERED_BAM="${FINAL_BAM%.bam}.vcr.bam"
        fi
    fi

    if [[ "$DO_CLEANUP" == true ]]; then
        log "[${SAMPLE}] Removing entire tmp directory: ${TMP}"
        rm -rf "${TMP}"
    fi

    step "[${SAMPLE}] COMPLETE -- ${DELIVERED_BAM}"
}

# ==============================================================================
# MULTIQC CONFIG GENERATOR
# Writes {output-dir}/qc/multiqc_config.yaml before MultiQC runs.
# Sets title/author, cleans stage suffixes from sample names, configures
# module-specific settings. MultiQC auto-discovers this file when it lives
# in the search directory.
# ==============================================================================
generate_multiqc_config() {
    local cfg="${OUTPUT_DIR}/qc/multiqc_config.yaml"
    log "Generating MultiQC config: ${cfg}"

    # Build a safe single-line run-info string (no newlines, no special YAML chars)
    local _run_info
    # v2.0.16: endsweep = the tolerance of step 13E in bp, or off (consensus mode, --umi-edits 0, --no-end-sweep)
    local _sweep_info="off"
    if _endsweep_on; then _sweep_info="${END_TOLERANCE}bp-${DEDUP_STRANDS}"; fi
    _run_info="mode=${PIPELINE_MODE} aligner=${ALIGNER}-${ALIGNER_VERSION} bqsr=${DO_BQSR} error_rate=${DO_ERROR_RATE} vcr=${DO_VCR} endsweep=${_sweep_info} started=${SCRIPT_START} out=${OUTPUT_DIR}"

    # NOTE: stage suffixes (_pre, _aligned, _final) are intentionally NOT listed
    # in extra_fn_clean_exts. Keeping them means MultiQC shows e.g.
    # "105689-001-001_1_pre" vs "105689-001-001_1_final", making it clear at
    # which pipeline step each metric was collected.
    # Only file-type descriptors that carry no step information are stripped.
    cat > "$cfg" <<MQCEOF
title: "Twist UMI Pipeline v${SCRIPT_VERSION} - QC Report"
subtitle: "Author: ${SCRIPT_AUTHOR}"
report_comment: "Run: ${_PIPELINE_CMD} | ${_run_info}"

# TOP-LEVEL: force ALL modules (picard, cutadapt, etc.) to derive sample
# names from the physical filename rather than from file content.
# Picard modules normally read the SAMPLE column (= SM read group tag =
# bare {SAMPLE}). Cutadapt reads the input filepath from inside the JSON.
# With use_filename_as_sample_name: true, both use the QC file on disk.
# Our files are named {SAMPLE}_{stage}.{type}.{ext}; after
# extra_fn_clean_exts strips .{type}, the result is always {SAMPLE}_{stage}.
use_filename_as_sample_name: true

extra_fn_clean_exts:
  - ".hs_metrics"
  - ".per_target_coverage"
  - ".alignment_summary_metrics"
  - ".insert_size_metrics"
  - ".insert_size_histogram"
  - ".samtools_stats"
  - ".flagstat"
  - ".idxstats"
  - ".cutadapt"
  - ".markdup_metrics"
  - ".family_size_histogram"
  - ".error_rate_by_read_position"
  - ".bqsr_recal"

picard_config:
  general_stats_cols:
    - MEAN_COVERAGE
    - PCT_TARGET_BASES_20X
    - PCT_TARGET_BASES_50X
    - PCT_TARGET_BASES_100X
    - FOLD_ENRICHMENT
    - PCT_USABLE_BASES_ON_TARGET

samtools_config:
  general_stats:
    - percentage_aligned

fastqc_config:
  status_checks: true

MQCEOF
    log "[OK] MultiQC config written"
}

# ==============================================================================
# MAIN
# ==============================================================================
main() {
    # Capture full invocation command before parse_args consumes $@
    # Use printf to join args with spaces regardless of IFS (which is \n\t globally).
    _PIPELINE_CMD="$(basename "$0") $(printf '%s ' "$@")"
    parse_args "$@"

    mkdir -p "${OUTPUT_DIR}" "${OUTPUT_DIR}/logs" "${OUTPUT_DIR}/tmp" "${OUTPUT_DIR}/qc"
    LOGFILE="${OUTPUT_DIR}/logs/pipeline_$(date '+%Y%m%d_%H%M%S').log"
    # v2.0.17: one run per output directory, taken before anything is written to tmp/, .checkpoints/ or qc/
    acquire_output_lock
    CHECKPOINT_BASE="${OUTPUT_DIR}/.checkpoints"
    mkdir -p "$CHECKPOINT_BASE"

    # Rename SLURM log files to include the output directory name.
    # mv uses the rename() syscall: changes the directory entry, not the inode.
    # SLURM holds the log files open by file descriptor; after mv, it continues
    # writing to the same inode under the new name. No extra files are created.
    if [[ -n "${SLURM_JOB_ID:-}" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
        local _outname; _outname="$(basename "${OUTPUT_DIR}")"
        local _jobname="${SLURM_JOB_NAME:-twist_umi_preprocess}"
        local _old_out="${SLURM_SUBMIT_DIR}/${_jobname}_${SLURM_JOB_ID}.out"
        local _old_err="${SLURM_SUBMIT_DIR}/${_jobname}_${SLURM_JOB_ID}.err"
        local _new_out="${SLURM_SUBMIT_DIR}/${_jobname}_${_outname}_${SLURM_JOB_ID}.out"
        local _new_err="${SLURM_SUBMIT_DIR}/${_jobname}_${_outname}_${SLURM_JOB_ID}.err"
        [[ -f "$_old_out" && ! -f "$_new_out" ]] \
            && mv "$_old_out" "$_new_out" 2>/dev/null || true
        [[ -f "$_old_err" && ! -f "$_new_err" ]] \
            && mv "$_old_err" "$_new_err" 2>/dev/null || true
        [[ -f "$_new_out" ]] && log "SLURM logs renamed: ${_new_out%.*}.{out,err}"
    fi

    derive_java_mem

    step "Twist UMI Preprocessing Pipeline  v${SCRIPT_VERSION}"
    log "Started   : ${SCRIPT_START}"
    log "Script    : ${SCRIPT_DIR}/${SCRIPT_NAME}"
    log "PID       : $$   |  SLURM_JOB_ID: ${SLURM_JOB_ID:-N/A}"
    log "Log file  : ${LOGFILE}"

    # validate_inputs() resolves DO_BQSR, SNP_VCF_LIST, and VCF sharing.
    # The configuration block below MUST run after validate_inputs() so that
    # all derived flags (BQSR=true, SNP VCF counts) are correctly reported.
    validate_inputs

    # v2.0.13: the module system must work before the aligner can be resolved
    # (bwa-mem2 module detection, index check). Resolved ONCE here in the parent
    # shell; every sample subshell inherits ALIGNER / ALIGNER_CMD / ALIGNER_MODULE.
    init_modules
    resolve_aligner

    log ""
    log "=== CONFIGURATION ==="
    log "  Input dir              : ${INPUT_DIR}$( [[ "$INPUT_DIR_MISSING" == true ]] && printf '  (NOT FOUND: no sample needs its raw FASTQs)' )"
    log "  Output dir             : ${OUTPUT_DIR}"
    log "  Sample sheet           : ${SAMPLE_SHEET}"
    log "  Reference              : ${REFERENCE}"
    log "  Target BED             : ${TARGET_BED}"
    log "  Bait BED               : ${BAIT_BED:-[same as target]}"
    log "  Pipeline mode          : ${PIPELINE_MODE}"
  log "  UMI mode               : ${UMI_MODE}$(  [[ "$UMI_MODE" == auto ]] && printf " (auto-detect at step 06)" )"
  log "  Read structure         : ${READ_STRUCTURE}  (inline UMI mode only)"
    log "  Error rate analysis    : ${DO_ERROR_RATE}"
    log "  Threads (total)        : ${THREADS}"
    local _eff=$(( THREADS / PARALLEL_SAMPLES ))
    _eff=$(( _eff < 1 ? 1 : _eff ))
    log "  Threads/sample         : ${_eff}  (align=${_eff}, sort=$(( _eff/2 < 10 ? _eff/2 : 10 )), consensus=$(( _eff < 8 ? _eff : 8 )))"
    log "  Parallel samples       : ${PARALLEL_SAMPLES}"
    log "  Background QC          : ${DO_BG_QC}"
    log "  Java heap              : ${JAVA_MEM}"
    log "  BQSR                   : ${DO_BQSR}$(  [[ "$DO_BQSR"       == true ]] && printf " (%d VCF(s))" "${#KNOWN_SITES_LIST[@]}" )"
    log "  SNP VCFs (error rate)  : $( [[ "$DO_ERROR_RATE" == true ]] && printf "%d VCF(s)" "${#SNP_VCF_LIST[@]}" || printf "N/A" )"
    log "  Min reads              : ${MIN_READS}"
    log "  Aligner                : ${ALIGNER} ${ALIGNER_VERSION}  (${ALIGNER_REASON})"
    log "  Aligner -K chunk       : ${BWA_CHUNK}"
    log "  GroupReadsByUmi MAPQ   : ${GROUP_MIN_MAPQ}  (consensus mode only; --group-min-mapq)"
    log "  UMI edits (--umi-edits): ${GROUP_EDITS}$( [[ "$PIPELINE_MODE" == "dedup" ]] && { (( GROUP_EDITS > 0 )) && printf "  (dedup: fgbio-grouped, ONE UMI per family, then picard)" || printf "  (dedup: exact UMI match, as v2.0.13)"; } || printf "  (consensus: fgbio GroupReadsByUmi --edits)" )"
    log "  Dedup strands          : ${DEDUP_STRANDS}  (dedup mode; collapse = picard DUPLEX_UMI=true)"
    log "  VCR BAM (step 23)      : ${DO_VCR}$( [[ "$DO_VCR" == true ]] && printf "  (drop=%s, min MAPQ=%s, keep full BAM=%s)" "$VCR_DROP" "$VCR_MIN_MAPQ" "$( [[ "$VCR_ONLY" == true ]] && echo no || echo yes )" )"
    local _g13="off" _gvcr="off"
    if   [[ "$PIPELINE_MODE" != "dedup" ]];     then _g13="n/a (consensus mode)"
    elif (( GROUP_EDITS == 0 ));                then _g13="n/a (--umi-edits 0: exact UMI, as v2.0.13)"
    elif [[ "$DEDUP_PROPER_PAIR" == true ]];    then _g13="ON: $(_pp_gate_text)"
    fi
    if   [[ "$DO_VCR" != true ]];               then _gvcr="n/a (no --vcr)"
    elif [[ "$VCR_PROPER_PAIR" == true ]];      then _gvcr="ON: $(_pp_gate_text)"
    fi
    log "  Proper-pair gate 13D   : ${_g13}   (--dedup-proper-pair / --no-dedup-proper-pair)"
    log "  Proper-pair gate VCR   : ${_gvcr}   (--vcr-proper-pair / --no-vcr-proper-pair)"
    log "  Max insert (--max-insert): ${MAX_INSERT} bp$( (( MAX_INSERT == 0 )) && printf '  (0 = flag 0x2 only)' )"
    local _e13="off ($(_endsweep_off_reason))"
    if   [[ "$PIPELINE_MODE" != "dedup" ]]; then _e13="n/a (consensus mode)"
    elif (( GROUP_EDITS == 0 ));            then _e13="n/a (--umi-edits 0: exact UMI, as v2.0.13)"
    elif _endsweep_on;                      then _e13="ON: same UMI pair + both unclipped 5' ends within ${END_TOLERANCE} bp = one molecule (strands: ${DEDUP_STRANDS})"
    fi
    log "  End-tolerant sweep 13E : ${_e13}   (--end-tolerance / --no-end-sweep)"
    log "  Cleanup tmp (end)      : ${DO_CLEANUP}"
    log "  Cleanup intermediate   : ${DO_INTERMEDIATE_CLEANUP}"
    log "  Force re-run           : ${FORCE}"
    log "  Run files              : $( if [[ "$RUN_FILES_ONLY" == true ]]; then echo "ONLY (--run-files-only: flowchart + MultiQC config, no samples)"; elif [[ "$NO_RUN_FILES" == true ]]; then echo "no (--no-run-files: flowchart and MultiQC are made for the whole run elsewhere)"; else echo "yes (flowchart, MultiQC config + report)"; fi )"
    log "  Stop after             : $( if [[ -n "$STOP_AFTER" ]]; then echo "step ${STOP_AFTER} (--stop-after: one stage; a later run continues from the checkpoints)"; else echo "no (all steps)"; fi )"
    log "  Author                 : ${SCRIPT_AUTHOR}"
    log "  Command                : ${_PIPELINE_CMD}"
    log "  Module BWA             : ${MOD_BWA}"
    log "  Module bwa-mem2        : ${MOD_BWAMEM2:-[auto-detect / PATH]}   binary: ${BWAMEM2_BIN:-[none]}"
    log "  Module SAMtools        : ${MOD_SAMTOOLS}"
    log "  Module FastQC          : ${MOD_FASTQC}"
    log "  Module cutadapt        : ${MOD_CUTADAPT}"
    log "  Module picard          : ${MOD_PICARD}"
    log "  Module fgbio           : ${MOD_FGBIO}"
    log "  Module GATK            : ${MOD_GATK}"
    log "  Module MultiQC         : ${MOD_MULTIQC}"
    log "  Module R               : ${MOD_R:-[not configured]}"
    log "====================="

    # v2.0.18: only the files that describe the whole run. They need the options, the module names and the
    # resolved aligner, nothing from the checks, self-tests or interval lists below.
    if [[ "$RUN_FILES_ONLY" == true ]]; then
        generate_flowchart
        generate_multiqc_config
        step "RUN FILES DONE"
        log "Flowchart : ${OUTPUT_DIR}/pipeline_flowchart.html"
        log "MultiQC   : config ${OUTPUT_DIR}/qc/multiqc_config.yaml (no report: --run-files-only)"
        log "Log       : ${LOGFILE}"
        return 0
    fi

    check_ram
    probe_modules

    # v2.0.15: proper-pair gate. Check once, with the samtools module the samples will use, that
    # '-f 2 -e tlen...' does what is intended (the -e filter expressions need samtools >= 1.12).
    if [[ "$DO_VCR" == true && "$VCR_PROPER_PAIR" == true ]] \
       || { [[ "$PIPELINE_MODE" == "dedup" ]] && (( GROUP_EDITS > 0 )) && [[ "$DEDUP_PROPER_PAIR" == true ]]; }; then
        _LAST_TOOLSET=""; activate_tools samtools
        pp_gate_selftest
        { module purge 2>/dev/null || true; } >> "${LOGFILE:-/dev/null}" 2>&1
        set -euo pipefail; _LAST_TOOLSET=""
    fi

    # v2.0.14: UMI-tolerant duplicate marking. The awk helper is written and tested, and the
    # fgbio options are probed, ONCE here (parent shell); the sample subshells inherit them.
    if [[ "$PIPELINE_MODE" == "dedup" ]] && (( GROUP_EDITS > 0 )); then
        write_umi_canon_awk
        umi_canon_selftest
        probe_fgbio_features
    fi

    # v2.0.16: the awk programs of step 13E are written once here (the step-24 diagnostics of BOTH modes use the
    # scan program too); the self-test with this node's awk and sort runs only when the sweep is on.
    write_end_sweep_awk
    if _endsweep_on; then end_sweep_selftest; fi

    check_disk_space "$OUTPUT_DIR" 150
    prepare_interval_lists
    if [[ "$NO_RUN_FILES" != true ]]; then generate_flowchart; fi

    mapfile -t SAMPLES < <(
        tr -d '\r' < "$SAMPLE_SHEET" \
        | grep -v '^[[:space:]]*$' \
        | grep -v '^[[:space:]]*#'
    )
    [[ ${#SAMPLES[@]} -gt 0 ]] || die "No samples found in ${SAMPLE_SHEET}"
    log "Samples to process (${#SAMPLES[@]}), parallel limit: ${PARALLEL_SAMPLES}"
    for s in "${SAMPLES[@]}"; do log "  - ${s}"; done

    local _threads_per_sample=$(( THREADS / PARALLEL_SAMPLES ))
    _threads_per_sample=$(( _threads_per_sample < 1 ? 1 : _threads_per_sample ))

    declare -a _POOL_PIDS=()
    declare -a _POOL_NAMES=()
    declare -a _POOL_LOGS=()
    declare -a FAILED_SAMPLES=()

    _pool_harvest() {
        local new_pids=() new_names=() new_logs=() i
        for i in "${!_POOL_PIDS[@]}"; do
            local pid="${_POOL_PIDS[$i]}" name="${_POOL_NAMES[$i]}" slog="${_POOL_LOGS[$i]}"
            if kill -0 "$pid" 2>/dev/null; then
                new_pids+=("$pid"); new_names+=("$name"); new_logs+=("$slog")
            else
                local rc=0; wait "$pid" || rc=$?
                [[ -f "$slog" ]] && cat "$slog" >> "$LOGFILE"
                if [[ $rc -eq 0 ]]; then log "[OK] Sample ${name} -- SUCCESS"
                else error "[FAIL] Sample ${name} -- FAILED"; FAILED_SAMPLES+=("$name"); fi
            fi
        done
        _POOL_PIDS=("${new_pids[@]+"${new_pids[@]}"}")
        _POOL_NAMES=("${new_names[@]+"${new_names[@]}"}")
        _POOL_LOGS=("${new_logs[@]+"${new_logs[@]}"}")
    }

    for SAMPLE in "${SAMPLES[@]}"; do
        while [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]]; do
            _pool_harvest
            [[ ${#_POOL_PIDS[@]} -ge $PARALLEL_SAMPLES ]] && sleep 0.5
        done

        local s_log="${OUTPUT_DIR}/logs/${SAMPLE}_$(date '+%Y%m%d_%H%M%S').log"
        log ">>> Launching sample: ${SAMPLE}  (${_threads_per_sample} threads)"

        (
            set -euo pipefail
            LOGFILE="$s_log"
            PARALLEL_SAMPLES=1
            THREADS="$_threads_per_sample"
            _LAST_TOOLSET=""
            process_sample "$SAMPLE"
        ) &

        _POOL_PIDS+=($!)
        _POOL_NAMES+=("$SAMPLE")
        _POOL_LOGS+=("$s_log")
    done

    while [[ ${#_POOL_PIDS[@]} -gt 0 ]]; do
        _pool_harvest
        [[ ${#_POOL_PIDS[@]} -gt 0 ]] && sleep 0.5
    done

    # -- MultiQC ---------------------------------------------------------------
    if [[ "$NO_RUN_FILES" != true ]]; then
        generate_multiqc_config
        step "MultiQC -- aggregating QC reports"
        _LAST_TOOLSET=""
        activate_tools multiqc
        if multiqc \
                --outdir "${OUTPUT_DIR}/qc" \
                --filename "multiqc_report" \
                --config "${OUTPUT_DIR}/qc/multiqc_config.yaml" \
                --force \
                "${OUTPUT_DIR}/qc" \
                >> "${LOGFILE}" 2>&1; then
            log "[OK] MultiQC: ${OUTPUT_DIR}/qc/multiqc_report.html"
        else
            warn "MultiQC non-zero exit -- report may be incomplete."
        fi
    fi

    step "PIPELINE SUMMARY"
    log "Finished  : $(date '+%Y-%m-%dT%H:%M:%S')"
    log "Output    : ${OUTPUT_DIR}"
    if [[ -n "$STOP_AFTER" ]]; then
        log "Final BAMs: not yet (--stop-after ${STOP_AFTER}); a run without --stop-after continues from the checkpoints"
    elif [[ "$PIPELINE_MODE" == "consensus" ]]; then
        log "Final BAMs: ${OUTPUT_DIR}/*.consensus.bam"
    else
        log "Final BAMs: ${OUTPUT_DIR}/*.dedup.bam"
    fi
    if [[ "$DO_VCR" == true && -z "$STOP_AFTER" ]]; then
        log "VCR BAMs  : ${OUTPUT_DIR}/*.${PIPELINE_MODE}.vcr.bam$( [[ "$VCR_ONLY" == true ]] && printf '  (--vcr-only: full BAMs removed where verified)' )"
    fi
    if [[ "$NO_RUN_FILES" == true ]]; then
        log "MultiQC   : not made here (--no-run-files); the QC files are in ${OUTPUT_DIR}/qc"
        log "Flowchart : not made here (--no-run-files)"
    else
        log "MultiQC   : ${OUTPUT_DIR}/qc/multiqc_report.html"
        log "Flowchart : ${OUTPUT_DIR}/pipeline_flowchart.html"
    fi
    log "Log       : ${LOGFILE}"

    if [[ ${#FAILED_SAMPLES[@]} -gt 0 ]]; then
        error "FAILED samples (${#FAILED_SAMPLES[@]}): ${FAILED_SAMPLES[*]}"
        exit 1
    fi
    if [[ -n "$STOP_AFTER" ]]; then
        log "All ${#SAMPLES[@]} sample(s) completed up to and including step ${STOP_AFTER} (--stop-after)."
    else
        log "All ${#SAMPLES[@]} sample(s) completed successfully."
    fi
}

main "$@"
