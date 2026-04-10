# Twist UMI Preprocessing Pipeline

A Slurm-friendly Bash pipeline for processing demultiplexed paired-end Twist Bioscience UMI FASTQs into either:

* a **consensus BAM** using `fgbio`, or
* a **UMI-aware deduplicated BAM** using `picard MarkDuplicates`.

The pipeline is designed for **PE150 FASTQ.gz** input and follows the general backbone described in **Twist Bioscience Tech Note DOC-001337 REV 1.0**. It includes per-sample parallelisation, checkpointing, optional BQSR, optional error-rate analysis, MultiQC aggregation, and automatic generation of a per-run flowchart.
#      
This pipeline was developed to standardize and automate preprocessing of Twist Bioscience UMI-based paired-end sequencing data before downstream analysis. It converts raw demultiplexed FASTQ files into analysis-ready BAM files while preserving UMI information, applying adapter trimming and alignment, and producing extensive quality-control output along the way. Depending on the selected mode, it can either generate duplex consensus reads for maximal error suppression or perform UMI-aware deduplication for a simpler analysis workflow.

The script is designed for reproducible use on Slurm-based HPC systems and is intentionally defensive: it validates inputs, checks reference and VCF indexes, estimates memory usage, supports checkpointed reruns, and produces detailed logs and run summaries. In addition, it generates a per-run flowchart so that every execution is self-documenting and easy to review later.

---

## What this pipeline does

For each sample, the pipeline performs the following high-level workflow:

1. finds matching R1/R2 FASTQs across lanes,
2. merges lanes,
3. runs raw-read QC,
4. trims adapters,
5. runs trimmed-read QC,
6. converts reads to an unaligned BAM,
7. copies UMI information into the `RX` tag,
8. realigns reads to the reference,
9. computes metrics and coverage QC,
10. either calls duplex consensus reads **or** performs UMI-aware deduplication,
11. completes post-processing QC,
12. aggregates reports with MultiQC,
13. writes a run-specific flowchart (`.md` and `.html`).

The script is built to be restarted safely using checkpoints, and can resume incomplete runs without recomputing completed steps unless `--force` is used.

---

## Versions

Current script version: **v2.0.2**

### Notable changes in v2.0.2

* Configuration is now logged **after** input validation, so derived flags such as BQSR and shared VCF lists are shown correctly.
* GATK `--verbosity` is applied at the tool level where required.
* In `dedup` mode, `picard MarkDuplicates` now uses `REMOVE_DUPLICATES=true`, so duplicates are physically removed from the final BAM.

### Preserved changes from v2.0.1 and v2.0.0

* `--mode consensus|dedup`
* optional `fgbio ErrorRateByReadPosition`
* optional BQSR with known-sites VCFs
* VCF sharing between BQSR and error-rate analysis
* background QC mode (`--bg-qc`)
* per-run flowchart generation
* RAM estimation and resource warnings
* self-contained HTML flowchart output

---

## Output modes

### 1) `consensus`

This is the classic duplex UMI workflow:

* group reads by UMI with `fgbio GroupReadsByUmi`
* generate duplex consensus reads with `fgbio CallDuplexConsensusReads`
* convert consensus BAM back to FASTQ
* realign consensus reads to the reference
* merge alignments back into an analysis-ready BAM
* add read groups and write the final `*.consensus.bam`

This mode also produces UMI-family size histograms.

### 2) `dedup`

This is a simplified UMI-aware deduplication path:

* align the pre-consensus BAM
* run `picard MarkDuplicates` with UMI-aware settings
* remove duplicate reads from the final BAM
* write the final `*.dedup.bam`

This mode is useful when you want UMI-aware collapsing without full duplex consensus calling.

---

## Requirements

The script is written for an HPC environment with **Slurm** and **Lmod**.

### Core requirements

* Bash 4+
* Slurm (`sbatch` support is expected)
* Lmod/module system
* GNU coreutils and standard Unix tools
* `bwa`
* `samtools`
* `FastQC`
* `cutadapt`
* `picard`
* `fgbio`
* `GATK`
* `MultiQC`
* `R` (optional, used for some Picard histogram/PDF steps)

### Default module names used by the script

These can be overridden with command-line options:

* `BWA/0.7.17-GCCcore-11.3.0`
* `SAMtools/1.17-GCCcore-11.3.0`
* `FastQC/0.12.1-Java-11-LTS`
* `cutadapt/4.2-GCCcore-11.3.0`
* `picard/2.27.5-Java-15`
* `fgbio/2.2.1-Java-8`
* `GATK/4.3.0.0-GCCcore-11.3.0-Java-11`
* `multiqc/1.22.3-GCCcore-11.3.0`
* `R/4.4.2-foss-2022a-bare`

---

## Required input files

You must provide:

* `--input-dir` : directory containing demultiplexed FASTQ.gz files
* `--output-dir`: destination directory for results
* `--sample-sheet`: plain text file with one sample ID per line
* `--reference`: reference FASTA
* `--target-bed`: target regions BED file

### Reference index files required

The script validates that the following exist:

* `REFERENCE.fai`
* `REFERENCE.dict` (or the matching `.dict` alongside `.fa` / `.fasta`)
* BWA index files, especially `.bwt`

### Optional bait BED

If `--bait-bed` is not supplied, the target BED is reused as a bait proxy.

### FASTQ naming convention

The script searches the input directory for files matching the pattern:

* `*_{SAMPLE}_*_R1.fastq.gz`
* `*_{SAMPLE}_*_R2.fastq.gz`

where `{SAMPLE}` is a sample ID from the sample sheet.

Lanes are merged automatically, and R1/R2 counts must match.

---

## Sample sheet format

The sample sheet is simple:

```text
sampleA
sampleB
sampleC
```

Rules:

* one sample ID per line
* blank lines are ignored
* lines starting with `#` are ignored
* sample IDs must match the FASTQ naming convention in `--input-dir`

---

## Quick start

### Consensus mode

```bash
sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
  twist_umi_preprocess_v2.0.2.sh \
  --input-dir /path/to/fastqs \
  --output-dir ./out \
  --sample-sheet samples.txt \
  --reference hg38.fasta \
  --target-bed panel.bed \
  --parallel-samples 6 \
  --bg-qc \
  --cleanup-intermediate \
  --mode consensus
```

### Dedup mode with BQSR and error-rate analysis

```bash
sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
  twist_umi_preprocess_v2.0.2.sh \
  --input-dir /path/to/fastqs \
  --output-dir ./out \
  --sample-sheet samples.txt \
  --reference hg38.fasta \
  --target-bed panel.bed \
  --mode dedup \
  --bqsr \
  --error-rate \
  --snp-vcf /path/to/dbsnp.vcf.gz
```

### Dedup mode using `--known-sites` to auto-enable BQSR

```bash
sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
  twist_umi_preprocess_v2.0.2.sh \
  --input-dir /path/to/fastqs \
  --output-dir ./out \
  --sample-sheet samples.txt \
  --reference hg38.fasta \
  --target-bed panel.bed \
  --mode dedup \
  --error-rate \
  --known-sites /path/to/dbsnp.vcf.gz
```

---

## Command-line options

### Required

* `--input-dir DIR`
* `--output-dir DIR`
* `--sample-sheet FILE`
* `--reference FILE`
* `--target-bed FILE`

### Mode selection

* `--mode consensus`
* `--mode dedup`

### Optional analysis inputs

* `--bait-bed FILE`
* `--known-sites FILE` : one or more known-sites VCFs for BQSR
* `--snp-vcf FILE` : one or more SNP VCFs for `ErrorRateByReadPosition`

### Optional flags

* `--bqsr` : enable BQSR explicitly
* `--error-rate` : run `fgbio ErrorRateByReadPosition`
* `--parallel-samples N` : number of samples to process concurrently
* `--bg-qc` : run QC/metrics steps in the background where possible
* `--threads INT` : total CPU threads for the run
* `--java-mem STR` : JVM heap, for example `12g`
* `--min-reads STR` : `fgbio CallDuplexConsensusReads` min-reads string, default `2 1 1`
* `--bwa-chunk INT` : `bwa mem -K` chunk size
* `--cleanup` : remove each sample’s temporary directory at the end of successful processing
* `--cleanup-intermediate` : remove large intermediates as soon as they are no longer needed
* `--force` : ignore checkpoints and re-run everything
* `--base-modules STR` : modules to load before the pipeline modules

### Module overrides

* `--mod-bwa`
* `--mod-samtools`
* `--mod-fastqc`
* `--mod-cutadapt`
* `--mod-picard`
* `--mod-fgbio`
* `--mod-gatk`
* `--mod-multiqc`
* `--mod-r`

### Help

* `--help` or `-h`

---

## VCF sharing logic

The script supports reusing the same VCF list for BQSR and error-rate analysis.

### Examples

* `--known-sites` can automatically enable BQSR.
* If BQSR is enabled but no `--known-sites` are provided, the script will use the `--snp-vcf` list as known-sites.
* If `--error-rate` is enabled but no `--snp-vcf` are provided, the script will use the `--known-sites` list as SNP VCFs.

This reduces duplicated command lines when the same dbSNP set is used for both tasks.

---

## Pipeline overview

The pipeline has a fixed step structure. Some steps are optional or mode-dependent.

### Steps 01–10: shared preprocessing

1. **Merge FASTQ lanes**
2. **FastQC on raw reads**
3. **Trim adapters with cutadapt**
4. **FastQC on trimmed reads**
5. **Convert trimmed FASTQ to unaligned BAM** with Picard `FastqToSam`
6. **Copy UMI from read name to `RX` tag** with `fgbio CopyUmiFromReadName`
7. **Convert UMI-tagged BAM back to FASTQ** with Picard `SamToFastq`
8. **Align with `bwa mem` and sort** with `samtools sort`
9. **Merge alignment back with unmapped data** using Picard `MergeBamAlignment`
10. **Add / update read groups** with Picard `AddOrReplaceReadGroups`

### Steps 11–13/13D: pre-consensus QC and UMI handling

11. **Picard CollectHsMetrics** on the pre-consensus BAM
12. **Picard CollectAlignmentSummaryMetrics** and **CollectInsertSizeMetrics**
    12b. **fgbio ErrorRateByReadPosition** before UMI collapsing, if enabled
13. In `consensus` mode: **fgbio GroupReadsByUmi**
    13D. In `dedup` mode: **Picard MarkDuplicates** with UMI-aware settings

### Steps 14–18: consensus mode only

14. **fgbio CallDuplexConsensusReads**
15. **Picard SamToFastq** from consensus BAM
16. **bwa mem** alignment of consensus reads and sort
17. **Picard MergeBamAlignment** for consensus alignments
18. **Picard AddOrReplaceReadGroups** to create the final `*.consensus.bam`

### Steps 19–21: shared post-processing QC

19. **Picard CollectHsMetrics** on final BAM
20. **samtools flagstat** and **samtools idxstats**
21. **fgbio ErrorRateByReadPosition** after processing, if enabled

---

## Output files

All outputs are written below `--output-dir`.

### Top-level outputs

* `*.consensus.bam` or `*.dedup.bam`
* `pipeline_flowchart.md`
* `pipeline_flowchart.html`
* `qc/multiqc_report.html`
* `logs/pipeline_YYYYMMDD_HHMMSS.log`
* `.checkpoints/`

### Directory layout

```text
output-dir/
├── logs/
│   ├── pipeline_YYYYMMDD_HHMMSS.log
│   └── SAMPLE_YYYYMMDD_HHMMSS.log
├── qc/
│   ├── SAMPLE/
│   │   ├── *.hs_metrics_pre.txt
│   │   ├── *.hs_metrics_post.txt
│   │   ├── *.alignment_summary_metrics.txt
│   │   ├── *.insert_size_metrics.txt
│   │   ├── *.insert_size_histogram.pdf
│   │   ├── *.family_size_histogram.txt
│   │   ├── *.markdup_metrics.txt
│   │   ├── *.samtools_stats.txt
│   │   ├── *.flagstat.txt
│   │   ├── *.idxstats.txt
│   │   ├── *.cutadapt.json
│   │   ├── *_fastqc.html / *_fastqc.zip
│   │   └── *.error_rate_by_read_position.txt
│   └── multiqc_report.html
├── tmp/
│   └── SAMPLE/
│       └── sample-specific intermediates
├── .checkpoints/
│   └── SAMPLE/
│       └── *.done
├── SAMPLE.consensus.bam
├── SAMPLE.dedup.bam
├── pipeline_flowchart.md
└── pipeline_flowchart.html
```

### Final BAM naming

* `SAMPLE.consensus.bam` in `consensus` mode
* `SAMPLE.dedup.bam` in `dedup` mode

### Other important outputs

* `pipeline_flowchart.html`: browser-renderable overview of the exact run configuration and step graph
* `pipeline_flowchart.md`: Mermaid source plus step summary and QC summary tables
* `qc/multiqc_report.html`: aggregated QC report

---

## QC and reporting

The pipeline produces a broad set of QC artifacts that are aggregated by MultiQC.

### MultiQC inputs include

* FastQC reports
* Cutadapt JSON
* samtools stats
* Picard HsMetrics
* Picard AlignmentSummaryMetrics
* Picard InsertSizeMetrics
* fgbio family-size histograms in consensus mode
* Picard MarkDuplicates metrics in dedup mode
* samtools flagstat
* samtools idxstats
* GATK BQSR tables, when enabled
* fgbio error-rate reports, when enabled

### Background QC mode

`--bg-qc` allows some QC-heavy steps to run in parallel with the main foreground processing. This can improve throughput, but it also increases memory pressure. The script includes RAM warnings to help judge whether the chosen `--parallel-samples` setting is safe.

---

## Checkpoints and reruns

The pipeline is checkpointed per sample and per step.

### Why this matters

* interrupted jobs can be resumed
* completed steps are skipped automatically
* you can rerun the script on the same output directory without recomputing everything

### Checkpoint behavior

* checkpoints are stored under `output-dir/.checkpoints/SAMPLE/`
* each completed step creates a `.done` file
* `--force` ignores existing checkpoints and re-runs the pipeline

### Cleanup and checkpoints

* `--cleanup-intermediate` removes large temporary intermediates once it is safe to do so
* `--cleanup` removes the entire per-sample temp directory at the end of a successful sample

---

## Resource guidance

The script tries to make sensible resource decisions automatically.

### Thread handling

If Slurm provides `SLURM_CPUS_PER_TASK`, that is used as the total thread budget. The pipeline then divides threads across concurrently running samples when `--parallel-samples` is greater than 1.

### Java heap handling

If no `--java-mem` is given, the script tries to derive a heap size from Slurm memory variables.

### RAM estimation

The script estimates per-sample memory use based on:

* BWA index and threads
* JVM heap and overhead
* extra mode-specific overhead

It warns when the estimated memory is likely to exceed the available memory or when usage would be close to the limit.

### Recommended starting point on Nibbler-like nodes

The header suggests a typical setup along these lines:

* `--cpus-per-task=60`
* `--mem=450G`
* `--parallel-samples 6`
* `--bg-qc`

Adjust based on sample count, UMI complexity, and job scheduler limits.

---

## Logging

The pipeline logs both a global run log and per-sample logs.

### Global log

Stored in:

* `output-dir/logs/pipeline_YYYYMMDD_HHMMSS.log`

Contains:

* launch metadata
* validated configuration
* module checks
* RAM and disk warnings
* per-sample success/failure summaries
* MultiQC and flowchart status

### Per-sample logs

Stored in:

* `output-dir/logs/SAMPLE_YYYYMMDD_HHMMSS.log`

These are useful for debugging one sample without reading the entire run log.

---

## Flowchart output

Every run generates a complete run-specific workflow diagram.

### Files

* `pipeline_flowchart.md`
* `pipeline_flowchart.html`

### What is shown

* the exact mode used
* tool names and versions
* foreground versus background steps
* optional branches such as BQSR and error-rate analysis
* the run-level configuration table
* a step summary table
* a MultiQC source summary table

### PDF export

Open `pipeline_flowchart.html` in a browser and print it to PDF. The script also notes headless Chromium and `pandoc` as possible alternatives when available.

---

## Practical tips

* Make sure the FASTQ naming convention matches the sample IDs exactly.
* Provide indexed VCFs when using `--known-sites` or `--snp-vcf`.
* Use `--cleanup-intermediate` when disk space is limited.
* Reduce `--parallel-samples` if memory becomes tight.
* Use `--force` only when you explicitly want to rebuild everything.
* For tiny or toy data, the default consensus thresholds may be too strict; the script itself notes that `--min-reads '1 1 1'` can help in such cases.

---

## Common failure points

### Missing reference index files

The script expects:

* `.fai`
* `.dict`
* BWA index files

### FASTQ naming mismatch

If no `R1` or `R2` files are found for a sample, or counts do not match, the sample will fail early.

### Missing VCF index

Every `--known-sites` and `--snp-vcf` file must be indexed with `.tbi` or `.csi`.

### Insufficient memory

The pipeline will warn when the predicted memory footprint is too high for the requested Slurm resources.

---

## Notes for future maintainers

The script is intentionally verbose and defensive. It uses:

* `set -euo pipefail`
* explicit output checks after important steps
* background task tracking and log collection
* per-step checkpoints
* module probing at startup
* resource sanity checks
* generated flowcharts to make the run self-documenting

If you add new steps, try to keep the same design principles:

* checkpoint every expensive stage,
* log every derived setting,
* update the flowchart summary,
* and keep QC outputs discoverable by MultiQC.

---

## Example run structure

A typical successful run will produce:

* one final BAM per sample
* a QC folder with per-sample metrics
* a MultiQC HTML summary
* a self-contained HTML flowchart of the exact run
* a detailed log of the run and per-sample processing

---

## License / usage

Add your lab’s preferred license, citation text, or institutional usage note here if needed.

---

