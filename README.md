# Twist UMI Alignment Pipeline

A Bash-based NGS preprocessing and alignment pipeline for demultiplexed paired-end FASTQ data with Unique Molecular Identifiers (UMIs). It implements the **Twist Bioscience UMI Alignment workflow** described in **Tech Note DOC-001337 Rev. 1.0**, with support for both **consensus calling** and **UMI-aware deduplication**.

## Overview

This pipeline converts raw FASTQ inputs into a final aligned BAM while preserving UMI information for downstream variant calling and quality control. It supports two UMI delivery formats:

- **Header UMI mode**: UMI embedded in the read name
- **Inline UMI mode**: UMI present in the read sequence using the Twist `5M2S+T` read structure on both reads

## Workflow

```mermaid
flowchart TD
  A[Input FASTQ.gz] --> B[Merge FASTQs]
  B --> C[FastQC raw]
  B --> D[Cutadapt]
  D --> E[FastQC trimmed]
  D --> F[Picard FastqToSam]
  F --> G[UMI extraction<br/>fgbio CopyUmiFromReadName or ExtractUmisFromBam]
  G --> H[Picard SamToFastq]
  H --> I[BWA-MEM + samtools sort]
  I --> J[Picard MergeBamAlignment]
  J --> K{Mode}
  K -->|consensus| L[fgbio GroupReadsByUmi]
  L --> M[fgbio CallDuplexConsensusReads]
  M --> N[Picard SamToFastq]
  N --> O[BWA-MEM + samtools sort]
  O --> P[Picard MergeBamAlignment]
  P --> Q[Picard AddOrReplaceReadGroups]
  K -->|dedup| R[Picard MarkDuplicates<br/>UMI-aware]
  Q --> S[Final consensus BAM]
  R --> T[Final deduplicated BAM]
  Q --> U[Metrics + QC]
  R --> U
```

---

## Key Features

- **UMI-aware processing** with automatic detection of header-based or inline UMI layouts.
- **Duplex consensus calling** via `fgbio` to improve sensitivity and suppress PCR/sequencing errors.
- **UMI-aware deduplication** using Picard `MarkDuplicates` with `BARCODE_TAG=RX` and `DUPLEX_UMI=true`.
- **Alignment and QC metrics** including FastQC, Cutadapt metrics, Picard HsMetrics, alignment summary metrics, insert size metrics, `samtools flagstat`, and `samtools idxstats`.
- **Optional BQSR** and **optional error-rate analysis** using known variant VCFs.
- **Checkpointed execution** for restartable runs.
- **Parallel sample processing** for multi-sample batches.
- **HTML/Markdown flowchart output** for run documentation and reporting.

---

## Prerequisites

The pipeline expects a module-based HPC environment with the following tools available:

| Tool | Purpose |
|---|---|
| `bwa` | Read alignment |
| `samtools` | BAM sorting, indexing, and QC summaries |
| `fgbio` | UMI extraction, grouping, and consensus calling |
| `picard` | FASTQ/BAM conversion, merging, metrics, and duplicate marking |
| `fastqc` | Read-quality inspection |
| `cutadapt` | Adapter trimming |
| `gatk` | Optional base quality score recalibration |
| `multiqc` | Multi-sample QC aggregation |
| `R` | Required by Picard insert-size reporting in some environments |

---

## Input Requirements

| Input | Format | Notes |
|---|---|---|
| FASTQ files | `*.fastq.gz` | Paired-end, demultiplexed, one or more lanes per sample |
| Sample sheet | Plain text | One sample ID per line |
| Reference | FASTA | Must have matching `.fai` and `.dict` files, plus BWA index |
| Target BED | BED | Target regions for hybrid-capture metrics |
| Bait BED | BED | Optional; defaults to target BED |
| Known sites | VCF.gz | Optional; enables BQSR |
| SNP VCF | VCF.gz | Optional; used for `ErrorRateByReadPosition` |

The Sample sheet is a simple .txt file:

```text
sampleA
sampleB
sampleC
```

---

## Command-line options

| Option | Description |
|---|---|
| `--input-dir DIR` | Directory containing demultiplexed `FASTQ.gz` files |
| `--output-dir DIR` | Output directory (created if absent) |
| `--sample-sheet FILE` | Plain text file with one sample ID per line |
| `--reference FILE` | Reference FASTA file; requires matching `.fai` and `.dict` |
| `--target-bed FILE` | Target-regions BED file |
| `--bait-bed FILE` | Bait/probe BED file; defaults to `--target-bed` if omitted |
| `--mode consensus\|dedup` | Processing mode. `consensus` performs fgbio duplex consensus calling; `dedup` performs UMI-aware Picard duplicate removal |
| `--umi-mode auto\|header\|inline` | UMI extraction mode. `auto` detects the layout, `header` uses UMIs from read names, `inline` extracts UMIs from read sequence |
| `--read-structure STR` | Read structure for inline UMI mode; default: `"5M2S+T 5M2S+T"` |
| `--known-sites FILE` | Known-sites VCF for BQSR; can be repeated; automatically enables BQSR |
| `--bqsr` | Explicitly enable BQSR |
| `--snp-vcf FILE` | Known SNP VCF for `ErrorRateByReadPosition`; can be repeated |
| `--error-rate` | Enable pre- and post-processing error-rate calculation |
| `--parallel-samples N` | Number of samples to process concurrently |
| `--bg-qc` | Run QC/metrics steps in background where possible |
| `--threads INT` | Total CPU threads to use |
| `--java-mem STR` | JVM heap size, for example `12g` |
| `--min-reads STR` | `fgbio CallDuplexConsensusReads` minimum read settings |
| `--bwa-chunk INT` | `bwa -K` chunk size |
| `--cleanup` | Remove the per-sample temporary directory on success |
| `--cleanup-intermediate` | Remove large intermediate files as soon as it is safe |
| `--force` | Ignore checkpoints and rerun all steps |
| `--break-lock` | (v2.0.17) Remove the output-directory lock `{output-dir}/.pipeline.lock` without checking whether its run is still alive; only for a lock left by a run that is known to be gone |
| `--no-run-files` | (v2.0.18) Do not make the files that describe the whole run (flowchart, MultiQC config and report); for runs that are one part of a larger run, such as the tasks of the job array |
| `--run-files-only` | (v2.0.18) Make only the flowchart and the MultiQC config in `--output-dir`, then stop; used once per run by the job array's finalize job |
| `--stop-after STEP` | (v2.0.19) Stop every sample after step 03, 07 or 08 (one stage of a staged run); a later run without it continues from the checkpoints |
| `--base-modules STR` | Space-separated extra modules to load first |

### Module overrides

| Option | Description |
|---|---|
| `--mod-bwa STR` | Override the BWA module |
| `--mod-samtools STR` | Override the SAMtools module |
| `--mod-fastqc STR` | Override the FastQC module |
| `--mod-cutadapt STR` | Override the Cutadapt module |
| `--mod-picard STR` | Override the Picard module |
| `--mod-fgbio STR` | Override the fgbio module |
| `--mod-gatk STR` | Override the GATK module |
| `--mod-multiqc STR` | Override the MultiQC module |
| `--mod-r STR` | Override the R module |

---

## How to Run

### Local shell execution

```bash
bash twist_umi_concensus_preprocess_v2.0.7.sh \
  --input-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --sample-sheet /path/to/samples.txt \
  --reference /path/to/hg38.fasta \
  --target-bed /path/to/panel.target.bed \
  --mode consensus \
  --umi-mode auto \
  --parallel-samples 4 \
  --bg-qc
```

### SLURM example

```bash
sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
  twist_umi_concensus_preprocess_v2.0.7.sh \
  --input-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --sample-sheet /path/to/samples.txt \
  --reference /path/to/hg38.fasta \
  --target-bed /path/to/panel.target.bed \
  --mode consensus \
  --parallel-samples 6 \
  --bg-qc \
  --cleanup-intermediate
```

### SLURM job arrays: one task per sample, one array per stage (recommended for many samples)

`slurm/submit_twist_array.sh` runs the pipeline as job arrays: one sample per task, each in its own output
directory, and since v2.0.19 four stages with their own resources (trim: steps 01-03, 32 CPUs; prep: 04-07,
4 CPUs; align: 08, 32 CPUs; post: 09-24, 4 CPUs and more memory), each sample moving on to its next stage as soon
as its previous one is done. It profiles CPU, memory and I/O per pipeline step, and a finalize job makes the
flowchart, one MultiQC report for the whole run and `resources/stage_estimates.tsv`: memory and time per stage
for the next run (`--estimates`). Start with a small pilot:

```bash
bash slurm/submit_twist_array.sh \
  --run-dir /groups/<group>/tmp02/projects/<run> --sample-sheet samples.txt --pilot 4 --java-mem 8g -- \
  --input-dir /path/to/fastqs --reference /path/to/hg38.fasta --target-bed /path/to/panel.target.bed \
  --mode dedup --vcr --bg-qc --cleanup-intermediate
```

For a large submission, `--wave-size N` limits how many samples keep their intermediate files on disk at the
same time. See [docs/SLURM_ARRAY.md](docs/SLURM_ARRAY.md) for the stages and their resources (`--estimates`,
`--stage`, `--wave-size`, `--single-job`), the full run, resume (`--skip-done`), the resource profile and
`slurm/sacct_report.sh` (CPU and memory efficiency of any finished job).

### Deduplication mode with BQSR and error-rate analysis

```bash
sbatch --partition=cpu_r6515 --cpus-per-task=60 --mem=450G --time=24:00:00 \
  twist_umi_concensus_preprocess_v2.0.7.sh \
  --input-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --sample-sheet /path/to/samples.txt \
  --reference /path/to/hg38.fasta \
  --target-bed /path/to/panel.target.bed \
  --mode dedup \
  --bqsr \
  --error-rate \
  --known-sites /path/to/dbsnp.vcf.gz
```

---

## Output Files

| Output | Description |
|---|---|
| `{sample}.consensus.bam` | Final aligned consensus BAM |
| `{sample}.dedup.bam` | Final UMI-aware deduplicated BAM |
| `{sample}.consensus.bam.bai` / `{sample}.dedup.bam.bai` | BAM index |
| `*.hs_metrics_pre.txt` / `*.hs_metrics_post.txt` | Picard hybrid-selection metrics |
| `*.alignment_summary_metrics.txt` | Picard alignment summary metrics |
| `*.insert_size_metrics.txt` | Picard insert-size metrics |
| `*.flagstat.txt` | `samtools flagstat` summary |
| `*.idxstats.txt` | `samtools idxstats` summary |
| `*.cutadapt.json` | Cutadapt trimming report |
| `*.family_size_histogram.txt` | UMI family-size distribution in consensus mode |
| `*.markdup_metrics.txt` | Picard duplicate metrics in dedup mode |
| `*.pre.error_rate_by_read_position.txt` / `*.post.error_rate_by_read_position.txt` | Optional error-rate reports |
| `pipeline_flowchart.md` | Mermaid source plus step summary |
| `pipeline_flowchart.html` | Self-contained rendered workflow report |
| `logs/` | Run logs |
| `qc/` | Per-sample QC and metrics |
| `tmp/` | Working directory |
| `.checkpoints/` | Restart checkpoints |

---

## Mode Summary

| Mode | Final Step | Final BAM |
|---|---|---|
| `consensus` | fgbio consensus generation and re-alignment | `{sample}.consensus.bam` |
| `dedup` | Picard UMI-aware duplicate removal | `{sample}.dedup.bam` |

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

## UMI Handling

| Option | Behavior |
|---|---|
| `--umi-mode auto` | Detects whether the UMI is already in the read name or still inline in the read sequence |
| `--umi-mode header` | Uses `fgbio CopyUmiFromReadName` |
| `--umi-mode inline` | Uses `fgbio ExtractUmisFromBam` with `--read-structure "5M2S+T 5M2S+T"` |

The default inline read structure follows the Twist standard: **5 bp UMI + 2 bp skip + template** on both reads.

---

## VCF sharing logic

The script supports reusing the same VCF list for BQSR and error-rate analysis.

### Examples

* `--known-sites` can automatically enable BQSR.
* If BQSR is enabled but no `--known-sites` are provided, the script will use the `--snp-vcf` list as known-sites.
* If `--error-rate` is enabled but no `--snp-vcf` are provided, the script will use the `--known-sites` list as SNP VCFs.

This reduces duplicated command lines when the same dbSNP set is used for both tasks.

---

## Compliance

This pipeline is designed to follow **Twist Bioscience Tech Note DOC-001337 Rev. 1.0**. The UMI logic, read-structure handling, and consensus/deduplication branches are implemented to match that workflow.

## Reference

- Twist Bioscience, **Tech Note DOC-001337 Rev. 1.0**
