# Handoff to the Nibbler cluster

Claude has no access to the Nibbler cluster. Nick runs the test there himself. Claude's job is to give him exact commands for the branch at hand and to interpret what he brings back. That keeps credentials and data on the cluster and out of this session. The results Nick brings back stay in the chat: they never go into the repository, a commit message, a pull request or a comment (`SKILL.md`, "Nibbler stays on Nibbler").

## Contents

- When a cluster test is needed
- Commands to give Nick
- The test itself
- What Nick may paste back
- Rules for anything written for Nibbler
- After the result

## When a cluster test is needed

A test is needed when the change can alter pipeline behaviour: edits to `twist_umi_preprocess.sh` (including its embedded awk programs), to the `slurm/` wrapper scripts once they are on `main`, changed defaults or parameters, changed module versions. It is not needed for documentation, `CLAUDE.md`, skills or permission settings. Say explicitly which of the two applies.

## Commands to give Nick

Nick's clone on Nibbler: `/groups/umcg-pmb/tmp02/projects/hematopathology/Nick/Twist-UMI-Alignment-Pipeline`.

The repository is private. Git on Nibbler signs in with Nick's fine-grained, read-only token for this one repository, stored with `credential.helper store`. If git asks for a password or says `Invalid username or token`, the token has expired: Nick makes a new one, runs `rm ~/.git-credentials`, and git asks again on the next fetch. Never ask Nick to paste a token into the chat.

Give these as a code block, with the real branch name filled in. Nick runs them on a Nibbler user interface server, one line at a time.

```
module load git
cd /groups/umcg-pmb/tmp02/projects/hematopathology/Nick/Twist-UMI-Alignment-Pipeline
git fetch origin
git switch <branch>
git pull
git log --oneline -3
grep -m1 'SCRIPT_VERSION=' twist_umi_preprocess.sh
```

The `git log` line should show the latest commit of the pull request at the top, and `SCRIPT_VERSION` the version the branch is meant to have. `module load git` comes from the CircuSNV setup, where the default git was too old for https access to GitHub.

## The test itself

There is no small test dataset or baseline output for this pipeline yet: the synthetic tests of v2.0.14 to v2.0.16 were not kept (`docs/CLAUDE.md`, open items). If `docs/nibbler-test.md` exists, follow it. Until then the test is a real batch run that Nick chooses. Then:

- **Submit from `Fastq2Bam`** (`/groups/umcg-pmb/tmp02/projects/hematopathology/Nick/Fastq2Bam`): the working directory has to be under `tmp02`, and the relative paths of Nick's batch commands (`./sample_sheet_...`, `../TE-95136676_hg38.bed`) are relative to it.
- **Run the script straight from the clone** (`"$REPO/twist_umi_preprocess.sh"`, with `REPO` set to the clone path). Nick does not want copies. sbatch stores its own copy of the script at submission, so a later `git pull` or `git switch` does not affect a queued or running job.
- **Use a new, empty `--output-dir` per run**, for example `./output_<batch>_v<version>/`. In an existing directory the checkpoints skip every step that is already done there. Since v2.0.17 a second run in a directory that is in use is refused (`.pipeline.lock`).
- **Take every other argument from the last good run of that batch.** The pipeline log prints the full command line under `Command`. Do not invent parameters or test commands.
- **Resources:** `--cpus-per-task` = `--parallel-samples` x threads per sample (7 so far). Base memory and time on measured `sacct` values of earlier runs of a similar size, and label anything else as an estimate.

Checks to give Nick after submitting, once the job is RUNNING:

```
squeue -u $USER
grep -H -m1 'Pipeline  v' twist_umi_preprocess_<output dir name>_<job id>.out
ls -d <output dir>/.pipeline.lock
```

And when the job has finished:

```
sacct -j <job id> -o JobID,JobName,State,ExitCode,Elapsed,TotalCPU,MaxRSS
grep -l 'FAILED:' <output dir>/logs/*.log
```

Without a baseline, "passed" means: the job completed, every sample finished, the `grep` finds nothing, and the banner shows the expected version. Whether the results match an earlier version is for Nick to judge from his own QC (MultiQC, IGV); do not claim it.

## What Nick may paste back

Useful and safe to share:
- the exit status, `sacct` lines and the last 20 to 30 lines of the Slurm `.out` and `.err` files;
- counts and summaries (MultiQC numbers, the `FAILED:` lines, a diff summary against an earlier run);
- the log of a sample that failed.

The logs of this pipeline contain the sample IDs from the sample sheet. They can come along in what Nick pastes. Everything Nick pastes (sample IDs, job IDs, node names, `sacct` lines, log lines) stays in the chat and never goes into the repository, a commit message, a pull request or a comment. Not to be pasted: raw sequencing data, read-level dumps of patient samples, patient names or hospital patient numbers. The UMCG code of conduct for the cluster only allows pseudonymised or anonymised data and no identifiers. If Nick pastes something that looks like a direct patient identifier, say so and ask him to leave it out.

## Rules for anything written for Nibbler

These come from the cluster documentation and from errors seen earlier:
- Slurm jobs are rejected when the working directory, `--output` or `--error` is not under the group's `/groups/<group>/tmp*/` area.
- Partition `cpu_r6515`. The pipeline has its own `#SBATCH` header; options on the `sbatch` command line override it.
- No resource-intensive computation on the user interface (login) server: use `sbatch`, or `srun` for interactive work.
- In new job scripts use `#SBATCH --nodes=1`, `#SBATCH --export=NONE` and `#SBATCH --get-user-env`, load modules inside the script and finish with `module list` so the job log records the versions.
- Request resources that match what the job uses: the number of `--cpus-per-task` equal to the threads started.
- Line endings LF: a script with CRLF fails on Nibbler with `$'\r': command not found`.

## After the result

- Test passed: tick "Tested on Nibbler: passed" in the pull request, with nothing added (no job IDs, numbers or log findings). Tell Nick the pull request can be merged and that `/github-workflow merge <number>` does it.
- Test failed: analyse the pasted output, fix on the same branch with a new commit, push, and give Nick the commands again (with `git pull` on the cluster).
- Output differs from an earlier run: do not call it a failure or a success on your own. Describe the differences and let Nick decide whether the new behaviour is intended, then record his decision in the pull request in one sentence, without the numbers or the differences themselves.
