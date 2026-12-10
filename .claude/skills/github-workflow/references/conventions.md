# Conventions

Naming, message style and rules for pull requests in this repository.

## Contents

- Branch names
- Commit messages
- Pull requests
- Merge strategy
- Tools and quirks on Nick's machines
- Files that must never be committed

## Branch names

Format: `<type>/<short-kebab-description>`, lowercase, no spaces.

| Type | Use for |
| --- | --- |
| `feat` | new functionality |
| `fix` | a bug fix |
| `refactor` | restructuring with unchanged output |
| `docs` | documentation only |
| `config` | configuration, settings, skills |
| `test` | tests, test data, baseline tooling |
| `setup` | project or environment setup |
| `chore` | everything else that is housekeeping |

Examples for this repository: `fix/run-tool-exit-status`, `feat/slurm-job-array`, `config/github-workflow-skill`. The branch `v2.0.17` predates this convention; it keeps its name because Nibbler has it checked out.

## Commit messages

- English, imperative mood ("Add ...", "Fix ...", "Document ..."), subject at most 72 characters, no trailing period.
- Optional body after a blank line, explaining why the change is made rather than repeating the diff.
- One logical change per commit. A refactor and a behaviour change go in separate commits: that is what makes a baseline comparison meaningful, because a refactor must leave the output unchanged and a behaviour change must show up in it.
- The app adds a `Co-Authored-By` trailer by default. Leave it in place unless Nick asks otherwise.

## Pull requests

- Base branch `main`. One purpose per pull request.
- Title in the style of a commit subject.
- Description in English, based on `assets/pr-template.md`. Fill every section, remove the comments, and tick only what is true.
- State clearly whether the pipeline output can change ("Behaviour change" section). Nick relies on this to decide whether a Nibbler test is needed.
- A pull request that changes the behaviour of `twist_umi_preprocess.sh` carries a new version: a "CHANGES IN vX" header block (WHY / FIX n / UNCHANGED ON PURPOSE / KNOWN LIMITS / TESTS), a bumped `SCRIPT_VERSION` and banner, and a QUICK START line. Name the version in the title.
- Sample IDs, patient labels and read-level IGV dumps never go into a title, a description or a comment. Neither do results of Nibbler runs: job IDs, node names, `sacct` numbers, log findings, batch outcomes, run dates. The Testing section says only "Tested on Nibbler: passed".
- Do not merge in the same step that opens the pull request.

## Merge strategy

Use a merge commit: `gh pr merge <N> --merge --delete-branch`. Do not squash or rebase unless Nick asks.

Reason: with a merge commit `git branch -d` works afterwards because the branch is part of `main`, and the history shows which commits came in together. A squash or rebase makes git consider the local branch unmerged. (The history before December 2026 consists of direct commits to `main`; from now on everything goes through a pull request.)

## Tools and quirks on Nick's machines

- `git` runs through Git Bash. `gh` runs through PowerShell; it is not found in Git Bash.
- Multi-line text for `gh pr create`: write the body to a file outside the repository (for example in `$env:TEMP`) and pass it with `--body-file`. Alternatively use `--body` with a single-quoted PowerShell here-string. Do not create PR body files inside the repository.
- Line endings are LF. `.gitattributes` enforces this for `*.sh` only; keep Markdown on LF as well. CRLF breaks the pipeline on Nibbler (`$'\r': command not found`). If a file has CRLF, fix it before committing; the preflight script reports this.
- This repository has no `.claude/settings.json` yet, so git and gh commands follow the app's permission mode. CircuSNV has one (status/diff/log allowed; add/commit/push and `gh pr create|merge|close` ask; force-push, `reset --hard`, `clean`, `gh auth`, `gh api`, `gh secret` and `gh repo delete` blocked). Whether to add the same here is Nick's decision; do not add it unasked.

## Files that must never be committed

- Sequencing data: FASTQ, BAM, CRAM and their indexes.
- Pipeline output and logs: `output*/` directories (such as `output_<batch>_v<version>/`), `logs/`, `qc/`, `tmp/`, `.checkpoints/`, `.pipeline.lock`, MultiQC reports, SLURM `.out` and `.err` files.
- Sample sheets (`sample_sheet_*.txt`), anything with sample IDs or patient identifiers, IGV dumps, pseudonymisation keys.
- Reference data: the genome FASTA and its indexes (`.fai`, `.dict`, bwa / bwa-mem2 index files), dbSNP and other VCFs.
- Panel BED files (such as the Twist target BED): only if Nick agrees.
- Credentials, tokens, private keys.
- VCF files only if they are small synthetic test data that Nick agreed to commit.

If a file of this kind is already staged, unstage it (`git restore --staged <file>`) and tell Nick. If it was already pushed, stop and tell Nick right away: removing it from the history is a decision for Nick, not a quick fix.
