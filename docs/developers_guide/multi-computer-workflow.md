# Multi-computer workflow

This repository is the shared development record. Git stores source code,
scripts, input templates, documentation, and small summaries. Large calculation
outputs, wavefunctions, restart files, and build directories stay on the
machine that produced them or in separate file storage.

## Start on another computer

HTTPS works without SSH keys:

```bash
git clone https://github.com/memii-x/abacus-periodic-current-debug-lineage.git
cd abacus-periodic-current-debug-lineage
git switch -c work/<topic>
```

Read `work/research-ledger/docs/research/CURRENT.md`, the relevant `studies/`
README, and recent commits before changing code.

## Development

Keep source changes and their focused tests in one commit where practical.
Record the exact test command and result in the commit or accompanying study
note. Push with HTTPS:

```bash
git add <files>
git commit -m "<change>"
git push -u origin work/<topic>
```

Use a personal access token when GitHub asks for a password. Do not put tokens
in remotes, scripts, or repository files.

## Calculation handoff

A calculation submission must identify the source commit, compiler/environment,
binary SHA-256, input SHA-256, job ID, machine, and result location. Keep input
templates and submission scripts under `submissions/<case>/`; keep generated
outputs outside Git. After inspecting results, commit only small tables,
figures, logs selected as evidence, and a concise ledger/study update.

A second computer can pull the source and reproduce the executable, while a
calculation machine can run a checked-out commit independently. Without SSH,
move inputs and results through approved file sync or manual transfer, then
record the transfer path and hashes in the submission note.

## Synchronize work

```bash
git fetch origin
git rebase origin/<base-branch>
git push
```

Never treat a branch tip as the identity of an old calculation. Record and cite
the full immutable commit SHA used for that calculation.
