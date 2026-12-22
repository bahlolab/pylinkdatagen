# pylinkdatagen - prepare family SNP genotypes for linkage analysis

pylinkdatagen is a Python package and CLI (`linkdatagen`) that ports the Perl LINKDATAGEN (r997, 2016). The pages under `docs/` describe the tool. This file gives the rules for work on it.

## Code and docs

- Use `uv` only (`uv add`, `uv run`), never pip.
- Prefer a well-maintained package to a hand-rolled function.
- Type-hint every function signature. Give each function one job. If its name needs "and", split it.
- Tests follow Arrange, Act, Assert, with the phases separated by blank lines or comments.
- A new command delegates from `src/pylinkdatagen/cli.py` to a package with a `pipeline.py` (pure computation) and an `output.py` (writers), as `src/pylinkdatagen/run/` does.
- Outputs must match the Perl `r997-tiebreak` exactly. An intentional difference needs an entry in `docs/divergences.md` and a test with the `divergence(n)` marker.
- Docs, commit bodies and PR descriptions use full sentences and no em-dashes.
- The licence is GPL-2.0-or-later, and contributions are released under it. Do not copy text from the LINKDATAGEN manual (CC BY-NC-ND).

## Data

- Use only public data (the WEHI LINKDATAGEN test sets, 1000 Genomes, published maps) in tests, fixtures, docs, CI and issues. Controlled-access data never enter this repository.
- Downloaded test data live in `$PYLINKDATAGEN_CACHE`, never in git. Fixtures under `tests/data/` must be small and synthetic.
- `docs/design*.md`, `docs/tasks.md`, `docs/readiness*.md` and `papers/` are private and git-ignored. Never commit or publish them. Never copy their details (collaborators, cluster paths, job IDs) into issues, PRs or commits.

## Commands

```sh
uv sync
uv run pre-commit install
uv run pytest                            # oracle-marked tests skip without a cached run
uv run pytest -q -n 4 --dist loadgroup   # the whole suite in parallel
uv run ruff check --fix && uv run ruff format
uv run ty check
```

`docs/testing.md` lists the scripts for the test data, the Perl oracle and the validation table.

## Quality gate

Pre-commit is the quality gate. It runs lint, type and lock checks on each commit, and `scripts/prepush_checks.sh` (the strict docs build and the tests) on each push. Never skip it with `--no-verify`. Fix what it reports.

## Branches, PRs and releases

- Branch from `origin/main`. Push one branch at a time, from its own checkout, because the pre-push checks read the checked-out files.
- Commit messages are conventional commits, `type(scope): summary`. The scope names the area (`io`, `match`, `oracle`).
- Open a PR and close its issues with `Closes #n`. A person merges.
- A PR that changes what a user sees adds a line with its PR number under `## Unreleased` in `CHANGELOG.md`.
- A person makes each tag and publishes each release. The header comments in `.github/workflows/` say what the workflows do.
- The release preparation PR renames `## Unreleased` to the version and date, and runs `uv run cz bump --files-only <version>`. It also sets the date in `CITATION.cff` and the release tags in the README and the tutorial. For the first release on PyPI, it changes the install command in the README and the docs to `uv tool install pylinkdatagen`.

## Issues and parallel work

Open work is in GitHub issues, grouped by milestone. A label says where an issue can run: `agent:cloud` (code and unit tests), `agent:local` (the oracle cache or container), `needs-hpc` (the HPC cluster), `human` (a person). If you find new work, open an issue. If `docs/tasks.md` exists, read it at the start of a session.

Start parallel work with `claude -w <name>`, which makes a worktree with the files that `.worktreeinclude` lists. Before you push, rename its `worktree-<name>` branch to a `type/scope-summary` name.
