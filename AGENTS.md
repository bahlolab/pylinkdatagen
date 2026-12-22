# pylinkdatagen

pylinkdatagen is a Python package and CLI (`linkdatagen`) that prepares family SNP genotypes for linkage analysis. It ports the Perl LINKDATAGEN (r997, 2016). `docs/` describes the tool. This file holds what the code does not show.

## Check your work

```sh
uv sync                                    # once for each checkout
uv run pytest tests/test_run.py -k <name>  # one file or one test
uv run pytest -q -n 4 --dist loadgroup     # the whole suite, as the push hook runs it
uv run ruff check --fix && uv run ruff format
uv run ty check
```

- Run the tests that exercise your change before you report it as done. If a check did not run, say which one and why.
- Tests with the `oracle` mark skip without the cached Perl runs. `docs/testing.md` says how to get them.
- Pre-commit (`uv run pre-commit install`) checks each commit and runs the docs build and the tests on each push. Fix what it reports instead of skipping it with `--no-verify`.

## Conventions

- Use `uv` for Python and for dependencies (`uv run`, `uv add`), not pip, because a hook checks `uv.lock`.
- Outputs match the Perl `r997-tiebreak` byte for byte. An intentional difference needs an entry in `docs/divergences.md` and a test with the `divergence(n)` mark.
- Before you write a check, a parser or a writer, search for the function that already does it and call it. A second copy drifts from the first.
- Prefer a well-maintained package to a hand-rolled function.
- Type-hint every function signature, and give each function one job.
- Tests follow Arrange, Act, Assert, with a blank line between the phases.
- Docs, commit bodies and PR text use full sentences and no em-dashes. Docs describe what the tool does now, not what is planned.
- Write documentation fresh. The LINKDATAGEN manual is CC BY-NC-ND, so its text cannot go into this GPL-2.0-or-later project.

## Data

- Tests, fixtures, docs, CI and issues use public data only: the WEHI LINKDATAGEN test sets, 1000 Genomes and published maps. Controlled-access data cannot leave their approved environment, so they stay out of the repository.
- Downloaded test data live in `$PYLINKDATAGEN_CACHE`, not in git. Fixtures under `tests/data/` are small and synthetic.
- `docs/design*.md`, `docs/tasks.md`, `docs/readiness*.md` and `papers/` are private and git-ignored. Keep these files and their details (collaborators, cluster paths, job IDs) out of commits, issues and PRs.

## What you can do, and what a person does

You can branch, commit, push, open a PR, and open an issue without asking.

- Open work is in GitHub issues, and each label says where an issue can run. A PR does what its issue asks and closes it with `Closes #n`. If you find other work, open an issue for it.
- Branch from `origin/main`, and name the branch `type/scope-summary`. Commit messages are conventional commits, `type(scope): summary`.
- Push one branch at a time from its own checkout, because the push hook tests the checked-out files.
- A PR that changes what a user sees adds a line with its PR number under `## Unreleased` in `CHANGELOG.md`.

A person merges each PR, makes each tag, publishes each release and changes the repository settings. Ask before a step that deletes or rewrites pushed work.
