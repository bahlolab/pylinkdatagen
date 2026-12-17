# Contributing to pylinkdatagen

Thank you for your interest. This page says how to set up, what a change needs, and which data you may use.

## Set up

Use `uv` for everything. Do not use pip.

```sh
uv sync                  # development environment
uv run pre-commit install
uv run pytest            # tests that need the Perl oracle skip without a cached run
uv run ruff check --fix && uv run ruff format
uv run ty check
```

The pre-commit hooks run ruff, ty and a lock check on each commit, check the commit message, and run the tests on push. Please fix what they report instead of skipping them.

## Making a change

- Branch from `origin/main` and open a pull request. A maintainer reviews and merges it.
- Write commit messages as conventional commits, `type(scope): summary`, where the scope names the area, such as `io`, `match` or `oracle`.
- Type-hint every function signature and give each function one job.
- Write tests in Arrange, Act, Assert form.
- Prefer a well-maintained package to a hand-written helper.
- Write documentation in full sentences. Do not copy text from the LINKDATAGEN manual, whose licence forbids it. Write your own.
- If your change alters what a user sees, add a line under `## Unreleased` at the top of `CHANGELOG.md` with the pull request number.

The port is checked against the Perl LINKDATAGEN, and each difference from it must be intended and documented. See `docs/testing.md` and `docs/divergences.md`.

## Data

Use only public data or small synthetic data in tests, fixtures, documentation and issues. Never add controlled-access data or individual-level data of people who have not agreed to its release. Downloaded test data stay in `$PYLINKDATAGEN_CACHE` and out of git. Committed fixtures under `tests/data/` must be small and synthetic.

## Licence

pylinkdatagen is released under GPL-2.0-or-later, because it translates GPL-licensed Perl. By contributing you agree to release your work under the same licence.
