# pylinkdatagen - prepare family SNP genotypes for linkage analysis

pylinkdatagen is a Python package and CLI (`linkdatagen`) porting the Perl LINKDATAGEN (r997, 2016) and extending it with GRCh38, new GRCh37 annotations from 1000 Genomes, and VCF and gVCF input read directly. PLINK 1/2 data work only as a VCF exported with plink2 (see `docs/plink.md`). T2T-CHM13 and a direct PLINK reader are not implemented.

## Conventions

- Run Python and manage dependencies with `uv` only (`uv add`, `uv run`), never pip.
- Prefer a well-maintained package to a hand-rolled function.
- Type-hint every function signature. Give each function one job; if its name needs "and", split it.
- Tests follow Arrange, Act, Assert, with the phases separated by blank lines or comments.
- Docs, commit bodies and PR descriptions use full sentences and no em-dashes.
- Licence is GPL-2.0-or-later (the port translates GPL Perl); contributions are released under the same licence. Do not copy text from the LINKDATAGEN manual (CC BY-NC-ND); write documentation fresh.

## Data governance

Only public data (the WEHI LINKDATAGEN test sets, 1000 Genomes, published maps) may be used in tests, fixtures, docs, CI or issues. Controlled-access data never enter this repository. Downloaded test data live in `$PYLINKDATAGEN_CACHE` (default `~/.cache/pylinkdatagen`), never in git; committed fixtures under `tests/data/` must be small and synthetic.

## Commands

```sh
uv sync                                  # dev env
uv run pytest                            # full suite, serial (oracle-marked tests skip without a cached run)
uv run pytest -q -n 4 --dist loadgroup   # full suite in parallel, as the pre-push hook runs it
uv run pytest -m docs                    # only the tests that read docs/*.md (the hook's choice for a Markdown-only push)
uv run ruff check --fix && uv run ruff format
uv run ty check                          # type check src/, tests/, hooks/ (scripts/ are standalone uv scripts)
uv run pre-commit install                # lint hooks, commitizen commit-msg, the checks of scripts/prepush_checks.sh on pre-push
uv run linkdatagen --help
uv run scripts/fetch_data.py             # public test data and annotations
uv run scripts/oracle.py build|run|compare|golden|lod  # Perl oracle, see docs/testing.md
uv run scripts/validation_report.py      # rewrite the validation table of docs/credits.md (--check only tests it)
```

Pre-commit is the quality gate: ruff, ty and `uv lock --check` on commit, commitizen on the message, and on push `scripts/prepush_checks.sh`: the strict docs build, then the `docs`-marked tests when only Markdown files outside `src/` and `tests/` changed, or the whole suite in parallel for any other push. Never skip it with `--no-verify`; fix what it reports. Claude Code hooks in `.claude/settings.json` enforce this and run `ruff format` and `ruff check --fix` on each edited Python file (scripts in `.claude/hooks/`, distinct from the mkdocs `hooks/`).

## Architecture

`src/pylinkdatagen/cli.py` is the single typer app. As commands are added, each delegates to a package with a `pipeline.py` (pure computation returning dataclass results) and an `output.py` (writers), as `src/pylinkdatagen/run/` does.

Compatibility testing: `tests/oracle/` holds a container running the Perl (`r997`, `r997-tiebreak`, `main`, `devel`), the public datasets it uses, the scenarios run through it, and `golden.json` with output checksums from `r997-tiebreak`. Python outputs must match `r997-tiebreak` exactly except for documented, intentional divergences.

`docs/` is the mkdocs site (`mkdocs.yml`). A `::: linkdatagen <command>` directive renders a command's options from the typer help (`hooks/cli_docs.py`). Private planning documents (`docs/design*.md`, `docs/tasks.md`, `docs/readiness*.md`) and `papers/` are git-ignored and excluded from the site; never commit or publish them, and never copy their private details (collaborators, cluster paths, job IDs) into issues or PRs.

## Workflow

Branch from `origin/main`. Push one branch at a time, from its own checkout, because the pre-push checks read the checked-out files and look at the first pushed branch only. Commit messages are conventional commits, `type(scope): summary`, with the scope naming the area touched (`io`, `match`, `oracle`). Open a PR and leave merging to a person.

`CHANGELOG.md` lists what a user can see, release by release, and is written by hand. A PR that changes what a user sees adds a line under `## Unreleased` at the top, with its PR number. The release preparation PR renames that heading to the version and date. It also sets the version in `pyproject.toml`, sets the version and release date in `CITATION.cff`, and updates the release tags in the README and the tutorial. `uv run cz bump --files-only <version>` sets the version on the lines that `version_files` in `pyproject.toml` names. A person makes the tag. The `Release` workflow then makes sure that the tag matches the version, and drafts the release page with the changelog section as its notes. Publishing the release then uploads the package files that the draft job built to TestPyPI and, after a reviewer approves the `pypi` environment, to PyPI, by trusted publishing. The upload jobs download the files from the release and check the SHA-256 list that the draft job attached. They also make sure that the `COMMIT` file names the commit of the tag, and that the file names carry the tag's version. They run no code from the package: the draft job installs the wheel and checks the version that it prints. The `pypi` job waits for its reviewer after a failed TestPyPI trial too, so the reviewer reads the result of the `testpypi` job before the approval. A file that the index holds with the same SHA-256 is left out, so a rerun sends only the missing files. A file that the index holds with another SHA-256 stops the job, because an index file cannot be replaced. A person registers the two trusted publishers and creates the `testpypi` and `pypi` environments once. The README installs from the git tag until a version is on PyPI. The release preparation PR of the first release on PyPI changes it to `uv tool install pylinkdatagen`. Publishing the release also publishes the docs site for that version with mike, and sets it as `latest` when the tag is the highest stable version. The `github-pages` environment needs a deployment rule that allows `v*` tags, which a person sets once in the repository settings. A docs job that a newer release cancelled is rerun from the Actions page with "Re-run all jobs". The workflow copies the annotation files of the published release before the tag, by version, to the draft. A person uploads the new build of any annotation that changed over its copy, checks the files of the draft, and publishes it. A rerun of the workflow, for example after the tag moved, writes the notes again and puts back any copied file that was deleted from the draft.

Start parallel work with `claude -w <name>`. The session gets its own worktree with the local files listed in `.worktreeinclude`. Before you push, rename its `worktree-<name>` branch to a `type/scope-summary` name with `git branch -m`.

Open work is in GitHub issues (`gh issue list`), grouped by milestone and labelled by where it can run: `agent:cloud` (code and unit tests only), `agent:local` (needs the oracle cache or container), `needs-hpc` (needs the HPC cluster), `human` (needs a person). Close issues from PRs with `Closes #n`. When you find new work, open an issue rather than leaving a note. If `docs/tasks.md` exists (private notes and validation records), read it at the start of a session.
