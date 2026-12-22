---
name: release-prep
description: Prepare the release PR of pylinkdatagen for a new version. It sets the changelog heading, the version files and the citation date. Use when asked to prepare a release.
---

# Release preparation PR

This PR makes `main` ready for the tag. A person makes the tag and publishes the release. The header comments in `.github/workflows/` say what happens after the tag.

1. Branch from `origin/main` as `docs/release-v<version>`.
2. In `CHANGELOG.md`, rename `## Unreleased` to `## <version> (<YYYY-MM-DD>)`. Add a short paragraph under the heading that says what the release brings.
3. Run `uv run cz bump --files-only <version>`. It sets the version in `pyproject.toml` and in the files that `version_files` in `pyproject.toml` names.
4. Set `date-released` in `CITATION.cff` to the same date.
5. Run `uv lock`, so that `uv.lock` holds the new version.
6. Read `git diff`. Only the version, the date, the release tags and the changelog can differ.
7. Open the PR. Tell the person which commit to tag after the merge.
