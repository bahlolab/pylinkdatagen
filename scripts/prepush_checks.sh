#!/usr/bin/env bash
# Pre-push checks, called by the pre-commit hook `prepush`.
#
# A push that changes only documentation runs the strict docs build and the tests marked
# `docs`. Any other push runs the strict docs build and the whole suite. A changed path
# is documentation when it ends in .md and is not under src/ or tests/, where a Markdown
# file can be test data. A renamed file counts under its old and its new name, and a
# deleted file counts too. When the range is unknown, the diff fails or the list is
# empty, the push counts as a code push.
#
# With the argument --print-mode the script prints "docs" or "full" and stops.
set -euo pipefail

mode=full
reason="the changed files are unknown"
changed=""
if [[ -n "${PRE_COMMIT_FROM_REF:-}" && -n "${PRE_COMMIT_TO_REF:-}" ]] &&
  changed=$(git diff --name-only --no-renames \
    "$PRE_COMMIT_FROM_REF...$PRE_COMMIT_TO_REF" 2>/dev/null) &&
  [[ -n "$changed" ]]; then
  code=$(printf '%s\n' "$changed" | awk '!/\.md$/ || /^(src|tests)\//')
  if [[ -z "$code" ]]; then
    mode=docs
    reason="$(printf '%s\n' "$changed" | wc -l | tr -d ' ') Markdown files changed"
  else
    reason="${code%%$'\n'*} changed"
  fi
fi

if [[ "${1:-}" == "--print-mode" ]]; then
  echo "$mode"
  exit 0
fi

if [[ $mode == docs ]]; then
  echo "prepush: docs only: $reason"
else
  echo "prepush: full suite: $reason"
fi

site=$(mktemp -d)
trap 'rm -rf "$site"' EXIT
NO_MKDOCS_2_WARNING=1 uv run --group docs mkdocs build --strict --site-dir "$site"
if [[ $mode == docs ]]; then
  uv run pytest -q -n 4 -m docs
else
  uv run pytest -q -n 4
fi
