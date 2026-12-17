#!/usr/bin/env bash
# Pre-push checks, called by the pre-commit hook `prepush`.
#
# A push whose changed paths all end in .md runs the strict docs build and the tests
# marked `docs`. Any other push runs the strict docs build and the whole suite. When the
# range is unknown, the diff fails or the list is empty, the push counts as a code push.
# With PREPUSH_PRINT_MODE=1 the script prints "docs" or "full" and stops.
set -euo pipefail

mode=full
reason="the changed files are unknown"
changed=""
if [[ -n "${PRE_COMMIT_FROM_REF:-}" && -n "${PRE_COMMIT_TO_REF:-}" ]] &&
  changed=$(git diff --name-only "$PRE_COMMIT_FROM_REF...$PRE_COMMIT_TO_REF" 2>/dev/null) &&
  [[ -n "$changed" ]]; then
  other=$(printf '%s\n' "$changed" | grep -v '\.md$' || true)
  if [[ -z "$other" ]]; then
    mode=docs
    reason="$(printf '%s\n' "$changed" | wc -l | tr -d ' ') Markdown files changed"
  else
    reason="$(printf '%s\n' "$other" | head -n 1) changed"
  fi
fi

if [[ -n "${PREPUSH_PRINT_MODE:-}" ]]; then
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
