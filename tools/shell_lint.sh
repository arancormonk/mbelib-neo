#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
set -euo pipefail

ROOT_DIR=$(git rev-parse --show-toplevel 2> /dev/null || pwd)
cd "$ROOT_DIR"

usage() {
  cat << 'USAGE'
Usage: tools/shell_lint.sh [--] [files...]

Runs shellcheck and shfmt in diff/check mode for repository shell scripts.
When no files are supplied, tracked shell scripts and git hooks are checked.
USAGE
}

FILES=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -h | --help)
      usage
      exit 0
      ;;
    --)
      shift
      FILES+=("$@")
      break
      ;;
    -*)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
    *)
      FILES+=("$1")
      shift
      ;;
  esac
done

if ! command -v shellcheck > /dev/null 2>&1; then
  echo "shellcheck not found. Install shellcheck to run shell linting." >&2
  exit 1
fi
if ! command -v shfmt > /dev/null 2>&1; then
  echo "shfmt not found. Install shfmt to run shell formatting checks." >&2
  exit 1
fi

if [[ ${#FILES[@]} -eq 0 ]]; then
  # Raw names (-z): git otherwise quotes one with non-ASCII bytes, quotes or tabs, and a
  # quoted name is no file, so it would drop out below unchecked. Sorted as bytes: a locale can
  # hold two different names equal, and -u then drops one.
  mapfile -d '' -t FILES < <(
    {
      git ls-files -z '*.sh' '.githooks/*'
      git ls-files -z --others --exclude-standard -- '*.sh' '.githooks/*'
      git grep -zIl '^#!.*sh' -- ':!build/**' ':!src/external/**' || true
    } | LC_ALL=C sort -zu
  )
fi

FILTERED=()
for f in "${FILES[@]}"; do
  case "$f" in
    build/* | src/external/*) continue ;;
  esac
  if [[ -f "$f" ]]; then
    FILTERED+=("$f")
  fi
done

if [[ ${#FILTERED[@]} -eq 0 ]]; then
  echo "No shell scripts to lint."
  exit 0
fi

# Both tools always run, and either one failing fails the lint. (A plain `{ ...; }`
# group has only its last command's status, so a shellcheck failure went unreported
# whenever shfmt passed.)
lint_files() {
  local status=0
  echo "shellcheck files: ${#FILTERED[@]}"
  shellcheck "${FILTERED[@]}" || status=1
  echo "shfmt files: ${#FILTERED[@]}"
  shfmt -d -i 2 -ci -sr "${FILTERED[@]}" || status=1
  return "$status"
}

LOG_FILE=".shell-lint.local.out"
set +e
lint_files 2>&1 | tee "$LOG_FILE"
rc=${PIPESTATUS[0]}
set -e

if [[ $rc -eq 0 ]]; then
  echo "Shell lint completed. Full output in $LOG_FILE"
else
  echo "Shell lint failed. See $LOG_FILE for details." >&2
fi
exit "$rc"
