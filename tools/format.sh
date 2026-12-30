#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2025 by arancormonk <180709949+arancormonk@users.noreply.github.com>
set -euo pipefail

shopt -s globstar nullglob

# Include all C/C++ sources/headers across src, include, tests, examples, bench,
# fuzz, plus any C/C++ headers at the repo root. CI excludes build/ via git; our
# globs already avoid it by scoping to project dirs.
# Third-party code (src/external/) is excluded to preserve upstream formatting.
files=(
  src/**/*.{c,cc,cxx,cpp,h,hpp}
  include/**/*.{h,hpp}
  tests/**/*.{c,cc,cxx,cpp,h,hpp}
  examples/**/*.{c,cc,cxx,cpp,h,hpp}
  bench/**/*.{c,cc,cxx,cpp,h,hpp}
  fuzz/**/*.{c,cc,cxx,cpp,h,hpp}
  *.{c,cc,cxx,cpp,h,hpp}
)
# Filter out third-party code
files=("${files[@]/*external*/}")
# Remove empty elements left by filtering
filtered=()
for f in "${files[@]}"; do
  [[ -n "$f" ]] && filtered+=("$f")
done
files=("${filtered[@]}")

if command -v clang-format > /dev/null 2>&1; then
  if [ ${#files[@]} -eq 0 ]; then
    echo "No C/C headers found to format."
    exit 0
  fi
  clang-format -i "${files[@]}"
  echo "Formatted ${#files[@]} files."
else
  echo "clang-format not found. Install it to run formatting." >&2
  exit 1
fi
