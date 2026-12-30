#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
set -euo pipefail

repo_root=$(git rev-parse --show-toplevel 2> /dev/null || pwd)
cd "$repo_root"

if ! command -v rg > /dev/null 2>&1; then
  echo "ripgrep is required for workflow download pin guardrail checks." >&2
  exit 2
fi

failed=0

report_violation() {
  local title=$1
  local body=$2
  if [[ -n "$body" ]]; then
    echo "$title" >&2
    printf '%s\n' "$body" >&2
    failed=1
  fi
}

mutable_release_downloads=$(
  rg -n 'releases/download/(continuous|latest)' .github/workflows tools \
    --glob '!tools/check_workflow_download_pins.sh' ||
    true
)
report_violation "Mutable GitHub release download URL detected:" "$mutable_release_downloads"

# Each image reference must carry its own digest: the references are matched
# one by one, from the image name through the characters a tag and a digest
# can hold, so a digest elsewhere on the same line does not cover them and a
# shell operator after a reference (`;`, `)`, a quote) ends it. Limit: only
# references with a tag (name:tag) are matched; an untagged image name (which
# Docker reads as name:latest) is not, as the bare word appears in prose too.
# Pass images through the pinned variables of tools/ci-dependency-pins.env.
floating_ci_images=$(
  rg -n -o '(archlinux:base-devel|alpine:[0-9]|ubuntu:[0-9]|debian:[a-z0-9]|ghcr[.]io/(gitleaks/gitleaks|google/osv-scanner):)[A-Za-z0-9._-]*(@sha256:[0-9a-fA-F]*)?' \
    .github/workflows tools \
    --glob '!tools/check_workflow_download_pins.sh' |
    grep -Ev '@sha256:[0-9a-f]{64}$' ||
    true
)
report_violation "Digestless CI container image reference detected:" "$floating_ci_images"

# shellcheck source=tools/ci-dependency-pins.env
# shellcheck disable=SC1091
source tools/ci-dependency-pins.env

for var in \
  ARCHLINUX_BASE_DEVEL_IMAGE \
  ALPINE_IMAGE \
  UBUNTU_2004_AMD64_IMAGE \
  UBUNTU_2004_ARM64_IMAGE \
  DEBIAN_12_ARM64_IMAGE \
  UBUNTU_2204_ARM64_IMAGE \
  GITLEAKS_IMAGE \
  OSV_SCANNER_IMAGE; do
  value=${!var:-}
  if [[ ! "$value" =~ @sha256:[0-9a-f]{64}$ ]]; then
    echo "${var} must be pinned as image@sha256:<64 hex chars>; got '${value}'." >&2
    failed=1
  fi
done

for var in CMAKE_LINUX_X86_64_SHA256 CMAKE_LINUX_AARCH64_SHA256; do
  value=${!var:-}
  if [[ ! "$value" =~ ^[0-9a-f]{64}$ ]]; then
    echo "${var} must be a SHA-256 (64 hex chars); got '${value}'." >&2
    failed=1
  fi
done
if [[ ! "${CMAKE_LINUX_VERSION:-}" =~ ^[0-9]+[.][0-9]+[.][0-9]+$ ]]; then
  echo "CMAKE_LINUX_VERSION must be an exact release (x.y.z); got '${CMAKE_LINUX_VERSION:-}'." >&2
  failed=1
fi

exit "$failed"
