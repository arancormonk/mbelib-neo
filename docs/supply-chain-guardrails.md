<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Supply-Chain Guardrails

mbelib-neo keeps CI dependencies explicit so analyzer results and release artifacts are reproducible.

## GitHub Actions

- Workflow security is checked with `tools/workflow_lint.sh`, Semgrep workflow rules, CodeQL Actions analysis, Gitleaks, OpenSSF Scorecard, and `tools/zizmor.sh`.
- The current zizmor policy in `.github/zizmor.yml` requires every external `uses:` action to be pinned to a full commit SHA.
- For new or refreshed third-party actions in release, packaging, signing, attestation, or upload workflows, resolve the upstream tag to the immutable commit and pin that SHA.
- Public GitHub source checkouts in CI must go through `tools/fetch-pinned-git.sh` with SHAs from `tools/ci-dependency-pins.env`; `tools/check_workflow_git_pins.sh` blocks floating `git clone` and `git ls-remote` usage in workflows and CI helper scripts.
- Release and CI workflows must not execute mutable downloaded helper binaries or mutable container tags. CI container images for Arch Linux, Alpine, Ubuntu 20.04 (both architectures), Debian 12 and Ubuntu 22.04 (arm64), Gitleaks, and OSV-Scanner are pinned by digest in `tools/ci-dependency-pins.env`, as are the release and SHA-256 of the CMake installer the Ubuntu 20.04 jobs download; `tools/check_workflow_download_pins.sh` enforces these image and download rules for references written with a tag (`name:tag`); an untagged image name is not detected, so workflows take images from the pinned variables.
- Release packaging workflows must generate package SBOMs and attest both the release packages and their SBOMs before publish jobs upload assets. Release publish jobs keep the checksum manifest and manifest attestation as an additional integrity layer.
- Workflow changes that add secrets, write permissions, artifact publication, release upload, or external actions need human review.

### Recovering release publication

If only the final publish job failed, retain the signed tag and the original
package artifacts. Dispatch `CI` with `release_tag=vX.Y.Z` and
`release_run_id=ORIGINAL_RUN_ID` from a reviewed workflow revision. The recovery
validates the existing tag's signature, version and ancestry, checks that the
source run built that exact tag successfully through package attestation, and
verifies each package's provenance and signed SBOM before publishing. It then
attests the checksum manifest normally. Recovery does not create or move tags.
The artifacts expire after seven days; recover before that retention window ends.

If packaging itself was skipped or failed, use the explicit `rebuild_packages`
dispatch option from reviewed `main`. It requires all original signed-tag
checks to have succeeded and builds the exact tag commit. A check added to the
release gate later (the AVX2 dispatch job from 2.6.1, the Alpine musl job
from 2.6.6, the GCC 9 jobs from 2.6.10) is required only for
tags of that version and newer, so earlier releases stay recoverable
(`tools/ci_verify_release_recovery.py`). Rebuild provenance
names the reviewed main workflow; signed SBOMs bind the separate release-source
commit. The publisher verifies both identities. See
[release verification](release-verification.md#rebuilding-packages-for-an-unchanged-tag).

Stable AUR updates also run during release recovery with the validated tag's
checkout, version and dependency pins. The `update_aur_only` option validates
the original tag checks and runs only that publication path, preserving existing
GitHub assets. It requires reviewed `main` and cannot be combined with rebuilding.

## Pinned CI Source Checkouts

`tools/ci-dependency-pins.env` is the checked-in source of truth for the compiled pffft-neo dependency and CI
GitHub source dependencies such as `include-what-you-use`, plus CI fallback
container image digests.

To refresh a pin, resolve the upstream commit outside CI, update the matching
SHA in `tools/ci-dependency-pins.env`, then run
`tools/check_workflow_git_pins.sh`, `tools/check_workflow_download_pins.sh`,
and the affected CI/local build path.

When refreshing a container image pin, resolve the image digest outside CI,
update the matching `tools/ci-dependency-pins.env` value, and update any
workflow `container.image` literal that GitHub Actions cannot read from the env
file.

## AUR SSH Host Keys

The AUR update workflow currently discovers `aur.archlinux.org`'s SSH host key
at runtime with `ssh-keyscan`, then uses `StrictHostKeyChecking=yes` against
that discovered key. This prevents silent host-key changes after setup within
the same job, but it is still trust-on-first-use for each run and remains
vulnerable if the runner's network path is intercepted during key discovery.

The robust control is to store an out-of-band verified AUR ED25519 host key in
this repository or in a GitHub Actions secret, write that exact key to
`known_hosts`, and fail the job if the live host key differs. Refresh that pin
only after verifying the new key through Arch/AUR-controlled channels outside
the CI network path. Until that pin exists, treat AUR SSH host-key discovery as
an accepted residual risk for the AUR publish jobs.

## Vendored Code

pffft-neo sources are fetched by `cmake/Pffft.cmake` from the immutable revision
and archive checksum in `tools/ci-dependency-pins.env`. An explicit local source
override supports offline builds. The resolved source directory is excluded
from project-owned analyzer findings. Fixes belong in the fork, with tests.

- Keep bundled dependency updates small and traceable to an upstream release or commit.
- Preserve upstream license files and attribution.
- Re-run focused codec tests plus `tools/osv_scan.sh` after dependency updates.

## Vulnerability Scanning

- `tools/osv_scan.sh` runs OSV-Scanner source scanning for lockfiles, manifests, and explicit pffft-neo commit metadata generated from the pin.
- PR CI runs OSV when dependency inputs change; scheduled guardrails run a full repository scan.
- If OSV reports a vulnerability that is not exploitable in mbelib-neo, add the narrowest possible `osv-scanner.toml` ignore with a reason and expiry date.

## Corresponding source and license metadata

Starting with 2.6.0, Linux packaging produces one corresponding-source archive
in addition to the three platform packages. Source and binary SBOMs derive
component declarations and conclusions from `legal/components.json`; custom
identifiers carry their retained text. The source inventory rejects unexpected
tracked inputs and never includes untracked local data. pffft-neo's original archive
must match the tag's SHA-256 pin. The offline build gate uses a network namespace
with no network access and an empty build directory.

Collection checks all four archives and SBOMs; checksums cover both. Recovery
keeps the legacy three-package rule below 2.6.0 and verifies the original signed
predicates and provenance. The retained ETSI exception is checked for disclosure,
not treated as resolved. Release review must reassess licensing and patent
records; dates alone never establish clearance.
