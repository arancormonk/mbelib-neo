<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Code Quality Guardrails

mbelib-neo relies on layered checks because no single compiler, analyzer, or review pass catches every bad change. These guardrails apply to hand-written, copied, generated, and bulk-edited code equally.

## Review Expectations

- A human owns every submitted change and is responsible for understanding the behavior, failure modes, and module boundaries it touches.
- Broad or risky changes should get a second reviewer when practical. For solo-maintainer changes, treat passing guardrails plus documented risk as the minimum review baseline.
- Copied, generated, or bulk-written code must be adapted to local conventions before review, not accepted as a black box.
- Static-analysis suppressions must explain why the warning is a false positive or why the local exception is acceptable. Keep suppressions close to the narrowest affected code.
- Do not add unrelated refactors to quality or security fixes. Smaller diffs make analyzer output and review results more reliable.

## High-Risk Change Checklist

Use this checklist when a change touches decoder logic, external input, allocation, dependencies, workflows, or packaging:

- Add or update focused tests under the matching `tests/` area.
- For new public APIs, verify headers live under `include/mbelib-neo/` and are included as `<mbelib-neo/...>`.
- For new dependencies, document the dependency in CMake, README/install notes, and license notices as applicable.
- For workflow changes, keep `GITHUB_TOKEN` permissions least-privilege and avoid interpolating untrusted GitHub context directly into shell scripts.
- For release changes, verify signed-tag validation, SBOM, artifact, attestation, checksum, and release-hardening checks still run on tag builds.
- For dependency or workflow changes, also check the supply-chain policy in `docs/supply-chain-guardrails.md`.

## Required Local Checks

Run the smallest useful set before opening a PR, then broaden it when the change is risky.

- Normal C changes: `cmake --build --preset dev-debug -j` and `ctest --preset dev-debug --output-on-failure`.
- Normal pre-push check: `tools/preflight_ci.sh`. The hook checks the files `tools/push_changed_files.sh` lists
  for each pushed ref. When the remote's commit is not in the clone it compares with the remote's default branch,
  and when no comparison works the push fails instead of going out unchecked. CI's pull-request jobs take their
  files from `tools/ci_changed_files.sh` the same way: names stay raw (`git diff -z`), and a diff that fails fails
  the job.
- Broad or high-risk changes: `tools/quality_preflight.sh`.
- Sanitizer-sensitive code: `ctest --preset asan-ubsan-debug --output-on-failure` after configuring/building the matching preset.
- CMake changes: `tools/cmake_format_check.sh`.
- Workflow changes: `tools/workflow_lint.sh` and `tools/zizmor.sh`.
- Workflow source/download pin changes: `tools/check_workflow_git_pins.sh` and `tools/check_workflow_download_pins.sh`.
- Release hardening changes: run `tools/check_release_hardening.sh build/dev-release/libmbe-neo.so build/dev-release` on Linux and let CI verify macOS Mach-O and Windows PE release artifacts.
- Dependency input changes: `tools/osv_scan.sh`.

The analyzers of the pre-push check and of CI, each also usable alone. CI runs all but `clang_tidy.sh` with `--strict`,
which turns on their full set of checks. Without it `iwyu.sh`, `scan_build.sh`, `semgrep.sh` and `lizard.sh` only report
what they find, and do not fail. The pre-push check leaves out `scan_build.sh` unless `MBE_HOOK_RUN_SCAN_BUILD=1` is set.

| Script | Check |
|---|---|
| `tools/clang_tidy.sh` | clang-tidy, for all or for named files |
| `tools/cppcheck.sh` | Cppcheck; `--strict` adds exhaustive value flow and inconclusive findings |
| `tools/iwyu.sh` | includes, with include-what-you-use; `--strict` makes its suggestions errors |
| `tools/gcc_fanalyzer.sh` | GCC's `-fanalyzer`; `--strict` adds more GCC warnings and fails on them |
| `tools/scan_build.sh` | Clang's static analyzer; `--strict` adds headers and more checkers |
| `tools/semgrep.sh` | Semgrep; `--strict` adds the project's rules and the C and security packs |
| `tools/lizard.sh` | limits for complexity, function length and parameters; `--strict` sets the project's 15, 100 lines and 10 |

`tools/format.sh` formats the C and C++ files with clang-format. `tools/install-git-hooks.sh` installs hooks that format on commit and run the checks before a push.

## Required PR Status Checks

Branch protection must require the repository guardrail job for pull requests.
Keep `repository guardrails` required whenever new repository-level security
guardrails are added.

## CI Job Scheduling

GitHub schedules the jobs. The repository adds no limit of its own, so once a job's
dependencies are done it waits only for a runner within the account's limit (40
concurrent jobs on GitHub Pro, 5 of them macOS, by GitHub's
[published limits](https://docs.github.com/en/actions/reference/limits)), which the
account's other repositories share. Workflow-level concurrency cancels an older run
of the same workflow and PR/ref. CI additionally separates event types, so manual
release recovery cannot cancel the regular main push checks.

A job-level concurrency group makes its jobs run one at a time across every branch
and PR, so only jobs that write the same published thing have one:

| Lock | Jobs |
| --- | --- |
| `release-publish` | release publication, from a tag or a manual recovery |
| `aur-mbelib-neo-git`, `aur-mbelib-neo` | the updates of each AUR package |

Locks use `cancel-in-progress: false` with `queue: max`, so a waiting publisher is
not replaced by the next one. GitHub holds up to 100 queued jobs per group. See
[GitHub's concurrency documentation](https://docs.github.com/en/actions/how-tos/write-workflows/choose-when-workflows-run/control-workflow-concurrency).

Builds can finish out of order, so the AUR release update never replaces a newer
version with an older one.

`tools/workflow_lint.sh` also runs `tools/check_ci_concurrency.py`, which holds the
table of jobs and locks. It rejects any other job-level group, a `max-parallel`
limit, a job with write access to the repository's contents that is not in the
table, and a YAML layout it does not read. It does not recognize a step that
publishes with a token of its own. actionlint 1.7.12 does not recognize `queue` yet, so its exact
unknown-key diagnostic is suppressed after that check validates the setting. Other
actionlint diagnostics still fail.

PR workflows classify paths before allocating expensive jobs. Only known prose
(`docs/*.md` and the root README, CHANGELOG, CONTRIBUTING, SECURITY and AGENTS
Markdown files) skips native builds and their analysis. Unknown paths, source,
build, tool and workflow inputs retain full coverage, including deletions and
both sides of renames. Classification uses the PR's own base/head diff, even when
main already contains an equivalent change. A failed classifier or missing
output selects full checks. Main, tag, scheduled and manual runs retain their
full checks; release validation, hardening and publication prerequisites remain.

The six existing analysis gates still precede native builds. Standalone jobs can
skip before allocating a runner. Required matrix jobs always expand when those
gates permit them, with an explicit successful step for irrelevant changes, so
every existing check name is reported. Relevant CMake formatting checks scan the
whole tree. CodeQL, repository/script guardrails, Lizard, secret scanning and
dependency review continue on every PR. Fuzzing retains its library/harness/build
selection and also covers changes to the shared classifier.

Closing or merging a PR starts `ci-cancel-closed-pr.yml`. Its small job has
`actions: write` only for cancellation and executes the cleanup helper from the
trusted default branch, never the PR. It snapshots active `pull_request` runs,
matches the repository and PR identity (or source repository, branch and PR
lifetime when GitHub clears the association after merge), and preserves open or
reopened PRs. Push, release, scheduled and unrelated PR runs are excluded. This
hook becomes active after the workflow is merged into the default branch.

The ARM32 jobs and the GCC consumer-defaults job run CTest with one test per processor: under
emulation the tests add up to about eight minutes, the longest to under three.

## Project-Specific Guardrails

The repository intentionally blocks or flags patterns that are easy to reintroduce during large edits:

- Do not execute shells or spawn processes from project-owned C without explicit design review.
- Do not include bundled third-party headers directly outside approved integration points.
- Keep public GitHub source fetches in CI pinned through `tools/ci-dependency-pins.env` and `tools/fetch-pinned-git.sh`.
- Keep CI fallback container images pinned by digest and covered by `tools/check_workflow_download_pins.sh`.
- Keep workflow scripts defensive: pass untrusted context through environment variables or action inputs, not direct expression interpolation in `run:` blocks.
- Keep analyzer and linter output actionable. Prefer fixing root causes over widening suppressions.
- Keep a loop's running maximum or minimum as `running_max()`, `running_min()` or `running_maxf()`
  (`tests/running_extrema.h`) in tests and tools, not as `m = fmax(m, v)` or `fmin()`. In the library, an
  `fmax()`/`fmin()` loop reduction is kept only over values of the reduction's own width (a float peak of float
  samples, not a double one). GCC 12.1 and 12.2 for AArch64, the compiler of Debian 12 and Raspberry Pi OS, stop with
  an internal compiler error on such a reduction when the loop also handles a narrower type (GCC PR 108608), and
  which loops crash depends on the target options and the optimization level. Equal widths are what the code
  compiles with today, not a guarantee: the `GCC 12.2, Debian 12, aarch64` CI job, which builds native, portable,
  fast-math with LTO, and SVE at `-O3` and `-O2` (`tools/ci_gcc_aarch64.sh`), is the check.
- Compare computed floating-point values with a domain-appropriate tolerance. Exact
  reproducibility checks should compare object bytes; literal sentinel checks and
  IEEE NaN self-comparisons remain allowed. The Semgrep rule covers same-function
  float/double declarations, parameters, arrays, and pointer parameters, including
  quality tools and tests. CodeQL supplies type-aware coverage across headers.
- Strict default Semgrep runs exercise `semgrep/mbelib-neo.c` regression fixtures
  before scanning. `.semgrepignore` keeps tests in directory scans while excluding
  vendored code, build outputs, and intentional rule fixtures.
