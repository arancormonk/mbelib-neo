<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Contributing to mbelib-neo

mbelib-neo accepts changes through GitHub issues and pull requests. Keep changes
small, focused, and reviewable.

## Contribution Process

1. Open or reference an issue for user-visible behavior changes, API changes,
   dependency changes, release changes, and security-sensitive work.
2. Create a branch from `main`.
3. Make the smallest coherent change that solves the problem.
4. Add or update tests and documentation when behavior, public API, build
   behavior, release behavior, or security posture changes.
5. Run the relevant local checks before opening a pull request.
6. Open a pull request against `main` and complete the pull request template.
7. Address review comments and wait for required CI checks to pass before merge.

Security vulnerabilities must not be reported through public issues or pull
requests. Use the private reporting process in `SECURITY.md`.

## Legal Certification

Non-trivial contributions must use the Developer Certificate of Origin 1.1
sign-off. Add this line to each commit message:

```text
Signed-off-by: Your Name <your.email@example.com>
```

The sign-off means you certify that you have the right to submit the work under
the project's license. The DCO text is published at:

https://developercertificate.org/

Use `git commit -s` to add the sign-off automatically.

## Acceptable Contribution Requirements

A contribution is acceptable only when it meets the requirements below or the
pull request explains why an exception is appropriate.

- The change is compatible with GPL-2.0-or-later and does not introduce license
  conflicts.
- Every file has a license header, and code from elsewhere names its origin (see
  [License Headers](#license-headers)).
- New or changed public API is documented in `include/mbelib-neo/` comments and
  in user-facing documentation when needed.
- Major functionality changes include focused automated tests.
- Bug fixes include regression tests when practical.
- Generated build outputs, compiled binaries, private captures, credentials,
  keys, and machine-specific configuration are not committed.
- pffft-neo is downloaded at a pinned revision. Keep fixes and tests in the fork,
  preserve upstream notices, and use `tools/update_pffft.py` for manual updates
  (see `docs/dependencies.md`). Never edit the build directory copy.
- Workflow, dependency, packaging, release, codec, DSP, public API, and security
  changes receive extra review when practical, or document solo-maintainer
  residual risk in the pull request.
- Static-analysis suppressions are narrow and explain why the local exception is
  acceptable.

## License Headers

Every tracked file states its license and its copyright holders at its top.
`tools/legal_inventory.py` compares the headers with `legal/components.json` in CI.

- A new file starts with these two lines as comments (below `#!`, if it has one),
  with the year it is added:

  ```text
  SPDX-License-Identifier: GPL-2.0-or-later
  Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
  ```

- Contributors may add their own copyright line to a file they write or change
  substantially. List the line and the file under `contributors` in
  `legal/components.json`. If you alone wrote the file, it needs no line of the
  project's: list it under `no_project_line` as well.
- A file whose format has no comments, such as JSON, gets a file of the same name
  with `.license` added that holds the two lines. `license_files` in
  `legal/components.json` lists such files; every other file holds its header itself.
- Below its header a file holds no copyright notice or license id, unless it only
  quotes them, as a generator does, and `quotes_notices` in
  `legal/components.json` lists it. In a header, any mention of copyright outside
  the listed notices is an error.
- Code, tables and declarations taken or adapted from another project keep its
  notice, the header names the project, and the file is listed with that project's
  component in `legal/components.json`. The license must be compatible with
  GPL-2.0-or-later. Say in the pull request where the material comes from: the
  check cannot recognize copied code or a wrong year.

## Coding Standards

The project uses C99 and CMake.

- C code follows the repository `.clang-format` configuration, based on LLVM
  style with 4-space indentation and a 120-column limit.
- CMake files are formatted with `gersemi` through
  `tools/cmake_format_check.sh`.
- Public symbols use the `mbe_` prefix unless compatibility requires otherwise.
- Keep internal symbols `static` where practical.
- Avoid direct inclusion of bundled third-party headers outside approved
  integration points.
- Do not spawn shells or external processes from project-owned C code without
  explicit design review.

Run formatting with:

```sh
tools/format.sh
```

## Tests and Local Checks

Run the smallest useful check set for the change, then broaden it for risky
changes.

```sh
cmake --preset dev-debug
cmake --build --preset dev-debug -j
ctest --preset dev-debug --output-on-failure
```

Normal pre-push check:

```sh
tools/preflight_ci.sh
```

Broad or high-risk changes:

```sh
tools/quality_preflight.sh
```

Additional focused checks:

- CMake changes: `tools/cmake_format_check.sh`
- Workflow changes: `tools/workflow_lint.sh` and `tools/zizmor.sh`
- Dependency input changes: `tools/osv_scan.sh`
- Sanitizer-sensitive code: configure and build `asan-ubsan-debug`, then run
  `ctest --preset asan-ubsan-debug --output-on-failure`

## Test Policy

Major new functionality must add or update automated tests. For this project,
"major" includes public API changes, codec behavior changes, DSP changes,
dependency updates that affect compiled code, security-sensitive behavior,
workflow changes that gate releases, and packaging/install changes.

The preferred test style is a focused regression test under `tests/` that can
run through CTest. If a behavior cannot be tested directly, the pull request
must explain the reason and include the best practical substitute, such as a
golden hash, build/install consumer check, analyzer rule, or fuzz target update.

## Review Requirements

Every pull request is reviewed for:

- correctness and compatibility with surrounding module design
- security impact, including input handling and dependency changes
- API and ABI compatibility
- licensing and attribution
- test coverage and documentation coverage
- packaging and release impact

Risky or broad changes should receive a second human review before merge.
