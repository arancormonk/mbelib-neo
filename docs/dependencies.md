<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Dependency Management

mbelib-neo keeps runtime dependencies small and reviewable.

## Compiled Dependencies

The project compiles `pffft.c` and `pffft_common.c` from
<https://github.com/arancormonk/pffft-neo> directly into both mbelib libraries. `cmake/Pffft.cmake`
populates a commit archive with CMake FetchContent, SHA-256 verification and
TLS verification.
`PFFFT_SHA` and `PFFFT_ARCHIVE_SHA256` in `tools/ci-dependency-pins.env` are the
source of truth. Builds never follow a branch or tag.

Normal clones need no submodule commands. A first configure from a Git clone
needs HTTPS access to codeload.github.com. Release source bundles instead use
the included original archive in `third_party/`, verified against the same hash. For offline packaging, provide an extracted archive or
checkout with `-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT=/absolute/path/to/pffft-neo`.
This explicit override bypasses download/hash checking; the packager verifies
its provenance and must use the compatible fork. It needs no Git metadata.
For an already populated build, `-DFETCHCONTENT_FULLY_DISCONNECTED=ON` avoids
network access. Disable it before changing the pin so CMake can fetch the update.

Installation includes pffft-neo's README, GPL license and the inherited
PFFFT and FFTPACK notices under the project's documentation `pffft-neo/` directory. No public PFFFT headers or external link requirements are installed.

### Manual update and rollback

1. Land focused fixes and tests in the fork; do not patch downloaded sources.
2. Run `python3 tools/update_pffft.py FULL_40_CHARACTER_COMMIT_SHA`. It downloads
   the commit archive, checks the production layout, computes SHA-256 and
   replaces both pins together. Review the fork diff and both pin changes.
   Copy the dependency's `third_party/pffft/LicenseRef-PFFFT.txt` to
   `LICENSES/LicenseRef-PFFFT.txt` and check its GPL license against `LICENSE`. Update
   its notice hash and review record in `legal/components.json`; regenerate
   the component table with `python3 tools/legal_inventory.py --write-table`.
3. Configure with downloads enabled and no local override. Run Debug scalar
   and SIMD, optimized GCC/Clang, sanitizer and NOTONES suites, allocation
   failure tests, quality preflight and OSV. Compare DVSI scores against a
   baseline before accepting numerical changes or refreshing golden hashes.
4. To roll back, restore **both** pin lines from the previous revision, or run
   the same command with the previous full SHA; reconfigure and repeat checks.

ClusterFuzzLite checks out the same SHA with `tools/fetch-pinned-git.sh` during
image preparation. `tools/pffft_metadata.py` generates OSV's explicit commit
input from the pin. `tools/release_sbom.py` uses `legal/components.json` to
record embedded pffft-neo with its revision, archive checksum and exact retained
`LicenseRef-PFFFT` text before upload and attestation. Source-only OP25 tooling
and unresolved ETSI license conclusions are recorded separately. Pin and integration edits,
including deletions, trigger PR fuzzing and dependency scanning.

System dependencies used by consumers are:

- C99 compiler
- CMake 3.20 or newer
- platform math library where required by the toolchain

## Tooling Dependencies

CI and local quality tools are tracked through:

- `.github/requirements/*.in`
- `.github/requirements/*.txt`
- `.github/semgrep-overrides.txt`
- `.github/dependabot.yml`
- `.github/workflows/*.yml`
- `tools/*.sh`

Hashed Python requirements are used where Python tooling is installed in CI.
GitHub Actions are pinned to immutable commit SHAs by policy.

Semgrep 1.190.0 pins two vulnerable dependency ranges:

- `mcp==1.29.0`, which is affected by
  [GHSA-84m7-p3x7-pcfv](https://github.com/modelcontextprotocol/python-sdk/security/advisories/GHSA-84m7-p3x7-pcfv).
  `.github/semgrep-overrides.txt` replaces it with `mcp==1.30.0`.
- `wcmatch~=8.3`, which holds `wcmatch` below the fixes for
  [GHSA-53pm-wgxf-c6qf](https://github.com/advisories/GHSA-53pm-wgxf-c6qf) (11.2)
  and [GHSA-5fhc-4v76-7q52](https://github.com/advisories/GHSA-5fhc-4v76-7q52) (13.0).
  `.github/semgrep-overrides.txt` replaces it with `wcmatch==13.0.2`.

Regenerate the complete hashed lockfile with the command in its header, including
`--override .github/semgrep-overrides.txt`. Install it with
`python -m pip install --require-hashes --no-deps -r .github/requirements/semgrep.txt`
in a dedicated Python 3.14 environment. CI checks that `pip check` reports only
the exact Semgrep/MCP and Semgrep/wcmatch metadata conflicts, then runs
the Semgrep guardrails. When a Semgrep release accepts a patched version, drop
that override and its expected conflict line. When none remain, also remove
`--no-deps` and the expected-conflict check; regenerate the lockfile and require
an ordinary `pip check` to pass. Bumping the Semgrep pin changes the version in
the expected conflict lines too. This affects CI tooling only.

The overrides stay outside `.github/requirements/` because Dependabot compiles
the files there with pip-compile, which has no override option: with the
overrides in `semgrep.in` it failed on the conflict and proposed no Semgrep
update at all. A Dependabot pull request for Semgrep is therefore a notice, not
a finished change. Its lockfile holds the vulnerable versions and the `pip check`
step rejects it, so regenerate the lockfile with the overrides and update the
expected conflict lines before merging.

## Monitoring

The project monitors dependencies through:

- Dependabot for GitHub Actions and Python requirements
- GitHub dependency review on pull requests
- OSV-Scanner through `tools/osv_scan.sh`
- scheduled guardrail CI
- OpenSSF Scorecard

If a vulnerability is reported in a dependency:

1. Determine whether the vulnerable code is present and reachable.
2. Update or patch the dependency when exploitable.
3. If not exploitable, document the reason in the narrowest available
   suppression or advisory note.
4. Add tests or checks when the issue could regress.

## Update Policy

Dependency updates should:

- preserve license notices
- avoid unrelated refactors
- update documentation when dependency behavior or requirements change
- run focused codec tests and `tools/osv_scan.sh`
- receive human review when they affect compiled code, workflows, packaging, or
  release behavior

### AUR packaging

pffft-neo remains embedded in mbelib. Neither `mbelib-neo` nor its consumer
`dsd-neo` needs a separate PFFFT `depends` or `makedepends` entry. The mbelib
release and `-git` AUR workflows run `tools/update_aur_pffft.py` to append the
pinned archive to `source`, its checksum to `sha256sums`, and the local source
override plus disconnected mode to the CMake invocation. makepkg fetches and
verifies the archive before `build()`. The recipe rejects a source pin mismatch
(for example, a newer `-git` checkout with an older AUR recipe).

To prepare an existing recipe manually:

```sh
python3 tools/update_aur_pffft.py /path/to/aur/PKGBUILD
# Run in the AUR package directory:
makepkg --printsrcinfo > .SRCINFO
```

Review and publish the AUR change with the corresponding mbelib update. The
helper preserves the original source checksum and package dependencies.

### pffft-neo integration

Speech analysis and synthesis use ordered, single-precision real FFTs with
256 points. Encoder autocorrelation uses 512 points. The plans reuse aligned
buffers and scratch across frames. SIMD builds use pffft-neo's default pass
schedule and CPU/size-based AVX2 selection. The depth-first and in-place
complex passes apply to complex FFTs only.

At the move from `b7ed3cd` to pffft-neo `0a3abd8`, GCC Release with
native tuning, fast-math and LTO produced identical encoder bits and decoded
PCM on all 237 available DVSI development, validation, final and tone vectors
(41,035,200 decoded samples across the three codecs). On a Ryzen 9 5950X,
pffft-neo's benchmark driver linked against each mbelib static archive measured
the following median nanoseconds per ordered real FFT (13 alternating samples
per build, pinned to one core):

| Points | Lanes | Direction | Previous | pffft-neo |
| ---: | ---: | --- | ---: | ---: |
| 256 | 4 | Forward | 116.58 | 102.01 |
| 256 | 4 | Backward | 130.86 | 108.51 |
| 512 | 8 | Forward | 167.35 | 150.53 |
| 512 | 8 | Backward | 164.95 | 152.23 |

### Historical PFFFT migration measurements

The Debug scalar baseline at mbelib commit `c2d0b801238cd6b23e0d533e1dd8453362c61e88`
was compared with the pinned fork across all 237 locally available DVSI vectors
(development, validation, final and tones). D-STAR and AMBE+2 encoder rows were
identical. IMBE changed one bit in one of 3,073 frames of `irstia`.
Decoder PCM changed by at most one int16 unit: 96 D-STAR, 197 IMBE and 96
AMBE+2 samples, out of 13,678,400 samples per codec. The maximum per-vector
absolute change in decoder spectral error was 7.16e-7 dB; encoder spectral
error changed by at most 2.63e-6 dB and encoder level by 6.46e-6 dB.

The AMBE+2 and D-STAR encoder tone gates, call-progress timing and tone-edge
gates passed. Historical pitch/shelf/low-band/encoder gates require an
improvement or bit-identical PCM and do not pass this FFT replacement; their
thresholds were not changed. The legacy acoustic tone gate also fails its
absolute frequency/agreement thresholds on the baseline. Scalar and SIMD
AMBE float golden hashes were refreshed after these comparisons and the FFT
correctness tests; every int16 golden hash stayed unchanged. Vectors and
per-frame work files remain local under `build/pffft-migration/`.

Acquisition regression checks are opt-in because they access the network:
`python3 tests/test_pffft_acquisition.py [--cmake /path/to/cmake]` covers fresh
fetches, cached reconfiguration, offline overrides with spaces in their paths,
source distributions without Git metadata, bad paths/layouts, and bad hashes.

Local migration validation passed with CMake 3.20.5 and 4.4.4, GCC 16 and
Clang 23: Debug scalar/SIMD (including x86-64-v3), optimized Release with
fast-math/LTO, ASan/UBSan, NOTONES, and 32-bit x87. Clang LTO used LLD.
The full quality preflight (including scan-build, OSV and workflow checks),
release hardening, separate installed static/shared consumers, and all three
fuzz harnesses (500 sanitizer runs each) passed. The shared library's 108
exports are unchanged. A generated AUR recipe built with the local override
and disconnected mode, and both release/VCS recipes generated the expected
`.SRCINFO` with makepkg. Windows, macOS and ARM execution remains covered by
the existing CI matrix and was not run on this Linux x86 host.

### pffft-neo update to 65827a8

The update from `e8596da` to `65827a8` changes the last bits of the output on
some CPUs with AVX2. The fork now runs the 256-point real transform, which the
decoders' unvoiced synthesis and the encoders use, with 8 lanes on the two kinds
of Zen 3 CPU it measured (desktop, and EPYC 7003 servers). Every other CPU keeps
4 lanes, and scalar builds keep 1. The 512-point transform of the encoders ran
with 8 lanes before on Zen 3 and Zen 4; its code was reordered, which moves its
last bits in GCC's fast-math builds. A setup now evaluates each root of unity
once, in a table that it frees before `pffft_new_setup()` returns. The fork's
other library changes concern complex transforms, keep the results at the sizes
used here, or lie in translation units this project does not compile (among them
the new `src/pffft_short_tu.c`). The compiled files are still `src/pffft.c` and
`src/pffft_common.c` (and `src/pffft_wide_tu.c` under MSVC x64), so the source
lists stay as they are. The retained PFFFT notice names one more contributor;
`LICENSES/LicenseRef-PFFFT.txt` and its hash in `legal/components.json` follow.
Both pins were regenerated from the immutable archive.

The forward and backward 256- and 512-point real transforms were compared under
both pins in 24 builds on a Zen 3 desktop CPU (2,000 inputs per size, with and
without a work buffer; GCC and Clang, scalar, SSE2, x86-64-v3 and native, with
and without fast-math and LTO, 32-bit x87 and SSE2). With 1 or 4 lanes both keep
their bits in every build; the 4-lane code was run on this CPU by leaving out the
8-lane one (`PFFFT_DISABLE_WIDE`). With 8 lanes the error of the 256-point
transform against a long double DFT is 9.2e-8 to 9.7e-8, and 8.7e-8 to 9.6e-8
with 4. The 512-point one keeps its bits with 8 lanes too, except in GCC's
fast-math builds.

On that CPU, with Debug SIMD builds of both pins:

- **Decoders:** all 321 of DVSI's D-STAR, rate-33 and P25 bit vectors decode to
  the same 16-bit samples but for 815 of 55 million, which move by one step.
- **Encoders:** of 97 inputs, the D-STAR encoder's bits change on one, the
  AMBE+2 encoder's on two (4 frames) and the IMBE encoder's on three (34
  frames). On the D-STAR one a quantizer choice on a boundary falls the other
  way at frame 1498 and the prediction carries it on, over 931 frames of 3,113;
  decoded, both encodings lie as close to the input (log-spectral distance
  5.581 dB before, 5.578 dB after).
- **Speed:** `bench_unvoiced` takes 3 to 7% less time in a `dev-release` build.

The golden PCM hashes are unchanged with 4 lanes. `test_golden_pcm` asks the FFT
for its lanes and has a second set for 8, checked with GCC 16.2 and in CI's
Ubuntu 26.04 image (GCC 15.2, glibc 2.43). The encoders' allocation failure test
covers the two new tables: without one, the encoder is still made and sends the
same frames. The suite passed in 14 configurations: Debug (scalar, SIMD with 8
and with 4 lanes, x86-64-v3), Release (native, portable and the consumers' plain
configure), ASan/UBSan, NOTONES (scalar and SIMD), Clang Release with fast-math
and LTO (native and x86-64-v3), and 32-bit x87 Debug and Release.

### pffft-neo update to e8596da

The update from `fd97fd6` to `e8596da` changes no output. The fork's commits in
between add a copy of the 4-lane transforms compiled for AVX2 and FMA (in a new
translation unit, `src/pffft_v3_tu.c`, used only where both it and `pffft.c`
are built with `PFFFT_V3_TU`), whole-line stores in the NEON radix-4 passes on
systems whose cores are all Cortex-A53 (in another, `src/pffft_lines_tu.c`,
with `PFFFT_LINES_TU`), and a single sweep in the real radix-8 backward pass
where the passes prefetch (with `PFFFT_PREFETCH_TU`). None of the three units is
compiled here and none of the three definitions is set, so the 4-lane code of
this project's builds keeps its arithmetic. The rest of the library's changes
run 8 lanes for large complex transforms on Haswell-X, unroll the 8-lane complex
steps with GCC, clear the upper halves of the AVX registers on return in GCC's
`-Os` builds, keep profiling hooks out of inlined helpers, look up the 8-lane
dispatch tables without a switch, keep two buffer pointers within their arrays,
let the vector types alias callers' buffers (a fault of the 4-lane scalar build
compiled together with its caller), and assert the 16-byte alignment of every
buffer at the public entries in Debug builds; the rest touches the fork's CMake,
CI, benchmarks, tests, tools and README. This project's FFT buffers are slices of
one `pffft_aligned_malloc()` block at multiples of the transform size, so every
one is 16-byte aligned, and it always passes its own work buffer. Under MSVC x64
the separately built `src/pffft_wide_tu.c` gains one constant that records what
the object holds. The compiled files are still `src/pffft.c` and
`src/pffft_common.c` (and that unit under MSVC), so the source lists stay as
they are; the new headers they include are the fork's own GPL-2.0-or-later code,
and the fork's `LICENSE`, `third_party/pffft/LicenseRef-PFFFT.txt` and public
header are unchanged, so `LICENSES/LicenseRef-PFFFT.txt` and the notice hashes
in `legal/components.json` stay as they are. Both pins were regenerated from the
immutable archive.

The forward and backward 256- and 512-point real transforms gave the same bits
under both pins (2,000 inputs per size, with and without a work buffer) built
with GCC (scalar at `-O0` and `-O2`, SSE2 at `-O0` and `-O2`,
`-march=x86-64-v3` at `-O0`, `-O2` and `-Os`, `-march=native` at `-O2`, and
fast-math at `-O3` with and without LTO, 32-bit x87 at `-O0` and `-O2` and
32-bit SSE2 at `-O2`) and with Clang (`-O0`, `-O2`, and fast-math with LTO at
`-march=x86-64-v3` and `-march=native`), with the definitions the libraries
use and Debug's `PFFFT_DISABLE_FMA` at `-O0`. The suite
passed in Debug (scalar, SIMD, `-march=x86-64-v3`), Release, ASan/UBSan, NOTONES,
Clang Release with fast-math and LTO (portable and `-march=x86-64-v3`), 32-bit
x87 Debug and Release and the consumers' plain Release configure, each fetching
the new pin, with every golden hash (scalar, SSE2, AVX2) unchanged.

### pffft-neo update to fd97fd6

The update from `ac99e75` to `fd97fd6` changes no output. The fork's commits in
between split large real and complex transforms into blocks that stay in the
cache (results keep their bits), choose the split limits and the NEON
depth-first threshold by kind of CPU (Arm CPUs identified on Linux and Android
in a new header, `src/pffft_cpu_arm.h`, the limits in another,
`src/pffft_split_select.h`), evaluate the twiddles in double on Linux AArch64
with a guard that keeps the floats of the long double evaluation, and widen
the 8-lane AVX2 sizes on Zen 3 above 2^20 points; the rest touches the fork's
CMake, CI, benchmarks, tests, tools and README. The 256- and 512-point real
transforms this project runs are far below every split limit. The compiled
files are still `src/pffft.c` and `src/pffft_common.c`, so the source lists
stay as they are; the two new headers they include are the fork's own
GPL-2.0-or-later code, and the fork's `LICENSE` and
`third_party/pffft/LicenseRef-PFFFT.txt` are unchanged, so
`LICENSES/LicenseRef-PFFFT.txt` and the notice hashes in `legal/components.json`
stay as they are. Both pins were regenerated from the immutable archive.

The forward and backward 256- and 512-point real transforms gave the same bits
under both pins (2,000 inputs per size, with and without a work buffer) built
with GCC (scalar and SSE2 at `-O0`, SSE2 and `-march=x86-64-v3` at `-O2`,
`-march=native`, fast-math at `-O3`, 32-bit x87 at `-O0` and `-O2`) and with
Clang (`-O0`, `-O2`, and fast-math with LTO at `-march=x86-64-v3`). The suite
passed in Debug (scalar, SIMD, `-march=x86-64-v3`), Release, ASan/UBSan,
NOTONES, Clang Release with fast-math and LTO (portable and
`-march=x86-64-v3`), 32-bit x87 Debug and Release and the consumers' plain
Release configure, each fetching the new pin, with every golden hash (scalar,
SSE2, AVX2) unchanged.

### pffft-neo update to ac99e75

The update from `0a3abd8` to `ac99e75` changes no output. The fork's commits in
between run a twiddle-free radix-8 first pass for every real length with a lone
factor 2 (not only powers of two), a radix-6 real pass for small lengths with a
factor 3, a radix-6 last pass for complex lengths with a lone 2 and a 3, and
the real radix-8 backward pass in two sweeps where its strides are multiples of
4 KiB (among powers of two, from 8192 points with 4 lanes), with bit-identical
results; they choose the 4-lane depth-first threshold of large complex
transforms by CPU vendor and add output prefetching to the 4-lane passes on
Intel CPUs, in a new translation unit, `src/pffft_prefetch_tu.c`; they also add
an A/B accuracy driver and its comparison script. The fork states that real
plans of powers of two are unchanged and bit identical; the 256- and 512-point
real transforms this project runs are powers of two, and it runs no complex
transform. `src/pffft_prefetch_tu.c` is not compiled here: the prefetching
passes exist only where both it and `pffft.c` are built with
`PFFFT_PREFETCH_TU`, and a build of `pffft.c` alone has none, so the compiled
set (`src/pffft.c`, `src/pffft_common.c` and the headers they include) is the
same list of files as before, and the source lists stay as they are. The fork's
`LICENSE` and `third_party/pffft/LicenseRef-PFFFT.txt` are unchanged, so
`LICENSES/LicenseRef-PFFFT.txt` and the notice hashes in
`legal/components.json` stay as they are. Both pins were regenerated from the
immutable archive.

The suite passed in Debug (scalar, SIMD, `-march=x86-64-v3`), Release,
ASan/UBSan, NOTONES, Clang Release with fast-math and LTO (portable and
`-march=x86-64-v3`) and 32-bit x87 Debug and Release builds, each fetching the
new pin, with every golden hash (scalar, SSE2, AVX2) unchanged. GCC Release
tool builds with native tuning and SIMD, one per pin, decoded the 315 available
DVSI bit files other than the final partition (106 D-STAR, 103 P25, 106 AMBE+2,
12 of them soft-decision) to byte-identical frames and PCM (53,156,000 samples)
and encoded their 315 inputs to byte-identical rows.

### PFFFT update to b7ed3cd

The update from `80b9c01` to `b7ed3cd` changes no output. The fork's two new
pass-schedule switches (`src/pffft_pass_config.h`, read by
`src/pffft_passes_impl.h`) are on by default in SIMD builds. The terminal
radix-8 pass replaces a plan's radix-2 pass and its last radix-4 pass. The
real 256- and 512-point transforms this project runs factor as radix-4 passes
alone on the 4-lane backends (and the scalar build keeps the switch off), so
their plans do not change. The in-place first pass changes only complex
transforms, which this project does not run. The forward and backward
transforms of both sizes gave byte-identical results under both pins in
scalar, SSE2 and `-march=x86-64-v3` builds, and every golden hash (scalar,
SSE2, AVX2) is unchanged. The other compiled files change only to carry the
switches (`pffft_priv_impl.h`, `pffft_wide_impl.h`) or to move the SSE target
test, under the same condition, from `simd/pf_sse1_float.h` into
`simd/pf_fma_x86.h`; their notices are unchanged. The rest of the fork's
changes touch its CMake, CI, benchmarks, tests, documentation and
`src/pf_mixer.cpp`, which this project does not build.
`src/pffft_pass_config.h` (BSD-3-Clause) joined the
compiled-source notices, and the retained PFFFT text and its inventory hash
were refreshed. Both pins were regenerated from the immutable archive.

### PFFFT update to 80b9c01

The update from `316f0b0` to `80b9c01` changes no output: none of the files
this project compiles (`src/pffft.c`, `src/pffft_common.c` and the headers they
include) changed. The fork's commits in between touch its CMake option and
architecture detection, its CI, bench and test build files, its README and
AGENTS notes, and `src/pffft_double.c`, which this project does not build. Its
LICENSE and the compiled files' notices are unchanged, so only the pinned
revision in the retained PFFFT text and its inventory hash were refreshed. Both
pins were regenerated from the immutable archive.

### PFFFT update to 316f0b0

The update from `548918d` to `316f0b0` changes no output. The fork's complex
transforms chose their interleaving last pass by testing an optional output
buffer for NULL; the backward callers pass the output buffer itself, so Clang's
static analyzer assumed that buffer could be NULL and reported dereferences
ending in `avxintrin.h` (dsd-neo's strict scan-build). A constant flag now
selects that pass. The changed files are `src/pffft_passes_impl.h`,
`src/pffft_priv_impl.h` and `src/pffft_wide_impl.h`; their notices are
unchanged, so only the pinned revision in the retained PFFFT text and its
inventory hash were refreshed. Both pins were regenerated from the immutable
archive.

### PFFFT update to 548918d

The update from `77a7ecd` to `548918d` adds the fork's 8-lane AVX2 float
backend. On x86-64, `pffft_new_setup()` uses it only on CPUs it was measured
faster on (AMD Zen 3 and Zen 4) and only at the sizes listed for that CPU in
`src/pffft_wide_sizes.h`, after a CPUID/XGETBV check; everything else keeps
the 4-lane code. mbelib's only transform, the real 256-point FFT, is in none
of those tables, so its FFT code path is unchanged on every CPU. GCC and
Clang build the backend inside `pffft.c` with target attributes (MinGW GCC
only in optimized builds). MSVC builds it as a translation unit of its own,
`src/pffft_wide_tu.c`, which `CMakeLists.txt` now adds for MSVC x86-64 with
`/arch:AVX2 /GL-` and `PFFFT_WIDE_TU`. The fork's 4-lane complex transforms
also fuse their deinterleave/interleave into the first and last passes.

The new compiled headers (`pffft_passes_impl.h`, `pffft_internal.h`,
`pffft_setup.h`, `pffft_cpu_x86.h`, `pffft_wide_impl.h`,
`pffft_wide_select.h`, `pffft_wide_sizes.h`, `pffft_wide_api.h`) and
`pffft_wide_tu.c` were added to the compiled-source notices; the retained
PFFFT text and its inventory hash were refreshed. Both pins were regenerated
from the immutable archive.

Every golden hash is unchanged. Local suites passed for Release GCC with
warnings as errors, Release Clang, Debug SIMD (SSE2 and AVX2 golden PCM),
Debug scalar, ASan/UBSan and NOTONES, and the acquisition regressions. MSVC
is covered by the existing Windows CI.

### PFFFT update to 77a7ecd

The update from `0ac3d39` to `77a7ecd` changes one compiled header,
`src/pffft_real_impl.h`: the ordered real transform's copy of the high float
pairs of two SIMD vectors now addresses their bytes (`unsigned char`
pointers and a byte offset) instead of float pointers into the vector
objects, which CodeQL reported. The copied bytes are the same, so the output
is unchanged. The other changes are the fork's own CMake options (host-tuned
defaults for its top-level builds, which never reach this library: it compiles
PFFFT from its own source list and flags), CI, README and tests. Both pins
were regenerated from the immutable archive; the compiled-source notices are
unchanged, so only the pinned revision in the retained PFFFT text and its
inventory hash changed.

Every Debug golden hash is unchanged: `gen_golden` for scalar, SSE2 and AVX2
(the dispatched copy and a `-march=x86-64-v3` build) matches the values in
`tests/test_golden_pcm.c`.

### PFFFT update to 0ac3d39

The update from `94d3c83` to `0ac3d39` includes upstream FFT accuracy and
allocation fixes, more accurate twiddle factors, and fused ordered-transform
layout passes. Both pins were regenerated from the immutable archive. The
compiled-source notices now include the new complex and real implementation
headers, and the retained PFFFT text and inventory hash were refreshed.

The twiddle changes alter the six AMBE float golden hashes in Debug scalar,
SSE2 and AVX2 builds. All int16 golden hashes and the single-frame float hashes
stay unchanged. The replacement hashes agree between GCC 16 on the development
host and GCC 13 with Ubuntu 24.04's glibc 2.39.

Baseline and candidate Debug scalar/SSE2 builds were compared on 75 DVSI
development/validation vectors each. Every alignment
was unchanged. Out of 8,847,360 decoded samples per codec and configuration,
scalar changed 81 D-STAR, 111 IMBE and 100 AMBE+2 samples; SSE2 changed 85, 107
and 91 respectively. Every changed sample differs by one int16 unit. The
maximum absolute per-vector log-spectral-distance change was 0.000015 dB
against DVSI and 0.000005 dB against the input. Encoder comparisons and the
final holdout partition were not rerun for this dependency update. Vectors,
audio and detailed reports remain local under `build/pin-quality/`.

Local suites passed for Debug scalar/SSE2/AVX2, optimized GCC/Clang with
fast-math and LTO (Clang uses LLD), ASan/UBSan and NOTONES. The acquisition
regressions, full quality preflight, license inventory, OSV and secret scans
also passed.
