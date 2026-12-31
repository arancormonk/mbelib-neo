<!-- SPDX-License-Identifier: GPL-2.0-or-later -->
<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->
# Build and Installation Policy

mbelib-neo uses CMake as its primary build and installation system.

## Standard Build Variables

CMake honors standard compiler and linker selection mechanisms. Users may pass
toolchain choices through environment variables or CMake cache variables,
including:

- `CC`
- `CFLAGS`
- `LDFLAGS`
- `CMAKE_C_COMPILER`
- `CMAKE_C_FLAGS`
- `CMAKE_EXE_LINKER_FLAGS`
- `CMAKE_SHARED_LINKER_FLAGS`

The project may add warning, sanitizer, SIMD, LTO, hardening, host-tuning or
platform flags based on CMake options, but should not discard user-supplied
compiler or linker settings. A target ISA in `CMAKE_C_FLAGS` disables the host
tuning (see [host tuning](#host-tuning-mbelib_enable_native)).

Since 2.6.14, two settings of the project's own targets come after
`CMAKE_C_FLAGS` on their command lines, so they take precedence over the same
options there: the C dialect, C99 with the compiler's extensions (`-std=gnu99`
with GCC and Clang, whatever `CMAKE_C_EXTENSIONS` says), and, with GCC,
`-fexcess-precision=fast`. The library is tested in that mode only. Where float
arithmetic is evaluated wider than float (32-bit x87), ISO C's
`-fexcess-precision=standard` reads a float constant such as `0.0125f` as the
decimal itself, and computations that must agree bit for bit then differ.
Neither setting reaches an installed consumer or the targets of a parent
project that adds this one with `add_subdirectory()`.

The precedence covers `CMAKE_C_FLAGS`, `CMAKE_C_FLAGS_<CONFIG>` and a parent
project's `CMAKE_C_STANDARD` and `CMAKE_C_EXTENSIONS`. It does not cover:

- sources compiled outside this CMake build, or a toolchain that removes
  target options: they get neither setting;
- a parent project's own `add_compile_options()`: where a `-std=c99` there
  lands depends on the CMake version, so the dialect is not guaranteed. CMake
  3.20 to 3.25 write it before the dialect of these targets, which then wins;
  CMake 3.26 and later write it after, where it hides `M_PI` again and the
  build fails. An `-fexcess-precision=` there, in any spelling, can override
  the GCC setting (CMake drops an option that repeats one the target already
  has). The 32-bit x87 builds catch it: `test_adaptive_equations`
  (`test_float_constant_evaluation()`) fails there without the setting;
- the `INTERFACE_COMPILE_OPTIONS` of a library these targets are made to link,
  which follow their own options.

## Presets and Manual Builds

The presets need CMake 3.21. Each builds into `build/<preset>/`:

| Preset | Build |
|---|---|
| `dev-debug` | Debug with tests and examples |
| `dev-release` | Release with SIMD, fast-math and LTO, tuned for the build host |
| `asan-ubsan-debug` | Debug with AddressSanitizer and UndefinedBehaviorSanitizer (GCC and Clang) |
| `notones-debug` | Debug without AMBE tone synthesis (`NOTONES`) |

```sh
cmake --preset dev-debug
cmake --build --preset dev-debug -j
ctest --preset dev-debug --output-on-failure
```

Without a preset, from any directory (CMake 3.20 or later):

```sh
cmake -S <repo-path> -B <build-dir> -DCMAKE_BUILD_TYPE=Debug
cmake --build <build-dir> -j
ctest --test-dir <build-dir> --output-on-failure
```

A generator with several configurations (Visual Studio, Xcode, Ninja Multi-Config) ignores `CMAKE_BUILD_TYPE`. Add
`--config Debug` to the build command and `-C Debug` to `ctest` there.

## Build Options

| Option | Default | Effect |
|---|---|---|
| `MBELIB_ENABLE_NATIVE` | ON | Tune optimized builds for the build host's CPU ([host tuning](#host-tuning-mbelib_enable_native)). **OFF for binaries that others will run** |
| `MBELIB_ENABLE_SIMD` | ON for 64-bit targets in optimized builds and with generators of several configurations, and in the `dev-release` preset | SSE2, AVX2 or NEON routines ([SIMD target selection](#simd-target-selection)) |
| `MBELIB_ENABLE_FAST_MATH` | OFF | `-ffast-math` or `/fp:fast` for the library. PCM conversion and the SIMD voiced oscillators keep IEEE semantics |
| `MBELIB_ENABLE_LTO` | OFF | Link-time optimization in Release and RelWithDebInfo, where the compiler supports it |
| `MBELIB_ENABLE_HARDENING` | ON | Hardening flags of compiler and linker in optimized builds, where supported |
| `NOTONES` | OFF | The decoders play no AMBE and AMBE+2 tones (defines `DISABLE_AMBE_TONES`). The encoders still send them |
| `MBELIB_BUILD_TESTS` | ON | Tests for CTest, and `gen_golden` |
| `MBELIB_BUILD_EXAMPLES` | ON | The programs in `examples/` |
| `MBELIB_BUILD_BENCHMARKS` | OFF | The programs in `bench/` ([benchmarks](testing.md#simd-and-replay-benchmarks)) |
| `MBELIB_BUILD_TOOLS` | OFF | `mbe_quality_eval`, `mbe_quality_encode`, `mbe_quality_reframe` ([speech quality evaluation](testing.md#speech-quality-evaluation)) and `mbe_tetra_decode` ([TETRA conformance](testing.md#tetra-conformance)) |
| `MBELIB_BUILD_DOCS` | OFF | The target `docs` ([API reference](#api-reference)) |
| `MBELIB_ENABLE_WARNINGS`, `MBELIB_WARNINGS_AS_ERRORS` | ON | Common compiler warnings; stop at a warning |
| `MBELIB_ENABLE_ASAN`, `MBELIB_ENABLE_UBSAN` | OFF | Sanitizers in Debug builds (GCC and Clang) |
| `MBE_ENABLE_DEBUG_LOGS` | OFF | Debug messages from the codecs |
| `MBELIB_TEST_REQUIRE_AVX2` | OFF | `test_golden_pcm_avx2` fails instead of being skipped where the build or the CPU has no AVX2 kernels |

The example binaries are built locally and are not installed. They accept no path arguments and support pipes: `dstar_encode < input.wav > output.dstar`
and `dstar_decode < output.dstar > output.wav`. Diagnostics go to stderr. The decoder buffers
PCM in memory before writing the WAV header and data to stdout.

For builds without network access, see [dependency management](dependencies.md#compiled-dependencies).

## Library Files

| System | Shared | Static |
|---|---|---|
| Linux | `libmbe-neo.so` | `libmbe-neo.a` |
| macOS | `libmbe-neo.dylib` | `libmbe-neo.a` |
| Windows, MSVC | `mbe-neo.dll` with the import library `mbe-neo.lib` | `mbe-neo-static.lib` |
| Windows, MinGW | `libmbe-neo.dll` with the import library `libmbe-neo.dll.a` | `libmbe-neo-static.a` |

Except on Windows, a program that links the static library needs the math library too, `-lm`. The CMake target adds it,
and so does `pkg-config --static --libs libmbe-neo`.

## Windows

### MSVC

In the "x64 Native Tools Command Prompt for VS", from the repository root:

```bat
cmake --preset dev-release
cmake --build --preset dev-release --config Release -j
ctest --preset dev-release -C Release
cmake --install build/dev-release --config Release
```

A program that links the static library needs no DLL beside it:

```cmake
cmake_minimum_required(VERSION 3.20)
project(consumer C)
find_package(mbe-neo CONFIG REQUIRED)
add_executable(consumer consumer.c)
target_link_libraries(consumer PRIVATE mbe_neo::mbe_static) # or mbe_neo::mbe_shared
```

A static build without this CMake target must define `MBE_STATIC`.

### MSYS2 and MinGW

In the MINGW64 shell of MSYS2. The other environments, such as UCRT64, have packages and prefixes of their own.

```sh
pacman -S --needed mingw-w64-x86_64-toolchain mingw-w64-x86_64-cmake mingw-w64-x86_64-pkg-config
cmake -G "MinGW Makefiles" -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
cmake --install build --prefix /mingw64
cc examples/print_version.c $(pkg-config --cflags --libs libmbe-neo) -o consumer.exe
```

- With another prefix, set `PKG_CONFIG_PATH="<prefix>/lib/pkgconfig:$PKG_CONFIG_PATH"`.
- The program finds the DLL if `<prefix>/bin` is on `PATH` or the DLL lies beside the `.exe`.
- pkg-config names the shared library only. For the static one use the CMake target `mbe_neo::mbe_static`.

## SIMD Target Selection

`MBELIB_ENABLE_SIMD=ON` uses SSE2/AVX2 or NEON routines when the compiler target
provides those instructions, with scalar routines otherwise. The option defaults
to ON for Release, RelWithDebInfo, and MinSizeRel builds of 64-bit targets, and
for 64-bit targets under a multi-config generator (Ninja Multi-Config, Visual
Studio, Xcode), which ignores `CMAKE_BUILD_TYPE`; it defaults to OFF for
single-config Debug builds and 32-bit targets. pffft-neo selects SSE or NEON from the compiler target, with
a four-lane scalar fallback. Disabling SIMD selects its single-lane scalar FFT. Warnings-as-errors remains enabled by
default in either case.

### Run-time AVX2/FMA dispatch

A SIMD build for baseline x86-64 still runs on any SSE2 CPU and uses AVX2/FMA
where the CPU has it. CMake compiles a second copy of the kernels whose output
depends on the vector width (the voiced oscillators and the tone projection,
the voiced copy with IEEE semantics like its baseline) and of the exact integer
kernels that gain from AVX2 (the soft-decision ECC search and the TETRA
adaptive codebook) with `-mavx2 -mfma`, or `/arch:AVX2` for MSVC and clang-cl,
and the library picks one per call from a CPU probe cached on first use. The
copies are built for every configuration without host tuning; a configuration
whose compiler target already has AVX2 (also one set only in a
`CMAKE_C_FLAGS_<CONFIG>`) leaves them unused, as the preprocessor decides per
translation unit. The
probe requires the whole x86-64-v3 set (AVX2, FMA, BMI1/2, LZCNT, MOVBE, F16C)
and OS support for the YMM state. A build whose compiler target already has
AVX2 (`-march=native` on an AVX2 host, `-march=x86-64-v3`, `/arch:AVX2`) calls
its kernels directly with no check. The rest of the library, including the
encoders' codebook searches and PCM conversion, keeps the target's
instructions. pffft-neo separately dispatches real FFTs by CPU and transform size, so the
last bits of the output can differ between two CPUs with AVX2 (the 256-point
transform runs with 8 lanes on Zen 3 since 2.6.17, and with 4 elsewhere). 32-bit x86 builds, universal macOS builds (several
`CMAKE_OSX_ARCHITECTURES`) and non-x86 targets do not dispatch; MinGW GCC
dispatches only when its assembler accepts `-muse-unaligned-vector-move`
(binutils 2.38 or later), since GCC does not align the Windows x64 stack for
32-byte spills (MinGW and Cygwin). GCC's LTO link drops `-Wa` options when its
inputs disagree on them, so those AVX2 copies are always compiled without LTO
(`-fno-lto`), however LTO was enabled (`MBELIB_ENABLE_LTO`,
`CMAKE_INTERPROCEDURAL_OPTIMIZATION` or `-flto` in `CMAKE_C_FLAGS`), and keep
the option in the shipped objects, static library included. The copies are built as the object library
`mbe-avx2-kernels` inside both libraries; its target options carry everything
that depends on the configuration, since the Xcode generator cannot generate
configuration-dependent per-source options (configure refuses such source
properties). The configure log reports the decision (`AVX2 dispatch: ...`).

In Debug builds the AVX2 copy produces exactly the output of a Debug build for
`-march=x86-64-v3` (both round every multiply and add separately), so the
golden hashes cover both paths. In optimized builds the AVX2 copy contracts
multiply-adds into FMAs as a v3 build does.

### Host tuning (`MBELIB_ENABLE_NATIVE`)

`MBELIB_ENABLE_NATIVE` (default ON) tunes the libraries' Release,
RelWithDebInfo and MinSizeRel configurations for the CPU of the build host:
`-march=native` on x86 and `-mcpu=native` on ARM with GCC and Clang, and with
MSVC or clang-cl on an x86/x64 host the highest of `/arch:AVX512`, `/arch:AVX2`
and `/arch:AVX` that a configure-time CPUID/XGETBV probe finds the CPU and OS
support (cached for the build directory and compiler) and that the compiler
accepts; an ignored or rejected option (an older toolset without
`/arch:AVX512`) falls back to the next lower level. Debug configurations are never tuned,
so their golden hashes, sanitizers and coverage keep the baseline target. The
flags stay private to the library targets (and the tests that select their
kernels); they never reach the exported CMake targets or `libmbe-neo.pc`. In a
tuned configuration the AVX2 copies are not built; an AVX2 host calls the AVX2
kernels directly.

CMake tunes nothing, and says why, when it would be unsafe or would override
your choice: when cross-compiling or `CMAKE_C_COMPILER_TARGET` is set, for
Android, iOS or Emscripten targets (also an Apple device SDK selected only by
`CMAKE_OSX_SYSROOT`), when `CMAKE_OSX_ARCHITECTURES` names several
architectures or another than the host's, when the compiler command
(`CC="gcc -march=x86-64"`), `CMAKE_C_FLAGS` or a release-like
`CMAKE_C_FLAGS_<CONFIG>` already contains `-march=`, `-mcpu=`, `/arch:` or
`-arch` (distribution flags such as makepkg's `-march=x86-64` included, quoted
or not), when MSVC's `CL` or `_CL_` environment variable does, or when the
compiler rejects the option. MinGW and Cygwin GCC are tuned only together with
the assembler's `-muse-unaligned-vector-move`, for the same stack-alignment
reason as the dispatch; since that option reaches every unit and would not
survive an LTO link, such a tuned build compiles every unit without LTO,
whatever enabled it.

A binary built with the default runs only on CPUs with the build host's
instruction set. **Packagers and CI that ship binaries pass
`-DMBELIB_ENABLE_NATIVE=OFF`**, which keeps the compiler's default target
(x86-64 v1/SSE2 on x86-64) and, on x86-64, the run-time AVX2 dispatch. To
choose another target, pass it in `CMAKE_C_FLAGS`, which also turns the tuning
off.

### 32-bit targets

On 32-bit ARM, the option preserves the toolchain's FPU selection. A VFP-only
target builds with scalar FFT code and a configure status message explaining
the fallback. To enable NEON on a compatible CPU, pass
`-DCMAKE_C_FLAGS=-mfpu=neon` along with `-DMBELIB_ENABLE_SIMD=ON`, preserving
any other compiler flags your toolchain needs. Targets that already enable NEON,
including AArch64, use it without additional flags. CMake does not change the
ARM floating-point ABI.

The existing 32-bit x86 behavior is different: enabling the option requests
SSE2 code generation and requires an SSE2-capable CPU. Leave the option OFF for
baseline i386 portability. Measure scalar and SIMD performance on your own core
with a representative workload before choosing a configuration.

### AArch64 with the distributions' GCC

From 2.6.15 the library and its tests build with the GCC that Debian 12 and
Raspberry Pi OS ship for AArch64 (12.2) and with Ubuntu 22.04's (11.4); CI
builds and tests both on an Arm runner. In 2.6.14, and in the library since
2.4.0, a Release build (`-O3`) stops with an internal compiler error under GCC
12.1 and 12.2 (GCC PR 108608, fixed in 12.3), and the tests of 2.6.13 and
2.6.14 do not build with GCC 11.4 for AArch64.

SVE builds with GCC 12.2 or 12.3 are not supported: those compilers generate
wrong code for parts of the AMBE encoders when SVE is enabled (#250). GCC
12.4.0, 13.3.0 and 14.2.0 were checked and do not; GCC 13.1 and 13.2 predate
the upstream fix of one of the two. A build without SVE is not affected, but
note that a Release-like build tunes for the host by default: on a host with
SVE (Neoverse N2, V1 or V2, for example) `MBELIB_ENABLE_NATIVE` enables it.
Raspberry Pi boards have no SVE. With GCC 12.2 or 12.3 on an SVE host,
configure with `-DMBELIB_ENABLE_NATIVE=OFF` and no SVE option of your own.

## Debug Information

The install rules do not strip binaries. If users request debug information
through their compiler flags or build type, the build and installation process
should preserve it.

## Non-Recursive Build Structure

pffft-neo is fetched as a SHA-256-verified commit archive, or supplied with
`FETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT` for offline builds. Its top-level CMake
project is not configured; the build remains C99-only. See
[dependency management](dependencies.md) for cache, update and rollback steps.

The project uses one top-level CMake build graph with explicit source lists. It
does not rely on recursive make invocations to build cross-dependent
subdirectories.

## Repeatable Builds

To repeat a build from the same source tree, toolchain, options, and environment:

```sh
rm -rf build/repeatable
cmake -S . -B build/repeatable -DCMAKE_BUILD_TYPE=Release
cmake --build build/repeatable -j
ctest --test-dir build/repeatable --output-on-failure
```

For release packages, use the tagged release workflow or reproduce its documented
steps from `.github/workflows/ci.yml`.

Known limits:

- Floating-point optimization and SIMD choices can affect generated code and
  output across architectures.
- Binary identity across different compilers, operating systems, or CMake
  generators is not guaranteed.
- Release artifacts should be compared within the same source, toolchain,
  platform, build options, and packaging environment.

## Installation Conventions

Install with CMake:

```sh
cmake --install build/dev-release --prefix /usr/local
```

A generator with several configurations (Visual Studio, Xcode, Ninja Multi-Config) needs `--config Release` too.

On POSIX systems, staged packaging can use `DESTDIR`:

```sh
DESTDIR="$PWD/pkgroot" cmake --install build/dev-release --prefix /usr
```

Uninstall from the same build directory:

```sh
cmake --build build/dev-release --target uninstall
```

## API Reference

With [Doxygen](https://www.doxygen.nl) installed, this writes the reference of the public API and the examples to
`build/docs/html`:

```sh
cmake --preset dev-debug -DMBELIB_BUILD_DOCS=ON
cmake --build --preset dev-debug --target docs
```

## Developer Setup

Optional local hooks, which format on commit and run the CI-style checks before a push:

```sh
tools/install-git-hooks.sh
```
