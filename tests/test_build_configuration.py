#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Checks of the per-configuration build settings and the host-tuning rules.

The rules of cmake/MbeNativeArch.cmake run first, in CMake script mode: when
host tuning must not apply (cross-compiling, a compiler target, an Apple
device SDK, foreign or several OSX architectures, a target ISA in the compiler
command, the C flags or MSVC's CL/_CL_ environment), and the MinGW/Cygwin GCC
assembler requirement.

Then the source tree is configured with Ninja and Ninja Multi-Config, using
the parent build's PFFFT sources, and the generated compile commands are read
(only (l) and (m) build anything):

  (a) Ninja Multi-Config, LTO on, host tuning off, with or without
      CMAKE_BUILD_TYPE: Release
      compiles with LTO and (64-bit targets) SIMD; Debug compiles with SIMD
      but without LTO.
  (b) Release: the libraries (and the tests that select their kernels) get
      the native flag when the configure log reports one; Debug never does.
  (c) a target ISA in CMAKE_C_FLAGS or the compiler command: no native flag.
  (d) MBELIB_ENABLE_NATIVE=OFF: no native flag.
  (e) Ninja Multi-Config with only Debug targeting AVX2: Release still builds
      the AVX2 kernel copies.
  (f) Release with host tuning and LTO: LTO stays on, except that tuned
      MinGW/Cygwin GCC turns it off for its assembler option.
  (g) one build directory reconfigured from x86-64 to -m32 and back: the
      architecture probes follow the target.
  (h) with Clang, one build directory reconfigured for AArch64: the target
      family probes follow it.
  (i) off Apple platforms, a universal CMAKE_OSX_ARCHITECTURES list (which
      CMake ignores there) keeps the AVX2 dispatch.
  (j) a diagnostic from the native-flag probe declines host tuning and
      keeps the portable AVX2 dispatch available.
  (k) with CMAKE_C_EXTENSIONS=OFF and an ISO -std=c99 (and, with GCC,
      -fexcess-precision=standard) in CMAKE_C_FLAGS: the library, a test, a
      tool and an example still compile as GNU C99 (GCC and Clang) and, with
      GCC, with -fexcess-precision=fast last; the installed targets carry
      neither option; a parent project's own targets, declared before or
      after this one and linking either library, compile with the dialect
      and excess-precision mode of a control target of the parent's that
      links nothing (with GCC the parent's CMAKE_C_FLAGS ask for
      -fexcess-precision=standard, which the control and every consumer
      must have last); and, with GCC, test_public_thresholds compiles with
      -fexcess-precision=standard last.
  (l) with GCC, RelWithDebInfo (-O2) builds the static library with
      warnings as errors: GCC's -O2 analysis warns where -O0 and -O3 do not.
      It is skipped, with a note, for a compiler command with flags of its
      own (an argument in CMAKE_C_COMPILER_ARG1 that begins with '-'),
      which can turn those warnings off.
  (m) with GNU-style Clang whose compiler command, given -std=gnu99 and
      -ffp-eval-method=double, compiles a unit that requires FLT_EVAL_METHOD
      1, a build with -ffp-eval-method=double in CMAKE_C_FLAGS builds and
      runs test_output_clip: a bound spelled as an expression of float
      constants lies one float off the library's limit there. It is skipped,
      with a note, before it configures, for any other compiler and for a
      compiler command with flags of its own (an argument in
      CMAKE_C_COMPILER_ARG1 that begins with '-'); a launcher and its
      compiler ("ccache clang") are forwarded.
  (n) off Windows, an argument with a colon added to the compiler command
      (a definition, -DMBELIB_COLON_PROBE=a:b) reaches the library's compile
      command as one argument, and from CMake 3.25 one with an escaped
      semicolon (-DMBELIB_SEMICOLON_PROBE=a\\;b) too.

The parent's compiler command (a launcher or arguments, CMAKE_C_COMPILER_ARG1)
is forwarded to every nested configure, with any argument a scenario adds after
it: as CMAKE_C_COMPILER_ARG1 from CMake 3.25, as the configure's CC before.
The parent's CMAKE_OSX_ARCHITECTURES is forwarded to every nested configure,
so an x86_64 build on Apple Silicon keeps its target and baseline ISA option.

Where the configure log reports the run-time AVX2 dispatch, the AVX2 kernel
copies compile with its flags and MBELIB_AVX2_KERNELS in untuned
configurations and without them, empty, in tuned ones.

Build settings a developer may export (CFLAGS, CL, CMAKE_GENERATOR, ...) are
removed from the environment of every configure. The configure-only scenarios
exit 77 (skip) without Ninja, and are skipped when the forwarded compiler
command already selects a target ISA.
"""

import argparse
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

NATIVE_RE = re.compile(r"MBELIB_ENABLE_NATIVE: release-like configurations use (.+?) \(")
DISPATCH_RE = re.compile(r"AVX2 dispatch: (.+?) kernels chosen at run time")
AVX2_UNIT = "src/core/mbe_voiced_avx2.c"
LTO_FLAGS = ("-flto", "/GL")
USER_ISA = re.compile(r"(?:^|\s)[\"']?(?:-march=|-mcpu=|[-/]arch:|-arch\s)", re.I)
ISOLATED_ENV = ("CFLAGS", "CXXFLAGS", "LDFLAGS", "CL", "_CL_", "CMAKE_TOOLCHAIN_FILE", "CMAKE_OSX_ARCHITECTURES",
                "CMAKE_BUILD_TYPE", "CMAKE_CONFIGURATION_TYPES", "CMAKE_GENERATOR")
ENV = {name: value for name, value in os.environ.items() if name not in ISOLATED_ENV}

RULES_SCRIPT = r'''
include("${MBELIB_SOURCE_DIR}/cmake/MbeNativeArch.cmake")
mbelib_native_arch_skip_reason(reason)
message("REASON=[${reason}]")
if(DEFINED MSVC_PROBED)
    mbelib_native_arch_msvc_choose(flags why "${MSVC_PROBED}")
    message("FLAGS=[${flags}]")
    message("WHY=[${why}]")
endif()
if(DEFINED COMPOSE_FLAG)
    mbelib_native_arch_compose(flags why "${COMPOSE_FLAG}")
    message("FLAGS=[${flags}]")
    message("WHY=[${why}]")
endif()
'''


def check(condition, message):
    if not condition:
        sys.exit(f"FAIL: {message}")
    print(f"PASS: {message}")


def run_rules(args, environment=None, **variables):
    with tempfile.TemporaryDirectory(prefix="mbelib-native-rules-") as directory:
        script = Path(directory) / "rules.cmake"
        script.write_text(RULES_SCRIPT, encoding="utf-8")
        command = [args.cmake, f"-DMBELIB_SOURCE_DIR={Path(args.source).as_posix()}"]
        command += [f"-D{name}={value}" for name, value in variables.items()]
        command += ["-P", str(script)]
        result = subprocess.run(command, capture_output=True, text=True, timeout=120,
                                env={**ENV, **(environment or {})})
        log = result.stdout + result.stderr
        if result.returncode != 0:
            sys.exit(f"rules script failed: {' '.join(command)}\n{log}")
        return {key: value for key, value in re.findall(r"^(REASON|FLAGS|WHY)=\[(.*)\]$", log, re.M)}


def check_rules(args):
    cases = [
        ({}, r"^$"),
        ({"CMAKE_CROSSCOMPILING": "TRUE"}, r"^cross-compiling$"),
        ({"CMAKE_SYSTEM_NAME": "Android"}, r"^Android target$"),
        ({"CMAKE_SYSTEM_NAME": "iOS"}, r"^iOS target$"),
        ({"CMAKE_SYSTEM_NAME": "Emscripten"}, r"^Emscripten target$"),
        ({"CMAKE_C_COMPILER_TARGET": "aarch64-linux-gnu"}, r"^CMAKE_C_COMPILER_TARGET selects aarch64-linux-gnu$"),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_HOST_SYSTEM_PROCESSOR": "arm64",
          "CMAKE_OSX_ARCHITECTURES": "x86_64;arm64"}, r"several architectures"),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_HOST_SYSTEM_PROCESSOR": "arm64",
          "CMAKE_OSX_ARCHITECTURES": "x86_64"}, r"is not the host architecture \(arm64\)$"),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_HOST_SYSTEM_PROCESSOR": "x86_64",
          "CMAKE_OSX_ARCHITECTURES": "x86_64"}, r"^$"),
        # CMake ignores CMAKE_OSX_ARCHITECTURES off Apple platforms.
        ({"CMAKE_SYSTEM_NAME": "Linux", "CMAKE_OSX_ARCHITECTURES": "x86_64;arm64"}, r"^$"),
        # Script mode on a macOS host defines APPLE; the target system decides.
        ({"APPLE": "1", "CMAKE_SYSTEM_NAME": "Linux", "CMAKE_OSX_ARCHITECTURES": "x86_64;arm64"}, r"^$"),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_HOST_SYSTEM_PROCESSOR": "x86_64",
          "CMAKE_OSX_SYSROOT": "iphonesimulator"}, r"^CMAKE_OSX_SYSROOT selects iphonesimulator$"),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_OSX_SYSROOT":
          "/Applications/Xcode.app/Contents/Developer/Platforms/AppleTVOS.platform/Developer/SDKs/AppleTVOS.sdk"},
         r"^CMAKE_OSX_SYSROOT selects "),
        ({"CMAKE_SYSTEM_NAME": "Darwin", "CMAKE_OSX_SYSROOT": "macosx"}, r"^$"),
        ({"CMAKE_C_FLAGS": "-O2 -march=x86-64-v2"}, r"^CMAKE_C_FLAGS already selects a target ISA$"),
        ({"CMAKE_C_FLAGS": "-pipe -mcpu=cortex-a72"}, r"^CMAKE_C_FLAGS already selects"),
        ({"CMAKE_C_FLAGS": "-O2\t-march=x86-64"}, r"^CMAKE_C_FLAGS already selects"),
        ({"CMAKE_C_FLAGS": '-O2 "-march=x86-64"'}, r"^CMAKE_C_FLAGS already selects"),
        ({"CMAKE_C_FLAGS": "-O2 '-mcpu=cortex-a72'"}, r"^CMAKE_C_FLAGS already selects"),
        ({"CMAKE_C_FLAGS_RELEASE": "-O2 -arch arm64"}, r"^CMAKE_C_FLAGS_RELEASE already"),
        ({"CMAKE_C_FLAGS_RELWITHDEBINFO": "-O2 -g -march=znver3"}, r"^CMAKE_C_FLAGS_RELWITHDEBINFO already"),
        ({"CMAKE_C_FLAGS_MINSIZEREL": "/O1 /arch:AVX2"}, r"^CMAKE_C_FLAGS_MINSIZEREL already"),
        ({"CMAKE_C_FLAGS_MINSIZEREL": "/O1 -ARCH:AVX2"}, r"^CMAKE_C_FLAGS_MINSIZEREL already"),
        ({"CMAKE_C_COMPILER_ARG1": " -march=x86-64"}, r"^CMAKE_C_COMPILER_ARG1 already selects"),
        ({"CMAKE_C_COMPILER_ARG1": " gcc"}, r"^$"),
        # Only release-like configurations are tuned; neither -mtune nor an
        # option merely containing the text selects a target ISA.
        ({"CMAKE_C_FLAGS_DEBUG": "-march=x86-64"}, r"^$"),
        ({"CMAKE_C_FLAGS": "-O2 -mtune=generic"}, r"^$"),
        ({"CMAKE_C_FLAGS": "-I/opt/x-march=native"}, r"^$"),
    ]
    for variables, expected in cases:
        reason = run_rules(args, **variables)["REASON"]
        check(re.search(expected, reason) is not None, f"rule {variables}: {reason!r}")
    env_cases = [
        ({"CL": "/arch:AVX"}, {"MSVC": "TRUE"}, r"^the CL environment variable already selects"),
        ({"_CL_": "/O2 /arch:AVX2"}, {"CMAKE_C_COMPILER_FRONTEND_VARIANT": "MSVC"},
         r"^the _CL_ environment variable already selects"),
        ({"CL": "/arch:AVX"}, {}, r"^$"),
    ]
    for environment, variables, expected in env_cases:
        reason = run_rules(args, environment, **variables)["REASON"]
        check(re.search(expected, reason) is not None, f"rule env {environment} {variables}: {reason!r}")
    compose_cases = [
        ({"CMAKE_C_COMPILER_ID": "GNU"}, r"^-march=native$"),
        ({"WIN32": "1", "CMAKE_C_COMPILER_ID": "Clang"}, r"^-march=native$"),
        ({"WIN32": "1", "CMAKE_C_COMPILER_ID": "GNU", "MBELIB_C_HAS_UNALIGNED_VECTOR_MOVE": "1"},
         r"^-march=native;-Wa,-muse-unaligned-vector-move$"),
        ({"CYGWIN": "1", "CMAKE_C_COMPILER_ID": "GNU", "MBELIB_C_HAS_UNALIGNED_VECTOR_MOVE": "1"},
         r"^-march=native;-Wa,-muse-unaligned-vector-move$"),
        ({"WIN32": "1", "CMAKE_C_COMPILER_ID": "GNU", "MBELIB_C_HAS_UNALIGNED_VECTOR_MOVE": "0"}, r"^$"),
    ]
    msvc_cases = [
        ({"MSVC_PROBED": "AVX512", "MBELIB_C_HAS_ARCH_AVX512": "1"}, r"^/arch:AVX512$"),
        # An older toolset ignores (D9002) or rejects /arch:AVX512: the next level.
        ({"MSVC_PROBED": "AVX512", "MBELIB_C_HAS_ARCH_AVX512": "0", "MBELIB_C_HAS_ARCH_AVX2": "1"}, r"^/arch:AVX2$"),
        ({"MSVC_PROBED": "AVX2", "MBELIB_C_HAS_ARCH_AVX2": "0", "MBELIB_C_HAS_ARCH_AVX": "1"}, r"^/arch:AVX$"),
        ({"MSVC_PROBED": "AVX2", "MBELIB_C_HAS_ARCH_AVX2": "0", "MBELIB_C_HAS_ARCH_AVX": "0"}, r"^$"),
        # Never a level above what the CPU has.
        ({"MSVC_PROBED": "AVX", "MBELIB_C_HAS_ARCH_AVX512": "1", "MBELIB_C_HAS_ARCH_AVX": "0"}, r"^$"),
        ({"MSVC_PROBED": ""}, r"^$"),
    ]
    for variables, expected in msvc_cases:
        result = run_rules(args, **variables)
        check(re.search(expected, result["FLAGS"]) is not None, f"MSVC level {variables}: {result}")
        if expected == r"^$":
            check(bool(result["WHY"]), f"MSVC level {variables} says why: {result['WHY']!r}")
    for variables, expected in compose_cases:
        result = run_rules(args, COMPOSE_FLAG="-march=native", **variables)
        check(re.search(expected, result["FLAGS"]) is not None, f"compose {variables}: {result}")
        if expected == r"^$":
            check("-muse-unaligned-vector-move" in result["WHY"], f"compose {variables} says why: {result['WHY']!r}")


def cmake_version(args):
    if not hasattr(args, "cmake_version"):
        out = subprocess.run([args.cmake, "--version"], capture_output=True, text=True, check=True, timeout=60,
                             env=ENV).stdout
        match = re.search(r"version (\d+)\.(\d+)", out)
        args.cmake_version = (int(match.group(1)), int(match.group(2))) if match else (0, 0)
    return args.cmake_version


def configure(args, build, generator, *options, source=None, compiler_args=()):
    # CC can be a launcher ("ccache gcc") or carry arguments ("gcc -pipe");
    # CMake keeps the rest of that command in ARG1. A command with arguments
    # (the parent's, then compiler_args) reaches the nested configure as
    # CMAKE_C_COMPILER_ARG1 beside CMAKE_C_COMPILER from CMake 3.25, as
    # written. CMake 3.20 to 3.22 ignore an ARG1 set that way (3.23 and 3.24
    # were not tried), so there it goes as the nested configure's CC, as a
    # user gives it: an argument with an escaped semicolon is then not
    # forwarded as written. A CMAKE_C_COMPILER list would split it at colons.
    tail = " ".join(part for part in (args.c_compiler_arg1.strip(), *compiler_args) if part)
    env = ENV
    command = [
        args.cmake, "-S", source or args.source, "-B", str(build), "-G", generator,
        f"-DCMAKE_MAKE_PROGRAM={args.ninja}",
        f"-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT={args.pffft_source}",
        "-DFETCHCONTENT_FULLY_DISCONNECTED=ON",
    ]
    if tail and cmake_version(args) < (3, 25):
        # The executable is quoted, as CMake's CC parser takes a path with a
        # space only quoted; the arguments stay as written.
        env = {**ENV, "CC": f'"{args.c_compiler}" {tail}'}
    else:
        command.append(f"-DCMAKE_C_COMPILER={args.c_compiler}")
        if tail:
            command.append(f"-DCMAKE_C_COMPILER_ARG1= {tail}")
    # The examples stay off unless a scenario asks for them (CMake keeps the
    # first of two -D settings of one variable).
    if not any(option.startswith("-DMBELIB_BUILD_EXAMPLES=") for option in options):
        command.append("-DMBELIB_BUILD_EXAMPLES=OFF")
    # The parent's macOS architectures (x86_64 on Apple Silicon) pick the
    # target the baseline ISA option was chosen for.
    if args.osx_architectures:
        command.append(f"-DCMAKE_OSX_ARCHITECTURES={args.osx_architectures.replace(',', ';')}")
    command += options
    result = subprocess.run(command, capture_output=True, text=True, timeout=600, env=env)
    log = result.stdout + result.stderr
    if result.returncode != 0:
        sys.exit(f"configure failed: {' '.join(command)} (CC={env.get('CC', '')!r})\n{log}")
    return log


def commands(args, build, target, ninja_file=None):
    command = [args.ninja, "-C", str(build)]
    if ninja_file:
        command += ["-f", ninja_file]
    command += ["-t", "commands", target]
    return subprocess.run(command, capture_output=True, text=True, check=True, timeout=120,
                          env=ENV).stdout.splitlines()


def compile_line(lines, source):
    """The compile command of one source file (forward or back slashes, quoted or not)."""
    pattern = re.compile(r"[\\/]" + re.escape(source).replace("/", r"[\\/]") + r"[\"']?(\s|$)")
    matches = [line for line in lines if pattern.search(line) and (" -c " in line or " /c " in line)]
    if not matches:
        sys.exit(f"no compile command for {source}")
    return matches[0]


def tokens_of(line):
    try:
        return shlex.split(line)
    except ValueError:
        return line.split()


def has_lto(line):
    return any(token.startswith(LTO_FLAGS) for token in tokens_of(line))


def pointer_size(build):
    for path in (build / "CMakeFiles").glob("*/CMakeCCompiler.cmake"):
        match = re.search(r'set\(CMAKE_C_SIZEOF_DATA_PTR "(\d+)"\)', path.read_text(encoding="utf-8"))
        if match:
            return int(match.group(1))
    sys.exit(f"no CMAKE_C_SIZEOF_DATA_PTR in {build}")


def dispatch_flags_of(log):
    match = DISPATCH_RE.search(log)
    return match.group(1).split() if match else None


def check_dispatch(args, build, log, expect_copies, name, ninja_file=None):
    flags = dispatch_flags_of(log)
    if flags is None:
        print(f"note: no run-time AVX2 dispatch for this target; {name} dispatch checks skipped")
        return
    tokens = tokens_of(compile_line(commands(args, build, "mbe-shared", ninja_file), AVX2_UNIT))
    # MBELIB_AVX2_KERNELS decides whether the copies have code. Host tuning may
    # supply the same options for its own reasons (/arch:AVX2, MinGW's
    # -Wa,-muse-unaligned-vector-move), so only a present copy needs them.
    kernels = any(re.search(r"(^|[-/]D)MBELIB_AVX2_KERNELS=1$", t) for t in tokens)
    if expect_copies:
        check(kernels and all(flag in tokens for flag in flags),
              f"{name}: the AVX2 kernel copies compile with {' '.join(flags)}")
        if "-Wa,-muse-unaligned-vector-move" in flags:
            check("-fno-lto" in tokens, f"{name}: the AVX2 kernel copies compile without LTO")
    else:
        check(not kernels, f"{name}: the AVX2 kernel copies compile empty")


def compiler_id(build):
    for path in (build / "CMakeFiles").glob("*/CMakeCCompiler.cmake"):
        text = path.read_text(encoding="utf-8")
        match = re.search(r'set\(CMAKE_C_COMPILER_ID "([^"]*)"\)', text)
        if match:
            frontend = re.search(r'set\(CMAKE_C_COMPILER_FRONTEND_VARIANT "([^"]*)"\)', text)
            return match.group(1), frontend.group(1) if frontend else ""
    sys.exit(f"no CMAKE_C_COMPILER_ID in {build}")


def last_option(tokens, prefix):
    found = [token for token in tokens if token.startswith(prefix)]
    return found[-1] if found else None


def native_flags_of(log):
    match = NATIVE_RE.search(log)
    return match.group(1).split() if match else None


def library_tokens(args, build, ninja_file=None):
    return tokens_of(compile_line(commands(args, build, "mbe-shared", ninja_file), "src/core/mbelib.c"))


def scenario_multi_config(args, work, name, *options, source=None):
    build = work / name
    # Host tuning stays off: on MinGW/Cygwin GCC it turns LTO off on purpose
    # (scenario_native_lto checks that).
    log = configure(args, build, "Ninja Multi-Config", "-DMBELIB_ENABLE_LTO=ON", "-DMBELIB_BUILD_TESTS=OFF",
                    "-DMBELIB_ENABLE_NATIVE=OFF", *options, source=source)
    release = compile_line(commands(args, build, "mbe-shared", "build-Release.ninja"), "src/core/mbelib.c")
    debug = compile_line(commands(args, build, "mbe-shared", "build-Debug.ninja"), "src/core/mbelib.c")
    simd = pointer_size(build) == 8
    expect = "with" if simd else "without"
    check(("MBELIB_ENABLE_SIMD=1" in release) == simd, f"({name}) multi-config Release compiles {expect} SIMD")
    check(("MBELIB_ENABLE_SIMD=1" in debug) == simd, f"({name}) multi-config Debug compiles {expect} SIMD")
    if "IPO/LTO not supported" in log:
        print("note: the compiler does not support IPO; LTO checks skipped")
    else:
        check(has_lto(release), f"({name}) multi-config Release compiles with LTO")
    check(not has_lto(debug), f"({name}) multi-config Debug compiles without LTO")
    check_dispatch(args, build, log, True, f"({name}) multi-config Release", "build-Release.ninja")
    check_dispatch(args, build, log, True, f"({name}) multi-config Debug", "build-Debug.ninja")


def scenario_debug_avx2_only(args, work):
    """(e) Only Debug targets AVX2: portable Release still dispatches."""
    if not args.user_isa.startswith("-march=x86-64"):
        print("note: not an x86-64 GNU-style compiler; (e) skipped")
        return
    build = work / "debug-avx2-only"
    log = configure(args, build, "Ninja Multi-Config", "-DMBELIB_BUILD_TESTS=OFF", "-DMBELIB_ENABLE_NATIVE=OFF",
                    "-DCMAKE_C_FLAGS_DEBUG=-O0 -g -mavx2 -mfma")
    if pointer_size(build) != 8:
        print("note: not a 64-bit target; (e) skipped")
        return
    check(dispatch_flags_of(log) is not None, "(e) the AVX2 dispatch stays on")
    check_dispatch(args, build, log, True, "(e) multi-config Release", "build-Release.ninja")


def scenario_native_lto(args, work):
    """(f) Host tuning with LTO: LTO stays on, except where tuning needs MinGW's assembler option."""
    build = work / "native-lto"
    log = configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF",
                    "-DMBELIB_ENABLE_LTO=ON")
    flags = native_flags_of(log) or []
    tokens = library_tokens(args, build)
    if "-Wa,-muse-unaligned-vector-move" in flags:
        check("IPO/LTO off:" in log, "(f) tuned MinGW/Cygwin GCC reports LTO off")
        check("-fno-lto" in tokens and tokens.index("-fno-lto") > max(
            (i for i, t in enumerate(tokens) if t.startswith("-flto")), default=-1),
            "(f) tuned MinGW/Cygwin GCC compiles without LTO")
    elif "IPO/LTO not supported" in log:
        print("note: the compiler does not support IPO; (f) skipped")
    else:
        check(has_lto(" ".join(tokens)), "(f) host tuning keeps LTO")


def scenario_target_change(args, work):
    """(g) Reconfiguring one build directory for another target probes the architecture again."""
    if not args.user_isa.startswith("-march=x86-64"):
        print("note: not an x86 GNU-style compiler; (g) skipped")
        return
    build = work / "target-change"
    common = ("-DCMAKE_BUILD_TYPE=Debug", "-DMBELIB_BUILD_TESTS=OFF", "-DMBELIB_ENABLE_SIMD=ON")
    first = configure(args, build, "Ninja", *common)
    if pointer_size(build) != 8 or dispatch_flags_of(first) is None:
        print("note: no 64-bit x86 dispatch to start from; (g) skipped")
        return
    command = [args.cmake, "-S", args.source, "-B", str(build), "-DCMAKE_C_FLAGS=-m32"]
    result = subprocess.run(command, capture_output=True, text=True, timeout=600, env=ENV)
    if result.returncode != 0:
        print("note: no 32-bit multilib for this compiler; (g) skipped")
        return
    log = result.stdout + result.stderr
    check("AVX2 dispatch: off (not an x86-64 target)" in log, "(g) a -m32 reconfigure turns the AVX2 dispatch off")
    check_dispatch(args, build, log, False, "(g) -m32 reconfigure")
    log = configure(args, build, "Ninja", *common, "-DCMAKE_C_FLAGS=")
    check(dispatch_flags_of(log) is not None, "(g) reconfiguring back to x86-64 turns it on again")


def scenario_osx_architectures_elsewhere(args, work):
    """(i) Off Apple platforms CMAKE_OSX_ARCHITECTURES is ignored: a universal list keeps the dispatch."""
    if not args.user_isa.startswith("-march=x86-64") or args.osx_architectures or sys.platform == "darwin":
        print("note: not a non-Apple x86 GNU-style compiler; (i) skipped")
        return
    build = work / "osx-architectures-elsewhere"
    log = configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF",
                    "-DMBELIB_ENABLE_NATIVE=OFF", "-DCMAKE_OSX_ARCHITECTURES=x86_64;arm64")
    if pointer_size(build) != 8:
        print("note: not a 64-bit target; (i) skipped")
        return
    check(dispatch_flags_of(log) is not None, "(i) a universal CMAKE_OSX_ARCHITECTURES off Apple keeps the dispatch")
    check_dispatch(args, build, log, True, "(i) universal CMAKE_OSX_ARCHITECTURES off Apple")


def cache_value(build, name):
    match = re.search(rf"^{re.escape(name)}:[A-Z]+=(.*)$", (build / "CMakeCache.txt").read_text(), re.M)
    return match.group(1) if match else None


def scenario_family_change(args, work):
    """(h) Reconfiguring one build directory for another architecture family probes it again (Clang)."""
    if not args.user_isa.startswith("-march=x86-64") or "clang" not in Path(args.c_compiler).name:
        print("note: not Clang on x86; (h) skipped")
        return
    build = work / "family-change"
    configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF")
    check(cache_value(build, "MBELIB_NATIVE_TARGET_X86") == "1", "(h) the first configure probes x86")
    command = [args.cmake, "-S", args.source, "-B", str(build), "-DCMAKE_C_FLAGS=--target=aarch64-linux-gnu"]
    result = subprocess.run(command, capture_output=True, text=True, timeout=600, env=ENV)
    if result.returncode != 0:
        print("note: this Clang cannot configure for AArch64; (h) skipped")
        return
    check(cache_value(build, "MBELIB_NATIVE_TARGET_X86") != "1"
          and cache_value(build, "MBELIB_NATIVE_TARGET_ARM") == "1",
          "(h) an AArch64 reconfigure probes the ARM family")


def scenario_release(args, work):
    build = work / "release"
    log = configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=ON")
    flags = native_flags_of(log)
    if flags is None:
        reason = re.search(r"MBELIB_ENABLE_NATIVE: not tuning for the build host: (.*)", log)
        check(reason is not None, "(b) Release reports why it does not tune for the host")
        print(f"note: no native tuning on this host ({reason.group(1)})")
        return None
    flag = flags[0]
    check(all(f in library_tokens(args, build) for f in flags), f"(b) Release library compiles with {flags}")
    check_dispatch(args, build, log, False, "(b) tuned Release")
    golden = tokens_of(compile_line(commands(args, build, "test_golden_pcm"), "tests/test_golden_pcm.c"))
    check(flag in golden, f"(b) Release test_golden_pcm compiles with {flag}")
    api = tokens_of(compile_line(commands(args, build, "test_api"), "tests/test_api.c"))
    check(flag not in api, f"(b) Release test_api compiles without {flag}")
    debug = work / "debug"
    debug_log = configure(args, debug, "Ninja", "-DCMAKE_BUILD_TYPE=Debug", "-DMBELIB_BUILD_TESTS=OFF",
                          "-DMBELIB_ENABLE_SIMD=ON")
    check(flag not in library_tokens(args, debug), f"(b) Debug library compiles without {flag}")
    check_dispatch(args, debug, debug_log, True, "(b) Debug")
    return flag


def scenario_no_native(args, work, flag, name, *options, requested="", compiler_args=()):
    build = work / re.sub(r"\W+", "-", name)
    log = configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF", *options,
                    compiler_args=compiler_args)
    check(native_flags_of(log) is None, f"{name}: configure reports no native flag")
    if flag:
        # The user may request the very option tuning would add (/arch:AVX on
        # an AVX-only host): only the requested copies may be there.
        expected = tokens_of(requested).count(flag)
        count = library_tokens(args, build).count(flag)
        check(count == expected, f"{name}: library compiles with {flag} {count} times, as requested ({expected})")
    return build, log


def scenario_compiler_arguments(args, work):
    """(n) An argument of the compiler command reaches a nested build unchanged."""
    # A definition, which every GNU-style compiler accepts in CMake's
    # compile-only compiler check, unlike a linker option under -Werror.
    if sys.platform == "win32" or args.user_isa.startswith("/"):
        print("note: no GNU-style compiler command here; (n) skipped")
        return
    argument = "-DMBELIB_COLON_PROBE=/opt/mbelib-a:/opt/mbelib-b"
    build = work / "n-compiler-arguments"
    configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF",
              compiler_args=(argument,))
    tokens = library_tokens(args, build)
    check(argument in tokens, "(n) a compiler argument with a colon reaches the library's compile command intact")
    check("/opt/mbelib-b" not in tokens and "-DMBELIB_COLON_PROBE=/opt/mbelib-a" not in tokens,
          "(n) the argument is not split")
    if cmake_version(args) < (3, 25):
        print("note: CMake before 3.25 takes the arguments from CC; (n) escaped-semicolon check skipped")
        return
    build = work / "n-semicolon"
    configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF",
              compiler_args=("-DMBELIB_SEMICOLON_PROBE=a\\;b",))
    tokens = library_tokens(args, build)
    check("-DMBELIB_SEMICOLON_PROBE=a;b" in tokens,
          "(n) a compiler argument with an escaped semicolon reaches the library's compile command as one argument")


def scenario_native_warning(args, work, flag):
    """(j) A native flag accepted with a warning must not reach a -Werror build."""
    if not flag or not flag.startswith("-m"):
        print("note: no GNU-style native flag on this host; (j) skipped")
        return
    # Inject the diagnostic only into the native-flag probe, as Clang 18 does
    # for AVX10/AVX-512 on some hosts. Other probes and library code stay clean.
    header = work / "native warning.h"
    header.write_text("#if defined(MBELIB_C_HAS_MARCH_NATIVE) || defined(MBELIB_C_HAS_MCPU_NATIVE)\n"
                      "#warning native tuning diagnostic\n#endif\n", encoding="utf-8")
    build, log = scenario_no_native(args, work, flag, "(j) native flag diagnostic",
                                   f'-DCMAKE_REQUIRED_FLAGS=-include "{header.as_posix()}"')
    check(f"rejects {flag}" in log, "(j) configure explains why the native flag is rejected")
    check_dispatch(args, build, log, True, "(j) native flag diagnostic")


def scenario_dialect_and_excess_precision(args, work):
    """(k) The project's own C dialect and GCC's excess-precision mode, after any user flag."""
    build = work / "dialect"
    options = ("-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=ON", "-DMBELIB_BUILD_TOOLS=ON",
               "-DMBELIB_BUILD_EXAMPLES=ON", "-DCMAKE_C_EXTENSIONS=OFF")
    configure(args, build, "Ninja", *options)
    identity, frontend = compiler_id(build)
    gnu_style = identity in ("GNU", "Clang", "AppleClang") and frontend != "MSVC"
    if not gnu_style:
        print(f"note: {identity} ({frontend or 'no frontend variant'}) has no -std or -fexcess-precision; "
              "(k) checks only that the installed targets carry no compile option")
    else:
        user = "-std=c99 -fexcess-precision=standard" if identity == "GNU" else "-std=c99"
        configure(args, build, "Ninja", *options, f"-DCMAKE_C_FLAGS={user}")
        units = (("mbe-shared", "src/core/mbelib.c"), ("mbe-static", "src/core/mbelib.c"),
                 ("test_api", "tests/test_api.c"), ("gen_golden", "tools/gen_golden.c"),
                 ("example_print_version", "examples/print_version.c"))
        for target, source in units:
            tokens = tokens_of(compile_line(commands(args, build, target), source))
            check(last_option(tokens, "-std=") == "-std=gnu99", f"(k) {target} compiles {source} as GNU C99")
            precision = last_option(tokens, "-fexcess-precision=")
            if identity == "GNU":
                check(precision == "-fexcess-precision=fast",
                      f"(k) {target} compiles {source} with -fexcess-precision=fast last")
            else:
                # Clang gets none of this project's; only what the compiler
                # command itself carries (CC="clang ...").
                caller = last_option(tokens_of(args.c_compiler_arg1), "-fexcess-precision=")
                check(precision == caller, f"(k) {target} compiles {source} with no -fexcess-precision of its own")
        if identity == "GNU":
            # The caller of the public thresholds stays in ISO C's mode.
            thresholds = tokens_of(compile_line(commands(args, build, "test_public_thresholds"),
                                                "tests/test_public_thresholds.c"))
            check(last_option(thresholds, "-fexcess-precision=") == "-fexcess-precision=standard",
                  "(k) test_public_thresholds compiles with -fexcess-precision=standard last")
    # Where CMake stages the installed targets' files depends on its version
    # (CMakeFiles/Export/<hash>/ or CMakeFiles/Export/lib/cmake/mbe-neo/).
    targets = sorted((build / "CMakeFiles" / "Export").rglob("mbe-neoTargets.cmake"))
    check(len(targets) == 1, f"(k) the configure writes the installed targets' file ({len(targets)} found)")
    for path in sorted(targets[0].parent.glob("*.cmake")):
        text = path.read_text(encoding="utf-8")
        check("INTERFACE_COMPILE_OPTIONS" not in text and "excess-precision" not in text
              and "C_EXTENSIONS" not in text, f"(k) {path.name} carries no compile option or dialect")
    if not gnu_style:
        return
    # A parent project that builds this one with add_subdirectory() keeps its
    # own dialect and excess-precision mode, and gets no option of this
    # project's, on targets declared before and after it that link either
    # library: each compiles as a control target of the parent's that links
    # nothing does (the compiler command may carry its own mode).
    # With GCC the parent asks for -fexcess-precision=standard in its own
    # CMAKE_C_FLAGS, and that must stay the last mode of the control and of
    # every consumer: a mode this project leaked into the parent's flags would
    # reach the control as well, and agreement alone would not show it.
    standard = "-fexcess-precision=standard"
    parent_flags = (f"-DCMAKE_C_FLAGS={standard}",) if identity == "GNU" else ()
    nested, parents = parent_project(args, work, *parent_flags)
    control = tokens_of(compile_line(commands(args, nested, "parent_control"), "parent_control.c"))
    check(last_option(control, "-std=") == "-std=c99", "(k) the parent's control target compiles as ISO C99")
    if identity == "GNU":
        check(last_option(control, "-fexcess-precision=") == standard,
              f"(k) the parent's control target compiles with {standard} last")
    for name in parents:
        tokens = tokens_of(compile_line(commands(args, nested, name), f"{name}.c"))
        for prefix in ("-std=", "-fexcess-precision="):
            check(last_option(tokens, prefix) == last_option(control, prefix),
                  f"(k) the parent's {name} has the control target's last {prefix} "
                  f"({last_option(tokens, prefix)}, {last_option(control, prefix)})")
        if identity == "GNU":
            check(last_option(tokens, "-fexcess-precision=") == standard,
                  f"(k) the parent's {name} compiles with {standard} last")
    library = tokens_of(compile_line(commands(args, nested, "mbe-shared"), "src/core/mbelib.c"))
    check(last_option(library, "-std=") == "-std=gnu99", "(k) the library inside the parent compiles as GNU C99")
    if identity != "GNU":
        return
    check(last_option(library, "-fexcess-precision=") == "-fexcess-precision=fast",
          "(k) the library inside the parent compiles with -fexcess-precision=fast")


def parent_project(args, work, *options):
    """A parent project that adds this one: a control target linking nothing, and
    targets before and after add_subdirectory() linking either library."""
    parent = work / "parent"
    parent.mkdir()
    lines = ["cmake_minimum_required(VERSION 3.20)", "project(parent LANGUAGES C)", "set(CMAKE_C_STANDARD 99)",
             "set(CMAKE_C_EXTENSIONS OFF)"]
    (parent / "parent_control.c").write_text("int main(void) { return 0; }\n", encoding="utf-8")
    lines.append("add_executable(parent_control parent_control.c)")
    parents = []
    for place in ("before", "after"):
        if place == "after":
            lines.append(f'add_subdirectory("{Path(args.source).resolve().as_posix()}" mbelib)')
        for library in ("mbe-static", "mbe-shared"):
            target = f"parent_{place}_{library.replace('-', '_')}"
            (parent / f"{target}.c").write_text("int main(void) { return 0; }\n", encoding="utf-8")
            lines += [f"add_executable({target} {target}.c)", f"target_link_libraries({target} PRIVATE {library})"]
            parents.append(target)
    (parent / "CMakeLists.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    nested = work / "parent-build"
    configure(args, nested, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=OFF", *options,
              source=str(parent))
    return nested, parents


def scenario_wide_evaluation(args, identity, frontend):
    """(m) With GNU-style Clang, test_output_clip builds and passes with float arithmetic evaluated in double."""
    if identity not in ("Clang", "AppleClang") or frontend == "MSVC":
        print(f"note: {identity} ({frontend or 'no frontend variant'}) is not GNU-style Clang; (m) skipped")
        return
    flags = [token for token in tokens_of(args.c_compiler_arg1) if token.startswith("-")]
    if flags:
        print(f"note: the compiler command has flags of its own ({' '.join(flags)}); (m) skipped")
        return
    # The build runs a program it builds, so it lives in the directory CTest
    # runs this script in, the build's binary directory, where the project's
    # test executables run, and not in the system's temporary directory
    # (which may not allow running programs).
    with tempfile.TemporaryDirectory(prefix="mbelib-wide-evaluation-", dir=os.getcwd()) as directory:
        wide_evaluation_build(args, Path(directory))


def wide_evaluation_build(args, build):
    """(m) once the compiler command qualifies: the FLT_EVAL_METHOD unit, then the build and its run."""
    probe = build / "flt_eval_method_probe.c"
    probe.write_text("#include <float.h>\n"
                     "#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 1\n"
                     "#error FLT_EVAL_METHOD is not 1\n"
                     "#endif\n"
                     "int mbe_flt_eval_method_probe(void);\n"
                     "int mbe_flt_eval_method_probe(void) { return 0; }\n", encoding="utf-8")
    command = [args.c_compiler, *tokens_of(args.c_compiler_arg1), "-std=gnu99", "-ffp-eval-method=double", "-c",
               str(probe), "-o", str(build / "flt_eval_method_probe.o")]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120, env=ENV)
    if result.returncode != 0:
        print(f"note: {' '.join(command)} does not evaluate floats in double; (m) skipped\n"
              + (result.stdout + result.stderr)[-2000:])
        return
    # Host tuning off, so that the build does not depend on the host's ISA.
    # Warnings are not errors in this build alone. It checks run-time
    # behaviour, and Clang's -Wabsolute-value under -ffp-eval-method=double
    # fires on fabsf() of float expressions on main (in the library and in
    # PFFFT), so warnings as errors stay on in every other build.
    configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DMBELIB_BUILD_TESTS=ON",
              "-DMBELIB_ENABLE_NATIVE=OFF", "-DMBELIB_WARNINGS_AS_ERRORS=OFF",
              "-DCMAKE_C_FLAGS=-ffp-eval-method=double")
    result = subprocess.run([args.cmake, "--build", str(build), "--target", "test_output_clip"], capture_output=True,
                            text=True, timeout=600, env=ENV)
    if result.returncode != 0:
        print(result.stdout[-4000:] + result.stderr[-4000:])
    check(result.returncode == 0, "(m) test_output_clip builds with -ffp-eval-method=double")
    if result.returncode != 0:
        return
    program = build / ("test_output_clip.exe" if os.name == "nt" else "test_output_clip")
    run = subprocess.run([str(program)], capture_output=True, text=True, timeout=600, env=ENV)
    if run.returncode != 0:
        print(run.stdout[-4000:] + run.stderr[-4000:])
    check(run.returncode == 0, "(m) test_output_clip passes with -ffp-eval-method=double")


def scenario_relwithdebinfo_build(args, work):
    """(l) GCC builds the static library in RelWithDebInfo with warnings as errors."""
    # A compiler command with flags of its own (CC="gcc -Wno-error=...") can
    # turn off the diagnostics this build exists to keep fatal.
    flags = [token for token in tokens_of(args.c_compiler_arg1) if token.startswith("-")]
    if flags:
        print(f"note: the compiler command has flags of its own ({' '.join(flags)}); (l) skipped")
        return
    build = work / "relwithdebinfo"
    configure(args, build, "Ninja", "-DCMAKE_BUILD_TYPE=RelWithDebInfo", "-DMBELIB_BUILD_TESTS=OFF",
              "-DMBELIB_WARNINGS_AS_ERRORS=ON")
    identity, _ = compiler_id(build)
    if identity != "GNU":
        print(f"note: {identity} is not GCC; (l) skipped")
        return
    result = subprocess.run([args.cmake, "--build", str(build), "--target", "mbe-static"], capture_output=True,
                            text=True, timeout=600, env=ENV)
    if result.returncode != 0:
        print(result.stdout[-4000:] + result.stderr[-4000:])
    check(result.returncode == 0, "(l) RelWithDebInfo builds mbe-static with warnings as errors")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cmake", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--pffft-source", required=True)
    parser.add_argument("--c-compiler", required=True)
    parser.add_argument("--c-compiler-arg1", default="")
    parser.add_argument("--osx-architectures", default="", help="the parent's CMAKE_OSX_ARCHITECTURES, comma-separated (Apple)")
    parser.add_argument("--user-isa", default="", help="a baseline target ISA option the compiler accepts")
    parser.add_argument("--ninja", default="")
    args = parser.parse_args()
    check_rules(args)
    args.ninja = args.ninja or shutil.which("ninja") or shutil.which("ninja-build") or ""
    if not args.ninja:
        print("ninja not found; configure scenarios skipped")
        return 77
    if USER_ISA.search(args.c_compiler_arg1):
        # The scenarios look for host-tuning flags, which a compiler command
        # with its own ISA option (CC="gcc -march=x86-64") never gets.
        print("the forwarded compiler command already selects a target ISA; configure scenarios skipped")
        return 77
    with tempfile.TemporaryDirectory(prefix="mbelib-build-configuration-") as directory:
        work = Path(directory)
        scenario_multi_config(args, work, "a")
        # Multi-config generators ignore CMAKE_BUILD_TYPE.
        scenario_multi_config(args, work, "a-build-type", "-DCMAKE_BUILD_TYPE=Debug")
        # Ninja quotes paths with spaces; the source may live under one.
        spaced = work / "source with spaces"
        try:
            spaced.symlink_to(Path(args.source).resolve(), target_is_directory=True)
        except OSError:
            print("note: cannot create a symbolic link here; spaced-path scenario skipped")
        else:
            scenario_multi_config(args, work, "a-spaced-source", source=str(spaced))
        flag = scenario_release(args, work)
        scenario_native_warning(args, work, flag)
        if args.user_isa:
            scenario_no_native(args, work, flag, "(c) user target ISA", f"-DCMAKE_C_FLAGS={args.user_isa}",
                               requested=args.user_isa)
            scenario_no_native(args, work, flag, "(c) ISA in the compiler command",
                               compiler_args=(args.user_isa,), requested=args.user_isa)
        else:
            print("note: no known baseline target ISA option for this compiler; (c) skipped")
        build, log = scenario_no_native(args, work, flag, "(d) MBELIB_ENABLE_NATIVE=OFF",
                                        "-DMBELIB_ENABLE_NATIVE=OFF")
        check_dispatch(args, build, log, True, "(d) MBELIB_ENABLE_NATIVE=OFF")
        scenario_debug_avx2_only(args, work)
        scenario_native_lto(args, work)
        scenario_target_change(args, work)
        scenario_family_change(args, work)
        scenario_osx_architectures_elsewhere(args, work)
        scenario_dialect_and_excess_precision(args, work)
        scenario_relwithdebinfo_build(args, work)
        scenario_wide_evaluation(args, *compiler_id(work / "a"))
        scenario_compiler_arguments(args, work)
    return 0


if __name__ == "__main__":
    sys.exit(main())
