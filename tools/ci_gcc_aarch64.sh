#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
#
# Release builds and tests with a distribution's GCC on AArch64, run by CI in
# the distribution's container on an Arm runner.
#
# usage: ci_gcc_aarch64.sh <gcc version> <plan> <source dir> <work dir>
#   plan "full": five builds, for GCC 12.1 and 12.2, which crash on an
#     fmax()/fmin() loop reduction whose loop also handles a narrower type
#     (GCC PR 108608): which loops crash depends on the target options and the
#     optimization level, so the builds cover native tuning, a portable build,
#     the fast-math and LTO library, and SVE at -O3 and at -O2.
#   plan "release": one Release build with native tuning, and its tests.
#
# GCC 12.2 and 12.3 generate wrong code for SVE (#250), an unsupported
# combination: with those compilers a build whose library flags enable SVE,
# native tuning on an SVE runner included, is built but not tested.
#
# Every check fails closed: the exact compiler, the options each named unit
# was compiled with, the artifacts, and named tests that ran and passed (a
# skipped test does not count).
set -euo pipefail

if [ $# -ne 4 ]; then
  echo "usage: ci_gcc_aarch64.sh <gcc version> <full|release> <source dir> <work dir>" >&2
  exit 2
fi
expect=$1
plan=$2
src=$3
work=$4
case "$plan" in
  full | release) ;;
  *)
    echo "unknown plan: $plan" >&2
    exit 2
    ;;
esac

# The compiler the job exists for.
version=$(gcc -dumpfullversion)
machine=$(gcc -dumpmachine)
echo "gcc $version, target $machine"
if [ "$version" != "$expect" ]; then
  echo "expected GCC $expect, found $version" >&2
  exit 1
fi
if [ "$machine" != "aarch64-linux-gnu" ]; then
  echo "expected target aarch64-linux-gnu, found $machine" >&2
  exit 1
fi
dpkg-query -W -f '${Package} ${Version}\n' "gcc-${expect%%.*}" "cpp-${expect%%.*}"
cmake --version | head -n 1

# configure <dir> <cmake args...>: a fresh build of the whole tree, warnings
# as errors, with the compiler set explicitly and checked as CMake saw it.
configure() {
  local dir=$1
  shift
  rm -rf "$dir"
  cmake -S "$src" -B "$dir" -G Ninja -DCMAKE_C_COMPILER=gcc -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
    -DMBELIB_BUILD_TESTS=ON -DMBELIB_BUILD_EXAMPLES=ON -DMBELIB_BUILD_TOOLS=ON -DMBELIB_BUILD_BENCHMARKS=ON \
    -DMBELIB_ENABLE_WARNINGS=ON -DMBELIB_WARNINGS_AS_ERRORS=ON "$@"
  local id
  id=$(find "$dir/CMakeFiles" -mindepth 2 -maxdepth 2 -name CMakeCCompiler.cmake | head -n 1)
  grep -Fx "set(CMAKE_C_COMPILER_ID \"GNU\")" "$id"
  grep -Fx "set(CMAKE_C_COMPILER_VERSION \"$expect\")" "$id"
}

# build <dir>: every target, then the artifacts each kind of target leaves.
build() {
  local dir=$1
  cmake --build "$dir" --parallel "$(nproc)"
  local artifact
  for artifact in libmbe-neo.a libmbe-neo.so test_ambe2400_frame_types test_subframe_synthesis \
    example_print_version mbe_quality_eval bench_encode; do
    if [ ! -e "$dir/$artifact" ]; then
      echo "missing build artifact: $dir/$artifact" >&2
      exit 1
    fi
  done
}

# flags <dir> <target> <source> <option checks...>: the compile command of one
# source in one target must hold each "+option" and none of each "-option".
# "O=<level>" checks the effective (last) optimization option.
# "W=<warning>": -Werror, no option that turns the warning off or keeps it from
# being an error (-w, -Wno-error, -Wno-error=<warning>), and the compiler,
# asked with the unit's options (-Q --help=warnings), reports it enabled.
# "SVE=yes" or "SVE=no": whether the unit's options enable SVE, and
# "FAST_MATH": whether they define __FAST_MATH__, each from the compiler's
# whole predefined-macro dump. "LTO": the last -flto or -fno-lto option is an
# -flto.
# Exits 1 when a check fails and 3 on any other error (a compiler that cannot
# be run or asked, a missing or malformed compile database).
flags() {
  python3 -I - "$@" << 'EOF'
import json, shlex, subprocess, sys

directory, target, source, checks = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]


def fail(message):
    print(f"{directory}: {source} in {target}: {message}", file=sys.stderr)
    sys.exit(1)


def output(command):
    args = shlex.split(command)
    return args[args.index("-o") + 1] if "-o" in args else ""


def ask(args, *query):
    # The unit's own compiler with its target, optimization, dialect and
    # warning options.
    options = [a for a in args[1:] if a.startswith(("-m", "-f", "-O", "-W", "-std=", "-w"))]
    try:
        result = subprocess.run([args[0], *options, *query], capture_output=True, text=True)
    except OSError as error:
        print(f"{directory}: {source} in {target}: the compiler cannot be run: {error}", file=sys.stderr)
        sys.exit(3)
    if result.returncode != 0:
        print(f"{directory}: {source} in {target}: the compiler cannot be asked:\n{result.stderr}", file=sys.stderr)
        sys.exit(3)
    return result.stdout


def main():
    entries = [
        e
        for e in json.load(open(f"{directory}/compile_commands.json"))
        if e["file"].endswith("/" + source) and output(e["command"]).startswith(f"CMakeFiles/{target}.dir/")
    ]
    if len(entries) != 1:
        print(f"{directory}: expected one compile command for {source} in {target}, found {len(entries)}",
              file=sys.stderr)
        sys.exit(3)
    args = shlex.split(entries[0]["command"])
    levels = [a for a in args if a.startswith("-O")]
    macros = None
    for check in checks:
        if check.startswith("O="):
            ok = bool(levels) and levels[-1] == "-O" + check[2:]
        elif check.startswith("W="):
            warning = "-W" + check[2:]
            off = {"-w", "-Wno-error", "-Wno-error=" + check[2:]}
            state = [line.split() for line in ask(args, "-Q", "--help=warnings").splitlines()]
            enabled = any(fields[:2] == [warning, "[enabled]"] for fields in state)
            ok = "-Werror" in args and not off.intersection(args) and enabled
        elif check.startswith("SVE=") or check == "FAST_MATH":
            if macros is None:
                macros = ask(args, "-dM", "-E", "-x", "c", "/dev/null").splitlines()
            if check == "FAST_MATH":
                ok = "#define __FAST_MATH__ 1" in macros
            else:
                ok = ("#define __ARM_FEATURE_SVE 1" in macros) == (check[4:] == "yes")
        elif check == "LTO":
            lto = [a for a in args if a.startswith(("-flto", "-fno-lto"))]
            ok = bool(lto) and lto[-1].startswith("-flto")
        elif check.startswith("+"):
            ok = check[1:] in args
        else:
            ok = check[1:] not in args
        if not ok:
            fail(f"check {check} fails; optimization options {levels}")
    print(f"{directory}: {source} in {target}: {' '.join(checks)}")


try:
    main()
except SystemExit:
    raise
except Exception as error:  # the database or the compiler, not a check
    print(f"{directory}: {source} in {target}: {error!r}", file=sys.stderr)
    sys.exit(3)
EOF
}

# sve <dir>: prints "yes" when the library's options enable SVE (those of
# mbe_tone_detect.c in mbe-static), "no" otherwise; stops the job when the
# compiler cannot be asked.
sve() {
  local rc=0
  flags "$1" mbe-static src/core/mbe_tone_detect.c SVE=yes > /dev/null 2>&1 || rc=$?
  case $rc in
    0) echo yes ;;
    1) echo no ;;
    *)
      echo "$1: cannot tell whether the library's options enable SVE" >&2
      exit 1
      ;;
  esac
}

# test_unless_sve <dir>: tests, unless this GCC is one that generates wrong
# code for SVE (12.0 to 12.3) and the library's options enable SVE.
test_unless_sve() {
  local dir=$1 enabled
  case "$expect" in
    12.[0-3].*)
      # An assignment, so that a failed probe stops the job (set -e).
      enabled=$(sve "$dir")
      if [ "$enabled" = yes ]; then
        echo "$dir: the library's options enable SVE, unsupported with GCC $expect (#250): built, not tested"
        return
      fi
      ;;
  esac
  tests "$dir"
}

# tests <dir>: the whole suite, then named tests that must have run and passed.
tests() {
  local dir=$1
  ctest --test-dir "$dir" --output-on-failure --no-tests=error --parallel "$(nproc)" --output-junit "$dir/junit.xml"
  python3 -I - "$dir/junit.xml" << 'EOF'
import sys
import xml.etree.ElementTree as ET

required = [
    "test_ambe2400_encoder", "test_ambe2400_frame_types", "test_ambe2450_encoder", "test_ambe2450_frame_types",
    "test_frame_paths", "test_imbe7200_encoder", "test_p25_quiet_frames", "test_p25_tones", "test_params",
    "test_r33_highpass", "test_speech_analysis", "test_subframe_synthesis", "test_unvoiced_subframes",
    "test_tetra_decode_tool", "test_build_configuration",
]
cases = {c.get("name"): c for c in ET.parse(sys.argv[1]).getroot().iter("testcase")}
bad = []
for name in required:
    case = cases.get(name)
    if case is None:
        bad.append(f"{name}: not registered")
    elif case.get("status") != "run" or case.find("failure") is not None or case.find("skipped") is not None:
        bad.append(f"{name}: status {case.get('status')}")
if bad:
    sys.exit("required tests did not pass:\n  " + "\n  ".join(bad))
print(f"{len(cases)} tests reported; the {len(required)} required ones ran and passed")
EOF
}

# Release with the consumers' defaults: native tuning on.
b="$work/release-native"
configure "$b" -DCMAKE_BUILD_TYPE=Release
flags "$b" mbe-static src/core/mbe_tone_detect.c O=3 +-mcpu=native
flags "$b" test_ambe2400_frame_types tests/test_ambe2400_frame_types.c O=3 W=maybe-uninitialized +-UNDEBUG
build "$b"
test_unless_sve "$b"
if [ "$plan" = release ]; then
  exit 0
fi

# Release, portable: no SVE, so always tested.
b="$work/release-portable"
configure "$b" -DCMAKE_BUILD_TYPE=Release -DMBELIB_ENABLE_NATIVE=OFF
flags "$b" mbe-static src/core/mbe_tone_detect.c O=3 --mcpu=native
flags "$b" test_r33_highpass tests/test_r33_highpass.c O=3 +-Werror
build "$b"
flags "$b" mbe-static src/core/mbe_tone_detect.c SVE=no
tests "$b"

# Release with dev-release's options (fast-math, LTO, SIMD), portable, so that
# it is tested whatever the runner's CPU.
b="$work/release-fast-math-lto"
configure "$b" -DCMAKE_BUILD_TYPE=Release -DMBELIB_ENABLE_NATIVE=OFF -DMBELIB_ENABLE_SIMD=ON \
  -DMBELIB_ENABLE_FAST_MATH=ON -DMBELIB_ENABLE_LTO=ON
flags "$b" mbe-static src/core/mbe_tone_detect.c O=3 FAST_MATH LTO --mcpu=native
flags "$b" test_frame_paths tests/test_frame_paths.c O=3 +-Werror
build "$b"
tests "$b"

# SVE at -O3 (Release) and at -O2 (RelWithDebInfo): build only. GCC 12.2 and
# 12.3 generate wrong code for SVE (#250), so their tests are not run; the
# builds still catch the compiler crash.
b="$work/release-sve"
configure "$b" -DCMAKE_BUILD_TYPE=Release -DMBELIB_ENABLE_NATIVE=OFF -DCMAKE_C_FLAGS=-march=armv8.2-a+sve
flags "$b" mbe-static src/core/mbe_tone_detect.c O=3 SVE=yes
flags "$b" test_unvoiced_subframes tests/test_unvoiced_subframes.c O=3 SVE=yes +-Werror
build "$b"

b="$work/relwithdebinfo-sve"
configure "$b" -DCMAKE_BUILD_TYPE=RelWithDebInfo -DMBELIB_ENABLE_NATIVE=OFF -DCMAKE_C_FLAGS=-march=armv8.2-a+sve
flags "$b" mbe-static src/core/mbe_tone_detect.c O=2 SVE=yes
flags "$b" test_subframe_synthesis tests/test_subframe_synthesis.c O=2 SVE=yes +-Werror
build "$b"
