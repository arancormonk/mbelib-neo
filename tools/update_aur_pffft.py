#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Keep AUR's source acquisition in sync with the compiled PFFFT pin."""

import argparse
from pathlib import Path
import re

from pffft_metadata import read_pins

BEGIN = "# BEGIN pinned PFFFT (tools/update_aur_pffft.py)"
END = "# END pinned PFFFT"


def update(text, pins):
    block = f'''{BEGIN}
_pffft_sha={pins["PFFFT_SHA"]}
source+=("pffft-neo-$_pffft_sha.tar.gz::https://codeload.github.com/arancormonk/pffft-neo/tar.gz/$_pffft_sha")
sha256sums+=('{pins["PFFFT_ARCHIVE_SHA256"]}')
{END}
'''
    pattern = rf"{re.escape(BEGIN)}\n.*?{re.escape(END)}\n"
    if BEGIN in text:
        text, count = re.subn(pattern, lambda _: block, text, flags=re.DOTALL)
        if count != 1:
            raise ValueError("Expected one complete PFFFT source block")
    elif text.count("build() {") == 1:
        text = text.replace("build() {", block + "\nbuild() {", 1)
    else:
        raise ValueError("Unsupported PKGBUILD: expected one build() function")
    # Refresh the unpack directory in already-published recipes as well, in either spelling of the variable.
    text = re.sub(r'(-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT="\$srcdir/)pffft-(\$_pffft_sha|\$\{_pffft_sha\})"',
                  r'\1pffft-neo-\2"', text)
    # CMake honours the last of several overrides, so every one must name pffft-neo's unpack directory.
    overrides = re.findall(r"-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT=(\S*)", text)
    if any(not re.fullmatch(r'"\$srcdir/pffft-neo-(\$_pffft_sha|\$\{_pffft_sha\})"', value) for value in overrides):
        raise ValueError("Unsupported PKGBUILD: a PFFFT source override names another directory")
    if "-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT=" not in text:
        anchor = "        -DCMAKE_INSTALL_PREFIX=/usr \\\n"
        if text.count(anchor) != 1:
            raise ValueError("Unsupported PKGBUILD: expected one CMake install prefix")
        text = text.replace(anchor, anchor +
                            '        -DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT="$srcdir/pffft-neo-$_pffft_sha" \\\n'
                            '        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \\\n')
        # A -git recipe must reject a branch whose dependency pin moved before
        # the AUR metadata was refreshed, rather than silently compile stale FFT.
        text = text.replace("build() {\n", '''build() {
    local _mbelib_source="$pkgname"
    [[ "$pkgname" == *-git ]] || _mbelib_source="$pkgname-$pkgver"
    # Keep the recipe usable before the FetchContent migration reaches main/releases.
    if [[ -f "$_mbelib_source/cmake/Pffft.cmake" ]] &&
        ! grep -qx "PFFFT_SHA=$_pffft_sha" "$_mbelib_source/tools/ci-dependency-pins.env"; then
        echo "PFFFT pin changed; update the AUR PKGBUILD before building." >&2
        return 1
    fi
''', 1)
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pkgbuild", type=Path)
    parser.add_argument("--pins", type=Path, help="pin file from the source revision being packaged")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    pins = read_pins(args.pins) if args.pins else read_pins()
    before = args.pkgbuild.read_text(encoding="utf-8")
    after = update(before, pins)
    if args.check:
        raise SystemExit(0 if before == after else 1)
    args.pkgbuild.write_text(after, encoding="utf-8")


if __name__ == "__main__":
    main()
