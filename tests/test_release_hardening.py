#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Exercise tools/check_release_hardening.sh against stub readelf/otool output."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "tools/check_release_hardening.sh"

# Well past any pipe buffer: a writer still producing this after grep -q has
# matched and exited is killed by SIGPIPE.
PADDING = 'head -c 4000000 /dev/zero | tr "\\0" "\\n"'

ELF_TOOL = """#!/bin/sh
case "$1" in
  -h) printf '  Type:                              DYN (Shared object file)\\n' ;;
  -l) printf '  GNU_RELRO      0x0000000000002de8\\n' ;;
  -d) printf ' 0x000000006ffffffb (FLAGS_1)            Flags: NOW\\n' ;;
esac
{padding}
"""

MACHO_TOOL = """#!/bin/sh
case "$1" in
  -hv) printf 'Mach header\\n MH_MAGIC_64 ARM64 ALL 0x00 DYLIB 20 2000 NOUNDEFS DYLDLINK\\n' ;;
  -D) printf 'lib.dylib:\\n@rpath/libmbe-neo.dylib\\n' ;;
esac
{padding}
"""


@unittest.skipUnless(os.name == "posix" and shutil.which("bash"), "needs a POSIX shell")
class ReleaseHardening(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.artifact = self.root / "libmbe-neo.so"
        self.artifact.write_bytes(b"\0")

    def tearDown(self):
        self.tmp.cleanup()

    def stub(self, name, text):
        path = self.bin / name
        path.write_text(text)
        path.chmod(0o755)

    def check(self, system):
        self.stub("uname", f"#!/bin/sh\necho {system}\n")
        env = {**os.environ, "PATH": f"{self.bin}{os.pathsep}{os.environ['PATH']}"}
        return subprocess.run(
            ["bash", str(SCRIPT), str(self.artifact), str(self.root / "no-build")],
            capture_output=True, text=True, timeout=60, env=env,
        )

    def test_elf_match_followed_by_long_output_passes(self):
        self.stub("readelf", ELF_TOOL.format(padding=PADDING))
        result = self.check("Linux")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_elf_missing_bind_now_fails(self):
        self.stub("readelf", ELF_TOOL.replace("Flags: NOW", "Flags: PIE").format(padding=""))
        result = self.check("Linux")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("BIND_NOW", result.stderr)

    def test_elf_readelf_failure_fails(self):
        self.stub("readelf", "#!/bin/sh\nexit 3\n")
        result = self.check("Linux")
        self.assertNotEqual(result.returncode, 0, result.stdout)

    def test_macho_match_followed_by_long_output_passes(self):
        self.stub("otool", MACHO_TOOL.format(padding=PADDING))
        result = self.check("Darwin")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_macho_executable_without_pie_fails(self):
        self.stub("otool", MACHO_TOOL.replace("DYLIB", "EXECUTE").format(padding=""))
        result = self.check("Darwin")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("PIE", result.stderr)


if __name__ == "__main__":
    unittest.main()
