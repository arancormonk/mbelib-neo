#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Keep pin updates atomic and the released/scanned revision tied to the pin."""

import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
import subprocess
import shutil
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / f"{name}.py")
    result = importlib.util.module_from_spec(spec)
    sys.modules[name] = result
    spec.loader.exec_module(result)
    return result


metadata = module("pffft_metadata")
updater = module("update_pffft")
aur = module("update_aur_pffft")


class PinTests(unittest.TestCase):
    def test_sbom_records_exact_source(self):
        pins = metadata.read_pins()
        sbom = metadata.add_spdx({"SPDXID": "SPDXRef-DOCUMENT", "packages": []}, pins)
        package = sbom["packages"][0]
        self.assertEqual(package["versionInfo"], pins["PFFFT_SHA"])
        self.assertEqual(package["name"], "pffft-neo")
        self.assertEqual(package["homepage"], "https://github.com/arancormonk/pffft-neo")
        self.assertIn(package["homepage"], package["downloadLocation"])
        self.assertEqual(package["licenseDeclared"], "GPL-2.0-or-later AND LicenseRef-PFFFT")
        self.assertEqual(sbom["hasExtractedLicensingInfos"][0]["licenseId"], "LicenseRef-PFFFT")
        self.assertEqual(package["checksums"][0]["checksumValue"], pins["PFFFT_ARCHIVE_SHA256"])
        self.assertEqual(sbom["relationships"][0]["relatedSpdxElement"], package["SPDXID"])
        with self.assertRaises(ValueError):
            metadata.add_spdx(sbom, pins)
        json.dumps(sbom)

    def test_aur_sources_and_offline_build(self):
        recipe = ("source=(\"mbelib.tar.gz\")\nsha256sums=('original')\n"
                  'build() {\n    cmake -B build -S "$pkgname" \\\n'
                  '        -DCMAKE_INSTALL_PREFIX=/usr \\\n'
                  '        -DMBELIB_BUILD_TESTS=OFF\n}\n')
        pins = metadata.read_pins()
        result = aur.update(recipe, pins)
        self.assertEqual(aur.update(result, pins), result)
        self.assertIn("sha256sums=('original')", result)
        self.assertIn(pins["PFFFT_ARCHIVE_SHA256"], result)
        self.assertIn(pins["PFFFT_SHA"], result)
        self.assertIn('-DFETCHCONTENT_FULLY_DISCONNECTED=ON', result)
        self.assertIn('arancormonk/pffft-neo/tar.gz/', result)
        override = '-DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT="$srcdir/pffft-neo-$_pffft_sha"'
        self.assertIn(override, result)
        published = result.replace('pffft-neo-', 'pffft-').replace('pffft-neo/', 'pffft/')
        self.assertEqual(aur.update(published, pins), result)
        # The braced spelling of the variable moves too.
        braced = published.replace('pffft-$_pffft_sha" \\', 'pffft-${_pffft_sha}" \\')
        self.assertIn('"$srcdir/pffft-${_pffft_sha}"', braced)
        self.assertIn('"$srcdir/pffft-neo-${_pffft_sha}"', aur.update(braced, pins))
        # An override this helper cannot move is refused rather than kept, also behind a correct one.
        with self.assertRaisesRegex(ValueError, "override"):
            aur.update(result.replace('"$srcdir/pffft-neo-$_pffft_sha"', '"$srcdir/fft"'), pins)
        doubled = result.replace('"$srcdir/pffft-neo-$_pffft_sha" \\\n',
                                 '"$srcdir/pffft-neo-$_pffft_sha" \\\n        -DFETCHCONTENT_SOURCE_DIR_MBELIB_PFFFT="$srcdir/fft" \\\n')
        self.assertIn('"$srcdir/fft"', doubled)
        with self.assertRaisesRegex(ValueError, "override"):
            aur.update(doubled, pins)
        self.assertIn('grep -qx "PFFFT_SHA=$_pffft_sha"', result)

    @unittest.skipUnless(sys.platform != "win32" and shutil.which("bash"), "AUR requires a Unix shell")
    def test_aur_transition_and_stale_pin(self):
        pins = metadata.read_pins()
        recipe = ('pkgname=mbelib-neo-git\nsource=()\nsha256sums=()\n'
                  'build() {\n    cmake -B build -S "$pkgname" \\\n'
                  '        -DCMAKE_INSTALL_PREFIX=/usr \\\n'
                  '        -DMBELIB_BUILD_TESTS=OFF\n}\n')
        script = 'cmake() { return 0; }\nsrcdir="$PWD"\n' + aur.update(recipe, pins) + '\nbuild\n'
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / 'mbelib-neo-git'
            (source / 'cmake').mkdir(parents=True)
            (source / 'tools').mkdir()
            # Published pre-migration sources remain buildable with the new recipe.
            result = subprocess.run(['bash', '-c', script], cwd=directory, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            (source / 'cmake' / 'Pffft.cmake').touch()
            pinfile = source / 'tools' / 'ci-dependency-pins.env'
            pinfile.write_text('PFFFT_SHA=' + pins['PFFFT_SHA'] + '\n')
            result = subprocess.run(['bash', '-c', script], cwd=directory, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            pinfile.write_text('PFFFT_SHA=' + '0' * 40 + '\n')
            result = subprocess.run(['bash', '-c', script], cwd=directory, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b'PFFFT pin changed', result.stderr)

    def test_https_download_rejects_redirects(self):
        with patch.object(updater.urllib.request, "OpenerDirector") as factory:
            opener = factory.return_value
            response = opener.open.return_value.__enter__.return_value
            response.status = 200
            response.read.return_value = b"archive"
            sha = "1" * 40
            self.assertEqual(updater.download_archive(sha), b"archive")
            opener.open.assert_called_with(
                f"https://codeload.github.com/arancormonk/pffft-neo/tar.gz/{sha}", timeout=120)
            opener.add_handler.assert_called_once()
            handler = opener.add_handler.call_args.args[0]
            self.assertIsInstance(handler, updater.urllib.request.HTTPSHandler)
            response.status = 302
            with self.assertRaisesRegex(OSError, "HTTP 302"):
                updater.download_archive(sha)

    def test_update_and_download_failure(self):
        sha = "1" * 40
        data = io.BytesIO()
        with tarfile.open(fileobj=data, mode="w:gz") as archive:
            for path in ("src/pffft.c", "src/pffft_common.c", "include/pffft/pffft.h",
                         "LICENSE", "README.md", "third_party/pffft/LICENSE.txt", "third_party/pffft/LicenseRef-PFFFT.txt"):
                entry = tarfile.TarInfo(f"pffft-neo-{sha}/{path}")
                archive.addfile(entry, io.BytesIO())
        payload = data.getvalue()
        with tempfile.TemporaryDirectory() as directory:
            pins = Path(directory) / "pins.env"
            pins.write_text("OTHER=keep\nPFFFT_SHA=" + "0" * 40 + "\nPFFFT_ARCHIVE_SHA256=" + "0" * 64 + "\n")
            with patch.object(updater, "download_archive", return_value=payload):
                updater.update_pins(sha, pins)
            self.assertEqual(metadata.read_pins(pins), {
                "PFFFT_SHA": sha, "PFFFT_ARCHIVE_SHA256": hashlib.sha256(payload).hexdigest(),
            })
            before = pins.read_bytes()
            self.assertIn(b"OTHER=keep", before)
            with patch.object(updater, "download_archive", side_effect=OSError("offline")):
                with self.assertRaises(OSError):
                    updater.update_pins("2" * 40, pins)
            self.assertEqual(pins.read_bytes(), before)
            with self.assertRaises(ValueError):
                updater.update_pins("master", pins)
            self.assertEqual(pins.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
