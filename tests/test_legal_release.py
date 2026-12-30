#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Exercise licensing evidence, exact source delivery and conservative data handling."""

import copy
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "tools/quality"))
import legal_inventory as inventory
import release_assets
import release_sbom
import source_bundle
import reference_provenance as provenance


class Evidence(unittest.TestCase):
    def test_inventory_notices_exceptions_and_coverage(self):
        data = inventory.load()
        read = lambda name: (ROOT / name).read_bytes()
        inventory.validate(data, read, ["src/core/mbelib.c", "src/tetra/tetra_acelp_codebooks.c"])
        changed = copy.deepcopy(data)
        next(c for c in changed["components"] if c["id"] == "etsi-data").pop("exception")
        with self.assertRaisesRegex(ValueError, "exception"):
            inventory.validate(changed, read, [])
        changed = copy.deepcopy(data)
        changed["components"] = [c for c in changed["components"] if c["id"] != "isc-origins"]
        with self.assertRaisesRegex(ValueError, "incomplete"):
            inventory.validate(changed, read, [])
        with self.assertRaises((ValueError, KeyError, FileNotFoundError)):
            inventory.validate(data, lambda n: b"" if n == "LICENSE" else {}[n], [])
        # every file with a wrong header is named at once
        with self.assertRaisesRegex(ValueError, "(?s)src/new.c: .*GPL-3.0-only.*src/other.c: .*GPL-3.0-only"):
            inventory.validate(data, lambda n: b"// SPDX-License-Identifier: GPL-3.0-only\n" if n.startswith("src/") else read(n),
                               ["src/new.c", "src/other.c"])
        for component in ("isc-origins", "dsd-origins"):
            changed = copy.deepcopy(data)
            notices = next(c for c in changed["components"] if c["id"] == component)["notices"]
            notices[:] = [n for n in notices if n == "LICENSES/ISC.txt"]
            with self.subTest(component=component), self.assertRaisesRegex(ValueError, "attribution document"):
                inventory.validate(changed, read, [])

    def test_inventory_of_an_older_release(self):
        """A source archive up to 2.6.16 has an inventory without notices; it keeps the rules it was made under."""
        old = inventory.load()
        old["schema_version"] = 1
        del old["license_files"], old["quotes_notices"]
        old["components"] = [{k: v for k, v in c.items() if k not in ("header", "contributors", "no_project_line", "whole_text")}
                             for c in old["components"] if c["id"] != "dsd-origins"]

        def validate(data, license_id):
            text = f"// SPDX-License-Identifier: {license_id}\nint content;\n".encode()
            inventory.validate(data, lambda n: text if n == "src/ecc/ecc.c" else (ROOT / n).read_bytes(), ["src/ecc/ecc.c", "CMakePresets.json"])

        validate(old, "GPL-2.0-or-later")
        with self.assertRaisesRegex(ValueError, "Unrecorded source license: src/ecc/ecc.c"):
            validate(old, "MIT")
        with self.assertRaisesRegex(ValueError, "src/ecc/ecc.c: "):
            validate(inventory.load(), "GPL-2.0-or-later")

    def test_owners(self):
        data = inventory.load()
        for name, expected in {
                "mbelib_Author.pgp": ["isc-origins"], "mbelib_Author.pgp.license": ["isc-origins"],
                "tools/quality/op25_encode_driver.cc": ["op25-tooling"],
                "src/ambe/dstar_frame.c": ["first-party", "isc-origins", "dsd-origins"],
                "CMakePresets.json.license": ["first-party"], "LICENSES/ISC.txt": ["license-texts"], "LICENSES/New.txt": []}.items():
            with self.subTest(name=name):
                self.assertEqual([c["id"] for c in inventory.owners(name, data)], expected)
        dsd = next(c for c in data["components"] if c["id"] == "dsd-origins")
        self.assertEqual(dsd["distribution"], ["source", "binary"])

    def test_declared_and_concluded_licenses_and_relationships(self):
        for kind in ("source", "binary"):
            doc = {"packages": [], "relationships": [], "hasExtractedLicensingInfos": [], "files": []}
            release_sbom.add_components(doc, inventory.load(), source_bundle.read_pins(), kind,
                                        "a" * 40, lambda n: (ROOT / n).read_bytes())
            indexed = {p["SPDXID"]: p for p in doc["packages"]}
            self.assertEqual(indexed["SPDXRef-Component-etsi-data"]["licenseConcluded"], "NOASSERTION")
            self.assertEqual(indexed["SPDXRef-Component-pffft-neo"]["licenseDeclared"], "GPL-2.0-or-later AND LicenseRef-PFFFT")
            self.assertEqual("SPDXRef-Component-op25-tooling" in indexed, kind == "source")
            self.assertNotIn("SPDXRef-Component-dvsi-reference", indexed)
            extracted = {e["licenseId"]: e["extractedText"] for e in doc["hasExtractedLicensingInfos"]}
            self.assertIn("Copyright", extracted["LicenseRef-PFFFT"])
            self.assertIn("unresolved", extracted["LicenseRef-ETSI-EN-300-395-2-data"])
            relation = next(r for r in doc["relationships"] if r["relatedSpdxElement"] == "SPDXRef-Component-pffft-neo")
            self.assertEqual(relation["relationshipType"], "STATIC_LINK" if kind == "binary" else "CONTAINS")

    def test_binary_notices_and_unexpected_data(self):
        data = inventory.load()
        files = {"share/doc/mbelib-neo/" + n: (ROOT / n).read_bytes()
                 for c in data["components"] if "binary" in c["distribution"] for n in c["notices"]}
        retained = (ROOT / "LICENSES/LicenseRef-PFFFT.txt").read_bytes()
        files["share/doc/mbelib-neo/pffft-neo/third_party/pffft/LicenseRef-PFFFT.txt"] = retained
        release_sbom.validate_package(files, "binary")
        # Git and installation tools may use CRLF on Windows; notice text is retained.
        release_sbom.validate_package(
            {n: content.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n") for n, content in files.items()}, "binary")
        for n in ("LICENSES/ISC.txt", "LICENSES/LicenseRef-PFFFT.txt", "LICENSES/LicenseRef-ETSI-EN-300-395-2-data.txt",
                  "docs/upstream-mbelib-attribution.md", "docs/upstream-dsd-attribution.md"):
            changed = dict(files)
            changed.pop("share/doc/mbelib-neo/" + n)
            if n.endswith("LicenseRef-PFFFT.txt"):
                changed.pop("share/doc/mbelib-neo/pffft-neo/third_party/pffft/LicenseRef-PFFFT.txt")
            with self.assertRaisesRegex(ValueError, "notice"):
                release_sbom.validate_package(changed, "binary")
        with self.assertRaisesRegex(ValueError, "Unexpected"):
            release_sbom.validate_package({**files, "share/audio.wav": b"private"}, "binary")
        files["share/doc/mbelib-neo/pffft-neo/third_party/pffft/LicenseRef-PFFFT.txt"] = b"incomplete"
        with self.assertRaisesRegex(ValueError, "pffft-neo notices"):
            release_sbom.validate_package(files, "binary")

    def test_versioned_release_notes(self):
        self.assertNotIn("source.tar.gz", release_assets.release_notes("2.5.1"))
        current = release_assets.release_notes("2.6.0")
        self.assertIn("2.6.0-source.tar.gz", current)
        self.assertIn("v2.6.0/legal/status.md", current)
        self.assertIn("v2.6.0/legal/patents.md", current)


class Headers(unittest.TestCase):
    """The license header of each file, on files in memory: one of every kind, with the header the inventory asks for."""

    PROJECT = "Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>"
    FILES = ("src/core/mbelib.c", "include/mbelib-neo/mbelib.h", "include/mbelib-neo/version.h.in", "src/ambe/dstar_frame.c",
             "src/ambe/ambe_encoder.c", "src/tetra/tetra_acelp_codebooks.c", "tests/test_dsp_equations.c", "CMakeLists.txt",
             "README.md", "tools/legal_inventory.py", "tools/quality/mbe_quality_dvsi.c", "tools/quality/mbe_quality_fs.c",
             "tools/quality/op25_encode_driver.cc", "tools/quality/op25_mbelib_gain.patch", ".github/workflows/ci.yml",
             "CMakePresets.json", "mbelib_Author.pgp")

    def setUp(self):
        self.data = inventory.load()
        self.files = {n: (ROOT / n).read_bytes() for n in inventory.ISC_DOCUMENTS.values()}
        self.names = []
        for name in self.FILES:
            if inventory.has_license_file(name, self.data):
                self.put(name, "content")
                self.put(name + ".license", self.header(name))
            else:
                self.put(name, self.header(name) + "\ncontent\n")

    def put(self, name, content):
        self.files[name] = content if isinstance(content, bytes) else content.encode("utf-8")
        self.names = sorted({*self.names, name})

    def header(self, name, notices=None, license_id=None):
        """A header with line breaks in the notices, in the comments of the file's format."""
        if notices is None:
            notices = inventory.expected_notices(name, self.data)
            notices += [inventory.permission_text(c, self.files.__getitem__) for c in inventory.owners(name, self.data)
                        if name in c.get("whole_text", [])]
        lines = [f"SPDX-License-Identifier: {license_id or inventory.expected_license(name, self.data)}"]
        for notice in notices:
            lines += textwrap.wrap(notice.replace("YYYY", "2026"), 60, break_long_words=False, break_on_hyphens=False)
        if inventory.has_license_file(name, self.data):
            return "\n".join(lines) + "\n"
        if name.endswith(inventory.C_SUFFIXES):
            return f"// {lines[0]}\n/*\n" + "".join(f" * {line}\n" for line in lines[1:]) + " */\n"
        if name.endswith(".md"):
            return "".join(f"<!-- {line} -->\n" for line in lines)
        return ("#!/usr/bin/env python3\n" if name.endswith((".py", ".sh")) else "") + "".join(f"# {line}\n" for line in lines)

    def errors(self):
        return "\n".join(inventory.header_errors(self.data, self.files.__getitem__, self.names))

    def errors_with(self, name, content):
        """The errors with a file added or replaced."""
        files = {**self.files, name: content if isinstance(content, bytes) else content.encode("utf-8")}
        names = [n for n in {*self.names, name} if inventory.base_name(n) == inventory.base_name(name)]
        return "\n".join(inventory.header_errors(self.data, files.__getitem__, names))

    def holder(self, name):
        """The file that holds the header of a file."""
        return name + ".license" if inventory.has_license_file(name, self.data) else name

    def test_accepted(self):
        self.assertEqual(self.errors(), "")
        for years in ("2027", "2025-2027"):
            text = self.header("src/core/mbelib.c").replace("(C) 2026 by arancormonk", f"(C) {years} by arancormonk")
            self.assertEqual(self.errors_with("src/core/mbelib.c", text), "")
        for name in self.names:
            self.assertEqual(self.errors_with(name, self.files[name].replace(b"\n", b"\r\n")), "", name)

    def test_files_of_the_checkout(self):
        for name in self.FILES:
            for part in {name, self.holder(name)}:
                self.put(part, (ROOT / part).read_bytes())
        self.assertEqual(self.errors(), "")

    def test_license_id(self):
        name, good = "src/core/mbelib.c", "// SPDX-License-Identifier: GPL-2.0-or-later AND ISC\n"
        rest = self.header(name)[len(good):]
        self.assertEqual(self.errors_with(name, good + rest), "")
        for line in ("", good.replace("SPDX-License-Identifier", "License"), good.replace(" AND ISC", ""), good.replace("GPL-2.0-or-later AND ", ""),
                     good.replace("ISC", "ISC AND ISC"), good.replace("ISC", "LicenseRef-Unknown"), "\n" + good, "// Text\n" + good,
                     good + "// SPDX-License-Identifier: ISC\n"):
            with self.subTest(line=line):
                self.assertIn(f"{name}: ", self.errors_with(name, line + rest))
        for name in self.FILES:
            with self.subTest(name=name):
                self.assertIn(f"{name}: SPDX", self.errors_with(self.holder(name), self.header(name, license_id="MIT")))
        # a mention without the colon is none
        text = self.header("src/core/mbelib.c") + "// Reads each SPDX-License-Identifier of the input.\n"
        self.assertEqual(self.errors_with("src/core/mbelib.c", text), "")

    def test_below_the_header(self):
        """No license id or notice stands below the header, in a comment or not, but in files listed for quoting them."""
        guard = "#ifndef GUARD_H\n#define GUARD_H\n"
        for text in ("// SPDX-License-Identifier: MIT", "/*\nSPDX-License-Identifier: MIT\n*/", 'const char* id = "SPDX-License-Identifier: MIT";',
                     "/* Copyright (C) 2026 Another Company */", "/* Copyright: (c) somebody */", "// copyright 2013 somebody",
                     "/* \u00a9 2020 Somebody */", "/* (c)2004 Somebody */", "/* SPDX-FileCopyrightText: Somebody */"):
            for name in ("src/core/mbelib.c", "tests/test_dsp_equations.c"):
                with self.subTest(name=name, text=text):
                    self.assertIn(f"{name}: below the header: ", self.errors_with(name, self.header(name) + guard + text + "\n"))
        text = "\nThe copyright notice (c) stays.\n"
        self.assertEqual(self.errors_with("README.md", self.header("README.md") + text), "")
        # Markdown: the header is whole lines of one comment each
        for text in ("<!-- One --> text <!-- Copyright (C) 2020 Somebody -->\n", "<!--\nCopyright (C) 2020 Somebody\n-->\n"):
            with self.subTest(text=text):
                self.assertIn("README.md: below the header: ", self.errors_with("README.md", self.header("README.md") + text))
        quoting = '\n"""\n// SPDX-License-Identifier: MIT\n/* Copyright (C) 2026 Somebody */\n"""\n'
        self.assertIn("quotes_notices", self.errors_with("README.md", self.header("README.md") + quoting))
        self.assertEqual(self.errors_with("tools/legal_inventory.py", self.header("tools/legal_inventory.py") + quoting), "")
        self.assertIn("CMakePresets.json: below", self.errors_with("CMakePresets.json", '{"$comment": "Copyright (C) 2020 Somebody"}'))

    def test_every_word_of_every_notice(self):
        for name in self.FILES:
            notices = [notice.split() for notice in inventory.expected_notices(name, self.data)]
            for i, notice in enumerate(notices):
                for k in range(len(notice)):
                    for word in ([], [notice[k] + "x"]):
                        changed = notices[:i] + [notice[:k] + word + notice[k + 1:]] + notices[i + 1:]
                        texts = [" ".join(n) for n in changed]
                        texts += [inventory.permission_text(c, self.files.__getitem__) for c in inventory.owners(name, self.data)
                                  if name in c.get("whole_text", [])]
                        with self.subTest(name=name, word=notice[k], new=word):
                            self.assertIn(f"{name}: missing", self.errors_with(self.holder(name), self.header(name, texts)))

    def test_notices_name_the_project_and_the_terms(self):
        for name, texts in {
                "src/core/mbelib.c": ["https://github.com/szechyjs/mbelib", "2010 mbelib Author", "0xEA5EFE2C", "upstream-mbelib-attribution.md"],
                "src/ambe/dstar_frame.c": ["https://github.com/szechyjs/dsd", "2010 DSD Author", "0x3F1D7FD0", "upstream-dsd-attribution.md", "Rhizomatica"],
                "mbelib_Author.pgp": ["https://github.com/szechyjs/mbelib", "2010 mbelib Author", "ISC license"],
                "tools/quality/op25_encode_driver.cc": ["https://github.com/boatbod/op25", "Max H. Parke", "GPL-3.0-or-later", "by arancormonk"],
                "src/tetra/tetra_acelp_codebooks.c": ["EN 300 395-2", "(C) ETSI", "is not covered by the project's GPL grant", "LicenseRef-ETSI"],
                "src/ambe/ambe_encoder.c": ["Rafael Diniz", "by arancormonk", "mbelib Author"],
                "tools/quality/mbe_quality_fs.c": ["electro-logic", "by arancormonk"]}.items():
            for text in texts:
                with self.subTest(name=name, text=text):
                    self.assertIn(text, " ".join(inventory.expected_notices(name, self.data)))

    def test_permission_text(self):
        for name in ("include/mbelib-neo/mbelib.h", "tools/quality/mbe_quality_dvsi.c"):
            text = self.header(name)
            for old, new in (("Permission to use, copy", "NoPermission to use, copy"), ("OF THIS SOFTWARE.\n */", "OF THIS SOFTWARE.x\n */"),
                             ("NO EVENT", "EVENT")):
                with self.subTest(name=name, old=old):
                    self.assertEqual(text.count(old), 1)
                    self.assertIn("permission text", self.errors_with(name, text.replace(old, new)))
            self.assertIn("permission text", self.errors_with(name, self.header(name, inventory.expected_notices(name, self.data))))

    def test_contributors(self):
        # a contributor's own file passes once it is listed
        text = "// SPDX-License-Identifier: GPL-2.0-or-later\n/* Copyright (C) 2027 A Contributor */\n"
        self.assertIn("does not list", self.errors_with("src/new.c", text))
        project = next(c for c in self.data["components"] if c["id"] == "first-party")
        project["contributors"].append({"header": ["Copyright (C) 2027 A Contributor"], "paths": ["src/new.c"]})
        self.assertIn("missing", self.errors_with("src/new.c", text))
        project["no_project_line"]["paths"].append("src/new.c")
        self.assertEqual(self.errors_with("src/new.c", text), "")

    def test_notice_not_listed(self):
        name = "tests/test_dsp_equations.c"
        for holder in ("Copyright (c) 2013  Somebody Else", "(c) 2004 Somebody", "Copyright 2013, 2014 Somebody", "\u00a9 2020 Somebody",
                       "\u00a92023 Somebody", "(c)2023 Somebody", "Copyright Example Ltd.", "Copyright Jane Doe 2026", "COPYRIGHT by Somebody",
                       "Copyright (c) Example Corp. 2026", "Copyright (c) jane doe", "Copyright by electro-logic", "copyright \u00a9 somebody",
                       "Copyright: 2026 Example Corp.", "Copyright electro-logic", "All copyright is somebody's",
                       "(C) ETSI.", "SPDX-FileCopyrightText: Somebody", "Copyright (C) 2010 mbelib Author", self.PROJECT):
            with self.subTest(holder=holder):
                self.assertIn("does not list", self.errors_with(name, self.header(name) + f"/* {holder} */\n"))
        self.assertIn("does not list", self.errors_with("README.md", self.header("README.md") + "<!-- Copyright (C) 2013 Somebody Else -->\n"))
        # no notice: the third item of a list
        text = "/* (a) One, (b) two, (c) The end. */\n"
        self.assertEqual(self.errors_with(name, self.header(name) + text), "")

    def test_new_file(self):
        good = f"SPDX-License-Identifier: GPL-2.0-or-later\n# {self.PROJECT}\n"
        self.assertEqual(self.errors_with("tools/new.sh", "#!/usr/bin/env bash\n# " + good), "")
        for suffix in ("c", "h", "h.in", "cc", "cpp", "cxx", "hh", "hpp", "hxx"):
            with self.subTest(suffix=suffix):
                text = f"// SPDX-License-Identifier: GPL-2.0-or-later\n/*\n * {self.PROJECT}\n */\n"
                self.assertEqual(self.errors_with(f"fuzz/new.{suffix}", text), "")
        for name, content in (("tools/new.sh", "#!/usr/bin/env bash\n"), ("elsewhere/new", "text\n"), ("elsewhere/empty", ""),
                              ("tools/new.py", '"""# ' + good + '"""\n'), ("docs/new.md", "# Title\n\n" + good), ("new.json", "{}\n"),
                              ("docs/new.png", b"\x89PNG\r\n\x1a\n\xff")):
            with self.subTest(name=name):
                self.assertIn(f"{name}: ", self.errors_with(name, content))

    def test_license_file(self):
        good = self.header("CMakePresets.json")
        self.assertIn("new.json.license: ", self.errors_with("new.json.license", good))
        self.assertIn("CMakePresets.json: ", self.errors_with("CMakePresets.json.license", ""))
        # a file that can hold its header has no other: neither a second one nor one it leaves out
        self.put("src/new.c.license", good)
        for text in ("// SPDX-License-Identifier: MIT\n", "int no_header;\n", self.header("src/new.c")):
            with self.subTest(text=text[:30]):
                self.assertIn("src/new.c.license: ", self.errors_with("src/new.c", text))

    def test_files_that_are_gone(self):
        # git lists a file until its removal is staged
        for gone in ("src/core/mbelib.c", "CMakePresets.json", "CMakePresets.json.license"):
            files = {name: content for name, content in self.files.items() if name != gone}
            with self.subTest(gone=gone):
                self.assertEqual(inventory.header_errors(self.data, files.__getitem__, self.names),
                                 [f"{gone.replace('.license', '')}: no file {gone}"])


@unittest.skipUnless(shutil.which("git"), "source builder tests require Git")
class SourceBundle(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.repo = self.root / "repo"
        self.repo.mkdir()
        self.version = inventory.load()["release"]
        self.tag = "v" + self.version
        required = json.loads((ROOT / "legal/source-inventory.json").read_text())["required"]
        required += ["legal/source-inventory.json", "docs/dependencies.md", "docs/tetra-acelp.md",
                     "tools/quality/build_op25_encoder.sh", "tools/quality/fetch_speech_corpus.py"]
        required += [name + ".license" for name in required if name.endswith(".json")]
        for name in set(required):
            target = self.repo / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, target)
        self.dependency = self.root / "pffft.tar.gz"
        # A synthetic dependency fixture; no external reference data or network.
        self.dependency.write_bytes(b"synthetic pinned archive")
        self.pins = {"PFFFT_SHA": "1" * 40, "PFFFT_ARCHIVE_SHA256": hashlib.sha256(self.dependency.read_bytes()).hexdigest()}
        pins = self.repo / "tools/ci-dependency-pins.env"
        text = pins.read_text()
        for key, value in self.pins.items():
            text = re.sub(rf"(?m)^{key}=.*$", f"{key}={value}", text)
        pins.write_text(text)
        self.command("init", "-q")
        # Commits start git's auto-maintenance detached; it could still be
        # writing in .git when the temporary directory is removed.
        self.command("config", "maintenance.auto", "false")
        self.command("config", "core.hooksPath", str(self.root / "no-hooks"))
        self.command("config", "user.name", "Source test")
        self.command("config", "user.email", "source-test@example.invalid")
        self.command("add", ".")
        self.command("-c", "commit.gpgsign=false", "commit", "-qm", "test fixture")
        self.command("-c", "tag.gpgsign=false", "tag", self.tag)
        self.commit = self.command("rev-parse", "HEAD").strip()

    def command(self, *args):
        return subprocess.check_output(["git", "-C", str(self.repo), *args], text=True)

    def bundle(self, output="dist"):
        return source_bundle.create(self.repo, self.tag, self.commit, self.root / output, self.dependency)

    def test_exact_reproducible_source_and_identity(self):
        original = source_bundle.git(self.repo, "cat-file", "blob", f"{self.commit}:README.md")
        (self.repo / "README.md").write_text("dirty working copy")
        (self.repo / "private-audit.txt").write_text("must stay local")
        first = self.bundle()
        self.command("config", "tar.umask", "0077")
        self.command("config", "core.autocrlf", "true")
        self.command("config", "core.eol", "crlf")
        second = self.bundle("other")
        self.assertEqual(first.read_bytes(), second.read_bytes())
        files = release_sbom.package_files(first)
        self.assertEqual(files["README.md"], original)
        self.assertNotIn("private-audit.txt", files)
        _, _, identity, _ = release_sbom.validate_package(files, "source")
        self.assertEqual(identity["commit"], self.commit)
        sbom = release_sbom.create(first, "source", self.version, self.commit, identity["source_date_epoch"])
        self.assertEqual(sbom["packages"][0]["licenseDeclared"], "NOASSERTION")
        self.assertEqual(len(sbom["files"]), len(files))
        files["README.md"] = b"tampered"
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            release_sbom.validate_package(files, "source")

    def test_checker_in_the_checkout_of_a_release(self):
        for name in ("tools/legal_inventory.py", ".gitignore"):
            shutil.copyfile(ROOT / name, self.repo / name)
        (self.repo / "legal/component-table.md").write_text("an old table without a header\n")
        # the release job packs the binaries before it runs the checker
        (self.repo / "dist").mkdir()
        (self.repo / "dist/mbelib-neo-linux-x64.tar.gz").write_bytes(b"\x1f\x8b\xff")

        def check(*args):
            return subprocess.run([sys.executable, str(self.repo / "tools/legal_inventory.py"), *args],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)

        self.assertIn("legal/component-table.md: ", check().stdout)
        written = check("--write-table")
        self.assertEqual((written.returncode, check().returncode), (0, 0), written.stdout)
        (self.repo / "new.c").write_text("int added;\n")
        self.assertIn("new.c: ", check().stdout)
        # the rules of older releases are for their archives only
        components = self.repo / "legal/components.json"
        components.write_text(components.read_text().replace('"schema_version": 2', '"schema_version": 1'))
        self.assertIn("schema_version", check().stdout)

    def test_wrong_dependency_hash_and_commit_fail(self):
        self.dependency.write_bytes(b"wrong")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            self.bundle()
        with self.assertRaisesRegex(ValueError, "validated commit"):
            source_bundle.create(self.repo, self.tag, "0" * 40, self.root, self.dependency)

    def test_archive_attributes_cannot_change_tag_contents(self):
        (self.repo / "README.md").write_text("Release commit: $Format:%H$\n")
        (self.repo / ".gitattributes").write_text("README.md export-subst\n")
        self.command("add", ".")
        self.command("-c", "commit.gpgsign=false", "commit", "-qm", "archive substitution")
        with self.assertRaisesRegex(ValueError, "changed tracked source"):
            source_bundle.tracked_source(self.repo, self.command("rev-parse", "HEAD").strip())
        (self.repo / ".gitattributes").write_text("docs/dependencies.md export-ignore\n")
        self.command("add", ".")
        self.command("-c", "commit.gpgsign=false", "commit", "-qm", "archive omission")
        with self.assertRaisesRegex(ValueError, "every tracked source file"):
            source_bundle.tracked_source(self.repo, self.command("rev-parse", "HEAD").strip())

    def test_missing_notice_and_forbidden_tracked_data_fail(self):
        (self.repo / "LICENSES/ISC.txt").unlink()
        self.command("add", "-u")
        self.command("-c", "commit.gpgsign=false", "commit", "-qm", "missing notice")
        with self.assertRaisesRegex(ValueError, "Missing required"):
            source_bundle.tracked_source(self.repo, self.command("rev-parse", "HEAD").strip())
        shutil.copyfile(ROOT / "LICENSES/ISC.txt", self.repo / "LICENSES/ISC.txt")
        (self.repo / "tests/private.wav").parent.mkdir(exist_ok=True)
        (self.repo / "tests/private.wav").write_bytes(b"restricted recording")
        self.command("add", ".")
        self.command("-c", "commit.gpgsign=false", "commit", "-qm", "bad data")
        with self.assertRaisesRegex(ValueError, "excludes"):
            source_bundle.tracked_source(self.repo, self.command("rev-parse", "HEAD").strip())

    def test_unsafe_paths_rejected(self):
        staging = json.loads((ROOT / "legal/source-inventory.json").read_text())
        for name in (".git/config", "build/audio.raw", "docs/audit.wav", "../LICENSE", "/LICENSE", "private-audit/foo"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                source_bundle.check_path(name, staging)


class ReferenceData(unittest.TestCase):
    def test_unknown_rights_stay_local_and_notices_survive(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            notice = root / "COPYING"
            notice.write_text("Synthetic fixture permission notice")
            sha = provenance.digest(notice)
            evidence = provenance.acquisition("https://example.invalid/audio", "https://example.invalid/terms",
                                              notices=[{"sha256": sha}])
            manifest = {"references": [{"name": "synthetic", "source": {"acquisition": evidence}}],
                        "corpus": {"notices": [{"path": "COPYING", "sha256": sha}]}}
            presentation = root / "pack"
            provenance.carry_notices(root, manifest, presentation)
            self.assertEqual((presentation / "notices/0-COPYING").read_bytes(), notice.read_bytes())
            self.assertIsNone(evidence["retrieved_at"])
            with self.assertRaisesRegex(ValueError, "permission"):
                provenance.check_public(presentation)
            evidence.update(redistribution="allowed", permission_source="synthetic test author grant")
            provenance.carry_notices(root, manifest, presentation)
            provenance.check_public(presentation)
            (presentation / "notices/0-COPYING").write_text("altered")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                provenance.check_public(presentation)

    def test_no_manifest_or_restricted_data_is_not_public(self):
        self.assertEqual(provenance.distribution({"references": [{"name": "unknown"}]})["redistribution"], "local-only")
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                provenance.safe_path(Path(directory), "../secret")

    def test_older_local_run_retains_notices(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "COPYING").write_text("Synthetic permission notice")
            notices = [{"file": "COPYING", "sha256": provenance.digest(root / "COPYING")}]
            (root / "corpus-manifest.json").write_text(json.dumps({"notices": notices}))
            manifest = {"references": [{"name": "old-run"}], "corpus": {"manifest": "corpus-manifest.json"}}
            provenance.carry_notices(root, manifest, root / "pack")
            self.assertEqual((root / "pack/notices/0-COPYING").read_bytes(), (root / "COPYING").read_bytes())
            with self.assertRaisesRegex(ValueError, "permission"):
                provenance.check_public(root / "pack")

    def test_dataset_report_keeps_evidence_and_checks_hashes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "dataset.json"
            self.assertEqual(provenance.retain_dataset(path, root / "out")["redistribution"], "unknown")
            (root / "NOTICE").write_text("Synthetic reference notice")
            evidence = provenance.acquisition("https://example.invalid/source", "https://example.invalid/terms",
                                              status="restricted", notices=[{"file": "NOTICE", "sha256": provenance.digest(root / "NOTICE")}])
            path.write_text(json.dumps({"acquisition": evidence}))
            record = provenance.retain_dataset(path, root / "out")
            self.assertEqual(record["redistribution"], "restricted")
            self.assertEqual((root / "out/notices/0-NOTICE").read_bytes(), (root / "NOTICE").read_bytes())
            (root / "NOTICE").write_text("tampered")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                provenance.retain_dataset(path, root / "out")


if __name__ == "__main__":
    unittest.main()
