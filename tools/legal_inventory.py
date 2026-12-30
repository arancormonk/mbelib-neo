#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Validate component evidence and render the inventory used by release SBOMs."""

import argparse
from datetime import date
import fnmatch
import hashlib
import itertools
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {"id", "name", "paths", "distribution", "origin", "revision", "license_declared",
          "license_concluded", "notices", "copyright_permission", "gpl_compatibility",
          "patent_status", "assessment", "sources", "review_date", "notice_sha256"}
ISC_DOCUMENTS = {"isc-origins": "docs/upstream-mbelib-attribution.md", "dsd-origins": "docs/upstream-dsd-attribution.md"}
SCHEMA = 2  # 1: source archives up to 2.6.16, whose inventories list no notices
SPDX_TAG = "SPDX-License-Identifier:"
COMMENT_MARKS = ("/*", "*/", "<!--", "-->")
# In a header each of these belongs to a notice of the inventory; below it none stands but where quotes_notices says so.
IN_HEADER = re.compile(r"(?i:copyright)|\u00a9|\(C\)|\(c\)\s*\d")
BELOW_HEADER = re.compile(r"SPDX-(?:License-Identifier|FileCopyrightText):|\u00a9\s*\d|\([Cc]\)\s*\d{4}"
                          r"|(?i:copyright)\s*:?\s*(?:\([Cc]\)|\u00a9|\d{4})")
C_SUFFIXES = (".c", ".h", ".h.in", ".cc", ".cpp", ".cxx", ".hh", ".hpp", ".hxx")


def load(root=ROOT):
    return json.loads((root / "legal/components.json").read_text(encoding="utf-8"))


def base_name(name):
    """The file a .license file stands for, or the file itself."""
    return name[:-len(".license")] if name.endswith(".license") else name


def owners(name, inventory):
    name = base_name(name)
    return [component for component in inventory["components"]
            if any(fnmatch.fnmatchcase(name, pattern) for pattern in component["paths"])
            and not any(fnmatch.fnmatchcase(name, pattern) for pattern in component.get("exclude", []))]


def expected_license(name, inventory):
    # two components under one license name it once
    return " AND ".join(dict.fromkeys(component["license_declared"] for component in owners(name, inventory)))


def top_comment(name, text):
    """The comments above the first line that is none, or a whole .license file."""
    if name.endswith(".license"):
        return text
    if name.endswith(".md"):
        # whole lines of one comment each
        comments = itertools.takewhile(lambda line: line.startswith("<!--") and line.find("-->") == len(line) - 3, text.split("\n"))
        return "\n".join(comments)
    comment = r"/\*.*?\*/|//[^\n]*" if name.endswith(C_SUFFIXES) else r"#[^\n]*"
    return re.match(rf"(?:\s*(?:{comment}))*", text, re.DOTALL)[0]


def words(comment):
    """A comment's words without its marks, so that line breaks and indentation do not matter."""
    for mark in COMMENT_MARKS:
        comment = comment.replace(mark, " ")
    return " ".join(re.sub(r"(?m)^\s*(?:#|\*|//)", " ", comment).split())


def declared_license(line):
    """The license id of a line that declares one and nothing else, or None."""
    text = words(line)
    return text[len(SPDX_TAG):].strip() if text.startswith(SPDX_TAG) else None


def notice_pattern(notice):
    """Matches the whole words of a notice; YYYY stands for a year or a range of years."""
    return re.compile(r"(?<!\S)" + re.escape(notice).replace("YYYY", r"\d{4}(?:-\d{4})?") + r"(?!\S)")


def permission_text(component, read):
    document = read(ISC_DOCUMENTS[component["id"]]).decode("utf-8")
    return re.search(r"Permission to use, copy, .* OF THIS SOFTWARE\.", words(document))[0]


def expected_notices(name, inventory):
    """The notices that the top of a file holds: its components' and its contributors'."""
    project = next(component for component in inventory["components"] if component["id"] == "first-party")
    notices = [notice for component in owners(name, inventory) for notice in component.get("header", [])
               if component is not project or name not in project["no_project_line"]["paths"]]
    return notices + [notice for entry in project["contributors"] if name in entry["paths"] for notice in entry["header"]]


def file_errors(name, header, text, inventory, read):
    text = text.replace("\r\n", "\n")
    comment = top_comment(header, text)
    declared = declared_license((text + "\n\n").split("\n")[text.startswith("#!")])
    expected = expected_license(name, inventory)
    if declared is None or comment.count(SPDX_TAG) != 1:
        yield f"SPDX-License-Identifier: not in line 1 (or below #!), or more than one; expected {expected}"
    elif declared != expected:
        yield f"SPDX-License-Identifier is {declared}, expected {expected}"
    rest = words(comment)
    notices = {notice: notice for notice in expected_notices(name, inventory)}
    notices.update({permission_text(component, read): f"the permission text of {ISC_DOCUMENTS[component['id']]}"
                    for component in owners(name, inventory) if name in component.get("whole_text", [])})
    for notice, title in notices.items():
        rest, count = notice_pattern(notice).subn(" ", rest)
        if not count:
            yield f"missing at the top: {title}"
    other = IN_HEADER.search(rest)
    if other:
        yield f"legal/components.json does not list this copyright notice for the file: {rest[other.start():][:70]}"
    below = text[len(comment):] if header == name else read(name).decode("utf-8", "replace")
    if name not in inventory["quotes_notices"] and BELOW_HEADER.search(below):
        yield ("below the header: a copyright notice or a license id; it belongs in the header, "
               "or the file in quotes_notices if it only quotes one")


def has_license_file(name, inventory):
    """Whether a file's header is in a .license file: it cannot hold one, or a tool rewrites or copies it as a whole."""
    return any(fnmatch.fnmatchcase(name, pattern) for pattern in inventory["license_files"])


def header_errors(inventory, read, names):
    """What is wrong with the license header of each file, or with the .license file next to it."""
    names, errors = set(names), []
    for name in sorted(names):
        if name != base_name(name):
            if base_name(name) not in names:
                errors.append(f"{name}: no file {base_name(name)}")
            elif not has_license_file(base_name(name), inventory):
                errors.append(f"{name}: the header belongs at the top of {base_name(name)}")
        elif not any(component["id"] == "license-texts" for component in owners(name, inventory)):
            header = name
            try:
                content = read(name)
                if has_license_file(name, inventory):
                    header = name + ".license"
                    content = read(header)
            except (KeyError, FileNotFoundError):
                errors.append(f"{name}: no file {header}")
            else:
                # (a file that is no text has no header either, and needs a .license file)
                text = content.decode("utf-8", "replace")
                errors += [f"{name}: {error}" for error in file_errors(name, header, text, inventory, read)]
    return errors


def check_older_sources(inventory, read, names):
    """The check that the releases up to 2.6.16 were made under."""
    for name in names:
        if name.endswith((".c", ".h", ".cc", ".patch")):
            declared = declared_license(read(name).decode("utf-8").splitlines()[0])
            if declared not in {component["license_declared"] for component in owners(name, inventory)}:
                raise ValueError(f"Unrecorded source license: {name}")


def validate(inventory, read, names):
    schema = inventory.get("schema_version")
    if schema not in (1, SCHEMA) or inventory.get("aggregate_license_concluded") != "NOASSERTION":
        raise ValueError("Expected reviewed inventory schema and conservative aggregate conclusion")
    ids = set()
    for component in inventory["components"]:
        if FIELDS - component.keys() or component["id"] in ids:
            raise ValueError("Incomplete or duplicate component record")
        ids.add(component["id"])
        date.fromisoformat(component["review_date"])
        for notice in component["notices"]:
            content = read(notice)
            if not content.strip():
                raise ValueError(f"Empty notice: {notice}")
            if hashlib.sha256(content.replace(b"\r\n", b"\n")).hexdigest() != component["notice_sha256"].get(notice):
                raise ValueError(f"Retained notice hash mismatch: {notice}")
        for source in component["sources"]:
            if "://" not in source:
                read(source.split("#", 1)[0])
        if component["distribution"] and component["copyright_permission"] == "unresolved":
            exception = component.get("exception", "")
            if not exception or exception not in read("legal/status.md").decode():
                raise ValueError("Distributed unresolved component lacks a disclosed exception")
        declared = component["license_declared"]
        for license_id in re.findall(r"LicenseRef-[A-Za-z0-9.-]+", declared):
            if not any(Path(n).stem == license_id for n in component["notices"]):
                raise ValueError(f"Custom license lacks extracted text: {license_id}")
        document = ISC_DOCUMENTS.get(component["id"])
        if document and document not in component["notices"]:
            raise ValueError(f"{component['id']} lacks its attribution document: {document}")
    required = {"first-party", "isc-origins", "pffft-neo", "etsi-data", "op25-tooling",
                "dvsi-reference", "etsi-reference", "speech-corpora", "license-texts"}
    if schema == SCHEMA:
        required.add("dsd-origins")
    if not required.issubset(ids):
        raise ValueError("Component inventory is incomplete")
    names = list(names)
    for name in names:
        if not owners(name, inventory):
            raise ValueError(f"Uncovered source: {name}")
    if schema == 1:
        check_older_sources(inventory, read, names)
    errors = header_errors(inventory, read, names) if schema == SCHEMA else []
    if errors:
        raise ValueError("License headers (CONTRIBUTING.md says what a file needs):\n" + "\n".join(errors))
    gpl3 = read("LICENSES/GPL-3.0-or-later.txt").decode()
    if "Version 3, 29 June 2007" not in gpl3 or "END OF TERMS AND CONDITIONS" not in gpl3:
        raise ValueError("Complete GPLv3 text is required")
    for name in ("LICENSES/ISC.txt", *(document for component, document in ISC_DOCUMENTS.items() if component in ids)):
        if "Permission to use, copy, modify" not in read(name).decode():
            raise ValueError("ISC permission notice is missing")


def table(inventory):
    lines = ["<!-- SPDX-License-Identifier: GPL-2.0-or-later -->",
             "<!-- Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com> -->",
             "# Component inventory", "",
             "Generated from `components.json` by `tools/legal_inventory.py --write-table`.", "",
             "| Component | Declared license | Assessed license | Distributed in | Permission / GPL compatibility |",
             "| --- | --- | --- | --- | --- |"]
    for c in inventory["components"]:
        lines.append(f"| {c['id']} | {c['license_declared']} | {c['license_concluded']} | "
                     f"{', '.join(c['distribution']) or 'external only'} | "
                     f"{c['copyright_permission']} / {c['gpl_compatibility']} |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-table", action="store_true")
    args = parser.parse_args()
    inventory = load()
    if inventory.get("schema_version") != SCHEMA:
        raise ValueError(f"legal/components.json: expected schema_version {SCHEMA}")
    output = ROOT / "legal/component-table.md"
    expected = table(inventory)
    if args.write_table:
        output.write_text(expected, encoding="utf-8")
    # Include new working files for local preflight; release bundling uses Git objects.
    names = subprocess.check_output(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
                                    cwd=ROOT).decode().split("\0")
    validate(inventory, lambda name: (ROOT / name).read_bytes(), filter(None, names))
    if not output.is_file() or output.read_text(encoding="utf-8") != expected:
        raise ValueError("Component table is stale; run tools/legal_inventory.py --write-table")
    print("Component evidence and notices checked; this is not legal clearance.")


if __name__ == "__main__":
    main()
