#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Check native and fuzzing selection from tools/ci_changed_files.sh.

PR fuzzing runs on every pull request so its checks can be required, and skips the
fuzzers when this count is zero. It must retain the workflow's former `paths:`
coverage, including deletions, both sides of a rename and src/external/, and cover
the classifier that now makes this decision.
"""

import os
import subprocess
import sys
import tempfile

BASE_FILES = {
    "cmake/Pffft.cmake": "# dependency\n",
    "tools/ci-dependency-pins.env": "PFFFT_SHA=pin\n",
    "CMakeLists.txt": "project(t C)\n",
    ".clusterfuzzlite/build.sh": "#!/bin/bash\n",
    ".github/workflows/cflite_pr.yml": "name: fuzz\n",
    ".github/workflows/other.yml": "name: other\n",
    "docs/notes.md": "notes\n",
    "fuzz/fuzz_frame.c": "int f;\n",
    "include/mbelib-neo/mbelib.h": "int h;\n",
    "src/core/mbelib.c": "int c;\n",
    "src/external/pffft/pffft.c": "int p;\n",
    "sub/CMakeLists.txt": "add_library(s s.c)\n",
    "tools/helper.sh": "#!/bin/bash\n",
}


def run(git, repo, *args):
    result = subprocess.run([git, *args], cwd=repo, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    return result.stdout.strip()


def write(repo, path, text):
    full = os.path.join(repo, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def commit_all(git, repo, message):
    run(git, repo, "add", "-A")
    run(git, repo, "commit", "-q", "-m", message)
    return run(git, repo, "rev-parse", "HEAD")


def run_helper(bash, script, repo, base, head, default_out_dir=False):
    """Run the helper from the repository and return (returncode, GITHUB_OUTPUT values, stderr)."""
    # Outside the repository, so no case commits another's output, unless the case is about the default
    # output directory inside the checkout.
    scratch = os.path.dirname(repo)
    out_args = [] if default_out_dir else ["--out-dir", os.path.join(scratch, "ci-out")]
    github_output = os.path.join(scratch, "github-output")
    if os.path.exists(github_output):
        os.remove(github_output)
    # The helper runs bare `git`: put the git this test was given first on its PATH.
    path = os.path.dirname(os.path.abspath(GIT)) + os.pathsep + os.environ.get("PATH", "")
    env = dict(os.environ, GITHUB_OUTPUT=github_output, PATH=path)
    result = subprocess.run(
        [bash, script, "--base", base, "--head", head, "--no-header-expansion", *out_args],
        cwd=repo, env=env, capture_output=True, text=True, timeout=60,
    )
    outputs = {}
    if os.path.exists(github_output):
        with open(github_output, encoding="utf-8") as handle:
            outputs = dict(line.split("=", 1) for line in handle.read().splitlines() if "=" in line)
    return result.returncode, outputs, result.stderr


def listed_targets(repo, outputs):
    with open(os.path.join(os.path.dirname(repo), "ci-out", "fuzz_targets.txt"), encoding="utf-8") as handle:
        listed = [line for line in handle.read().splitlines() if line]
    assert int(outputs["fuzz_targets"]) == len(listed), (outputs, listed)
    return listed


def fuzz_targets(bash, git, script, repo, base, change):
    """Branch from base, apply change(repo), and return (count, listed paths, outputs)."""
    run(git, repo, "checkout", "-q", "--detach", base)
    change(repo)
    commit_all(git, repo, "change")
    returncode, outputs, stderr = run_helper(bash, script, repo, base, "HEAD")
    assert returncode == 0, stderr
    listed = listed_targets(repo, outputs)
    return int(outputs["fuzz_targets"]), listed, outputs


def modify(path):
    return lambda repo: write(repo, path, "changed\n")


def delete(path):
    return lambda repo: os.remove(os.path.join(repo, path))


GIT = "git"


def main():
    global GIT
    bash, git, script = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
    GIT = git
    with tempfile.TemporaryDirectory(prefix="mbe_ci_changed_files_") as scratch:
        repo = os.path.join(scratch, "repo")
        os.mkdir(repo)
        run(git, repo, "init", "-q")
        # Commits start git's auto-maintenance detached; it could still be
        # writing in .git when the temporary directory is removed.
        run(git, repo, "config", "maintenance.auto", "false")
        run(git, repo, "config", "user.name", "ci-changed-files test")
        run(git, repo, "config", "user.email", "ci-changed-files@example.invalid")
        run(git, repo, "config", "commit.gpgsign", "false")
        # The quoting case needs git's default quoting, whatever the global config says.
        run(git, repo, "config", "core.quotePath", "true")
        for path, text in BASE_FILES.items():
            write(repo, path, text)
        base = commit_all(git, repo, "base")

        cases = [
            ("docs only", modify("docs/notes.md"), []),
            ("deleted docs", delete("docs/notes.md"), []),
            ("root prose", modify("README.md"), []),
            ("unknown input", modify("new-build-input.conf"), []),
            ("library source", modify("src/core/mbelib.c"), ["src/core/mbelib.c"]),
            ("public header", modify("include/mbelib-neo/mbelib.h"), ["include/mbelib-neo/mbelib.h"]),
            ("fuzz harness", modify("fuzz/fuzz_frame.c"), ["fuzz/fuzz_frame.c"]),
            ("fuzz build script", modify(".clusterfuzzlite/build.sh"), [".clusterfuzzlite/build.sh"]),
            ("this workflow", modify(".github/workflows/cflite_pr.yml"), [".github/workflows/cflite_pr.yml"]),
            ("classifier workflow", modify(".github/workflows/ci-changes.yml"), [".github/workflows/ci-changes.yml"]),
            ("classifier helper", modify("tools/ci_changed_files.sh"), ["tools/ci_changed_files.sh"]),
            ("another workflow", modify(".github/workflows/other.yml"), []),
            ("top-level CMakeLists.txt", modify("CMakeLists.txt"), ["CMakeLists.txt"]),
            ("nested CMakeLists.txt", modify("sub/CMakeLists.txt"), []),
            ("tool script", modify("tools/helper.sh"), []),
            ("vendored source", modify("src/external/pffft/pffft.c"), ["src/external/pffft/pffft.c"]),
            ("deleted header", delete("include/mbelib-neo/mbelib.h"), ["include/mbelib-neo/mbelib.h"]),
        ]
        for label, change, expected in cases:
            count, listed, outputs = fuzz_targets(bash, git, script, repo, base, change)
            assert listed == expected, (label, listed, expected)
            assert count == len(expected), (label, count)
            native = "false" if label in ("docs only", "deleted docs", "root prose") else "true"
            assert outputs["native_needed"] == native, (label, outputs)
            print(f"PASS {label}: fuzz_targets={count}, native_needed={native}")

        def rename_source_to_prose(repo_dir):
            os.rename(os.path.join(repo_dir, "src/core/mbelib.c"), os.path.join(repo_dir, "docs/source.md"))

        count, listed, outputs = fuzz_targets(bash, git, script, repo, base, rename_source_to_prose)
        assert count == 1 and listed == ["src/core/mbelib.c"], outputs
        assert outputs["native_needed"] == "true", outputs
        print("PASS source renamed into prose retains native and fuzz coverage")

        for path in ("cmake/Pffft.cmake", "tools/ci-dependency-pins.env"):
            for change in (modify, delete):
                count, listed, outputs = fuzz_targets(bash, git, script, repo, base, change(path))
                assert count == 1 and listed == [path], outputs
                assert int(outputs["dependency_scan_targets"]) == 1, outputs
                print(f"PASS dependency {change.__name__}: {path}")

        def rename_out(repo_dir):
            os.makedirs(os.path.join(repo_dir, "lib"), exist_ok=True)
            os.rename(os.path.join(repo_dir, "src/core/mbelib.c"), os.path.join(repo_dir, "lib/mbelib.c"))

        count, listed, outputs = fuzz_targets(bash, git, script, repo, base, rename_out)
        assert listed == ["src/core/mbelib.c"], listed
        print(f"PASS rename out of src/: fuzz_targets={count}")

        # The vendored tree stays out of the other target sets, as before.
        _, _, outputs = fuzz_targets(bash, git, script, repo, base, modify("src/external/pffft/pffft.c"))
        assert outputs["semgrep_targets"] == "0" and outputs["format_files"] == "0", outputs
        print("PASS vendored source stays out of the analysis target sets")

        # git quotes a name with non-ASCII bytes, quotes or tabs unless asked for raw (-z) output, and a quoted
        # name matches no prefix: every set must see the raw name.
        odd_names = ["src/caf\u00e9.c", "src/quote\"name.c", "src/tab\tname.c"]
        count, listed, outputs = fuzz_targets(
            bash, git, script, repo, base, lambda repo_dir: [write(repo_dir, name, "x\n") for name in odd_names])
        assert listed == sorted(odd_names), listed
        assert outputs["semgrep_targets"] == "3" and outputs["format_files"] == "3", outputs
        print(f"PASS raw names with non-ASCII, quote and tab: fuzz_targets={count}")

        # A file replaced by a symlink is a type change to git, and is still a changed file.
        def link_source(repo_dir):
            os.remove(os.path.join(repo_dir, "src/core/mbelib.c"))
            os.symlink(os.path.join("..", "..", "docs", "notes.md"), os.path.join(repo_dir, "src/core/mbelib.c"))

        _, listed, outputs = fuzz_targets(bash, git, script, repo, base, link_source)
        status = run(git, repo, "diff", "--name-status", base, "HEAD")
        assert status.startswith("T"), status
        assert listed == ["src/core/mbelib.c"], listed
        assert outputs["changed_paths"] == "1" and outputs["semgrep_targets"] == "1", outputs
        print("PASS a file replaced by a symlink is listed")

        # The selection follows the pull request's own changes (base...head), as GitHub's paths filter did. An
        # edit main already made the same way stays in scope against the head; against the merge commit it would
        # vanish, which is why cflite_pr.yml passes the pull request's head.
        run(git, repo, "checkout", "-q", "--detach", base)
        write(repo, "src/core/mbelib.c", "same edit\n")
        main_tip = commit_all(git, repo, "main makes the edit")
        run(git, repo, "checkout", "-q", "--detach", base)
        write(repo, "src/core/mbelib.c", "same edit\n")
        write(repo, "docs/notes.md", "and docs\n")
        pr_head = commit_all(git, repo, "pull request makes it too")
        returncode, outputs, stderr = run_helper(bash, script, repo, main_tip, pr_head)
        assert returncode == 0, stderr
        assert listed_targets(repo, outputs) == ["src/core/mbelib.c"], outputs
        run(git, repo, "checkout", "-q", "--detach", main_tip)
        run(git, repo, "merge", "-q", "--no-edit", "--no-ff", pr_head)
        merge = run(git, repo, "rev-parse", "HEAD")
        returncode, outputs, stderr = run_helper(bash, script, repo, main_tip, merge)
        assert returncode == 0 and listed_targets(repo, outputs) == [], (outputs, stderr)
        print("PASS an edit main already has stays in scope against the pull request head")

        # Everything under the checkout comes from the pull request, including the default output directory.
        # Symlinks to /dev/null where the helper writes (a list, and the raw-diff file an earlier version kept
        # there) must not empty what the jobs read.
        def plant_links(repo_dir):
            write(repo_dir, "src/core/mbelib.c", "planted\n")
            links = os.path.join(repo_dir, ".ci", "changed-files")
            os.makedirs(links, exist_ok=True)
            for name in ("fuzz_targets.txt", "semgrep_targets.txt", ".diff-paths.z"):
                os.symlink(os.devnull, os.path.join(links, name))

        run(git, repo, "checkout", "-q", "--detach", base)
        plant_links(repo)
        planted = commit_all(git, repo, "plant links")
        returncode, outputs, stderr = run_helper(bash, script, repo, base, planted, default_out_dir=True)
        assert returncode == 0, stderr
        assert outputs["fuzz_targets"] == "1" and outputs["semgrep_targets"] == "1", outputs
        for name in ("fuzz_targets.txt", "semgrep_targets.txt"):
            listed = os.path.join(repo, ".ci", "changed-files", name)
            assert not os.path.islink(listed), name
            with open(listed, encoding="utf-8") as handle:
                assert handle.read() == "src/core/mbelib.c\n", name
        run(git, repo, "checkout", "-q", "-f", "--detach", base)
        run(git, repo, "clean", "-q", "-fdx")
        print("PASS symlinks planted in the output directory do not empty the lists")

        # A directory, or a link to one, where a list goes fails the helper: the rename would put the list inside
        # it, and the path would read as an empty list. So does a changed name with a newline in it, which the
        # line-based lists cannot hold.
        def expect_refused(label, change, message):
            run(git, repo, "checkout", "-q", "-f", "--detach", base)
            run(git, repo, "clean", "-q", "-fdx")
            change(repo)
            head = commit_all(git, repo, label)
            returncode, outputs, stderr = run_helper(bash, script, repo, base, head, default_out_dir=True)
            assert returncode != 0, (label, outputs)
            assert message in stderr, (label, stderr)
            assert not outputs, (label, outputs)
            print(f"PASS {label} fails the helper")

        def directory_at_list(repo_dir):
            write(repo_dir, "src/core/mbelib.c", "directory case\n")
            write(repo_dir, ".ci/changed-files/fuzz_targets.txt/keep", "x\n")

        def link_to_directory_at_list(repo_dir):
            write(repo_dir, "src/core/mbelib.c", "link case\n")
            write(repo_dir, "elsewhere/keep", "x\n")
            os.makedirs(os.path.join(repo_dir, ".ci", "changed-files"), exist_ok=True)
            os.symlink(os.path.join("..", "..", "elsewhere"),
                       os.path.join(repo_dir, ".ci", "changed-files", "fuzz_targets.txt"))

        expect_refused("a directory at a list path", directory_at_list, "is a directory")
        expect_refused("a link to a directory at a list path", link_to_directory_at_list, "is a directory")
        expect_refused("a changed name with a newline", lambda repo_dir: write(repo_dir, "src/line\nbreak.c", "x\n"),
                       "contains a newline")
        run(git, repo, "checkout", "-q", "-f", "--detach", base)
        run(git, repo, "clean", "-q", "-fdx")

        # A diff that fails must fail the helper: an empty list would read as "nothing changed" and let the
        # fuzzing and every other changed-files job pass without doing their work. Both commits resolve, so the
        # helper gets past its ref checks, but git diff rejects an invalid diff setting.
        run(git, repo, "checkout", "-q", "--detach", base)
        write(repo, "src/core/mbelib.c", "after a failing diff\n")
        changed = commit_all(git, repo, "change")
        run(git, repo, "config", "diff.context", "notanumber")
        returncode, outputs, stderr = run_helper(bash, script, repo, base, changed)
        assert returncode != 0, (outputs, stderr)
        assert "git diff between" in stderr, stderr
        assert "fuzz_targets" not in outputs and "changed_paths" not in outputs, outputs
        print("PASS a failing diff fails the helper instead of reporting no changes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
