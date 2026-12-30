#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by arancormonk <180709949+arancormonk@users.noreply.github.com>
"""Exercise the job-lock check and PR cleanup without contacting GitHub."""

import copy
import hashlib
import importlib.util
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


locks = load("check_ci_concurrency")
cleanup = load("ci_cancel_closed_pr")
WORKFLOW = """name: test
on: workflow_dispatch
jobs:
  build:
    runs-on: ubuntu-latest
    steps:
      - run: echo checked
"""
LOCKED = WORKFLOW.replace(
    "    steps:\n",
    "    concurrency:\n"
    "      group: release-publish\n"
    "      cancel-in-progress: false\n"
    "      queue: max\n"
    "    steps:\n",
)
PR = {
    "number": 12,
    "state": "closed",
    "created_at": "2026-10-01T10:00:00Z",
    "closed_at": "2026-10-01T11:00:00Z",
    "base": {"repo": {"id": 1}},
    "head": {"repo": {"id": 2}, "ref": "fix/branch"},
}
RUN = {
    "id": 34,
    "event": "pull_request",
    "status": "in_progress",
    "repository": {"id": 1},
    "head_repository": {"id": 2},
    "head_branch": "fix/branch",
    "created_at": "2026-10-01T10:30:00Z",
    "pull_requests": [],
}


ALL_LOCKS = {lock for held in locks.LOCKS.values() for lock in held.values()}


class JobLockTests(unittest.TestCase):
    def assert_rejected(self, source, *args):
        with self.assertRaises(ValueError):
            locks.check_workflow(source, *args)

    def test_repository(self):
        # The whole tree through the entry point, as workflow_lint.sh runs it.
        result = subprocess.run(
            [sys.executable, str(ROOT / "tools/check_ci_concurrency.py")],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        with_argument = subprocess.run(
            [sys.executable, str(ROOT / "tools/check_ci_concurrency.py"), "x.yml"],
            cwd=ROOT,
            capture_output=True,
            check=False,
        )
        self.assertEqual(with_argument.returncode, 2)

    def test_which_jobs_share_a_lock(self):
        # Stated apart from the table, so that a wrong table fails too.
        self.assertEqual(
            locks.LOCKS,
            {
                "ci.yml": {
                    "publish-release": "release-publish",
                    "update-aur-git": "aur-mbelib-neo-git",
                    "update-aur-release": "aur-mbelib-neo",
                }
            },
        )

    def test_each_lock_stays_on_its_own_job(self):
        for name, held in locks.LOCKS.items():
            source = (ROOT / ".github/workflows" / name).read_text()
            for job, lock in held.items():
                with self.subTest(workflow=name, job=job):
                    for other in ALL_LOCKS - {lock}:
                        self.assert_rejected(source, {**held, job: other})
                    start = source.index(f"\n  {job}:\n")
                    unlocked = source[:start] + source[start:].replace(
                        locks.lock_block(lock) + "\n", "", 1
                    )
                    self.assertNotEqual(unlocked, source)
                    self.assert_rejected(unlocked, held)

    def test_jobs_without_a_lock_are_left_to_github(self):
        locks.check_workflow(WORKFLOW)
        locks.check_workflow(LOCKED, {"build": "release-publish"})
        self.assert_rejected(LOCKED)
        self.assert_rejected(WORKFLOW, {"build": "release-publish"})
        self.assert_rejected(WORKFLOW, {"gone": "release-publish"})
        self.assert_rejected(WORKFLOW.replace("    runs-on: ubuntu-latest\n", ""))
        self.assert_rejected("on: push\njobs:\n  build:\n")

    def test_other_spellings_of_a_group_are_rejected(self):
        for setting in (
            "    concurrency: ci-worker-01\n",
            "    concurrency: {group: ci-worker-01}\n",
            '    "concurrency": ci-worker-01\n',
            "    ? concurrency\n    : ci-worker-01\n",
        ):
            with self.subTest(setting=setting):
                self.assert_rejected(
                    WORKFLOW.replace("    steps:\n", setting + "    steps:\n")
                )
        reindented = "\n".join(
            "  " + line if line.startswith("    ") else line
            for line in LOCKED.splitlines()
        )
        self.assert_rejected(reindented)
        self.assert_rejected(reindented, {"build": "release-publish"})
        self.assert_rejected(
            "on: push\njobs:\n  build:\n    {runs-on: x, concurrency: y}\n"
        )
        self.assert_rejected("on: push\njobs: {build: {concurrency: y}}\n")

    def test_lock_settings_are_exact(self):
        for old, new in (
            ("      queue: max\n", "      queue: single\n"),
            ("      queue: max\n", "      queue: max'\n"),
            ("      queue: max\n", ""),
            ("cancel-in-progress: false", "cancel-in-progress: true"),
            ("group: release-publish", "group: release-publish'"),
            ("group: release-publish", "group: release-publish-${{ github.ref }}"),
        ):
            with self.subTest(new=new):
                self.assert_rejected(
                    LOCKED.replace(old, new), {"build": "release-publish"}
                )

    def test_jobs_that_may_publish_need_the_lock(self):
        def granting(lines, source=WORKFLOW):
            return source.replace("    steps:\n", lines + "    steps:\n")

        write = "    permissions:\n      actions: read\n      contents: write # why\n"
        self.assert_rejected(granting(write))
        locks.check_workflow(granting(write, LOCKED), {"build": "release-publish"})
        locks.check_workflow(granting("    permissions: {}\n"))
        locks.check_workflow(
            granting("    permissions:\n      contents: read # no contents: write\n")
        )
        for unreadable in (
            "    permissions: {contents: write}\n",
            "    permissions: write-all\n",
            "    permissions:\n      contents: write\n      contents: read\n",
            "    permissions:\n      contents: 'write'\n",
            "    permissions:\n      contents: # why\n        write\n",
            "    permissions:\n      actions: &level write\n      contents: *level\n",
        ):
            with self.subTest(permissions=unreadable):
                self.assert_rejected(granting(unreadable))
        locks.check_workflow("# permissions are set per job\n" + WORKFLOW)
        self.assert_rejected("\ufeff" + WORKFLOW)
        self.assert_rejected("on: push\njobs:\n  # build:\n")
        for head in (
            "permissions:\n  contents: write\n",
            "permissions: write-all\n",
            '"permissions": {contents: write}\n',
            "? permissions\n: write-all\n",
        ):
            with self.subTest(head=head):
                self.assert_rejected(WORKFLOW.replace("jobs:\n", head + "jobs:\n"))
        self.assert_rejected(
            WORKFLOW.replace("echo checked", "git clone aur@aur.archlinux.org:x.git")
        )
        self.assert_rejected("env:\n  AUR: aur@aur.archlinux.org\n" + WORKFLOW)

    def test_only_the_changes_workflow_is_called(self):
        call = "on: push\njobs:\n  call:\n    uses: {}\n"
        locks.check_workflow(call.format(locks.CHANGES_WORKFLOW + " # reason"))
        self.assert_rejected(call.format("owner/repo/.github/workflows/build.yml@main"))

    def test_matrices_are_literal_unlimited_and_always_expand(self):
        matrix = WORKFLOW.replace(
            "    steps:\n",
            "    needs: changes\n    if: ${{ !cancelled() }}\n"
            "    strategy:\n      fail-fast: false\n      matrix:\n        include:\n"
            "          - arch: x64\n    steps:\n",
        )
        locks.check_workflow(matrix)
        condition = "if: ${{ !cancelled() }}"
        for old, new in (
            ("fail-fast: false", "max-parallel: 1"),
            ("        include:\n", "        arch: [x64, arm64]\n        include:\n"),
            ("        include:\n          - arch: x64\n", "        include: ${{ x }}\n"),
            ("          - arch: x64\n", ""),
            ("          - arch: x64\n", "            arch: x64\n"),
            ("          - arch: x64\n", "          *legs\n"),
            ("          - arch: x64\n", '          "\\x24{{ fromJSON(x) }}"\n'),
            ("arch: x64", "arch: ${{ needs.changes.outputs.native_needed }}"),
            (condition, "if: needs.changes.outputs.native_needed == 'true'"),
            ("needs: changes", "needs: [*classifier]"),
            ("needs: changes", "needs:\n      - changes"),
        ):
            with self.subTest(new=new):
                self.assert_rejected(matrix.replace(old, new))
        # Analysis jobs may come first, but a skipped one must not hide the checks.
        gate = "(needs.lint.result == 'success' || needs.lint.result == 'skipped')"
        gated = matrix.replace("needs: changes", "needs: [changes, lint]").replace(
            condition, f"if: >-\n      !cancelled() &&\n      {gate}"
        )
        locks.check_workflow(gated)
        for old, new in (
            (" || needs.lint.result == 'skipped'", ""),
            ("|| needs.lint.result", "|| needs.other.result"),
            ("!cancelled() &&", "success() &&"),
            ("needs.lint.result", "needs.changes.result"),
            (gate, gate + " &&\n      needs.changes.outputs.native_needed == 'true'"),
        ):
            with self.subTest(gate=new):
                self.assert_rejected(gated.replace(old, new))
        self.assert_rejected(
            gated.replace("needs: [changes, lint]", "needs:\n      - changes").replace(
                "!cancelled()", "needs.changes.outputs.native_needed == 'true'"
            )
        )

    def test_aliases_and_duplicates_are_rejected(self):
        for invalid in (
            WORKFLOW.replace("  build:\n", "  build: &build\n"),
            WORKFLOW.replace("    steps:\n", "    steps: &steps\n"),
            WORKFLOW + "  test:\n    runs-on: ubuntu-latest\n    steps: *steps\n",
            WORKFLOW.replace("    steps:\n", "    <<: *hidden\n    steps:\n"),
            WORKFLOW.replace("    steps:\n", "    runs-on: other\n    steps:\n"),
            WORKFLOW + WORKFLOW[WORKFLOW.index("  build:") :],
        ):
            with self.subTest(workflow=invalid):
                self.assert_rejected(invalid)


class WorkflowTests(unittest.TestCase):
    @unittest.skipUnless(
        os.name == "posix" and shutil.which("bash"), "requires a POSIX Bash runner"
    )
    def test_aur_release_never_goes_back(self):
        source = (ROOT / ".github/workflows/ci.yml").read_text()
        job = source[source.index("\n  update-aur-release:\n") :]
        step = job[job.index("        id: check\n") :].split("      - name:", 1)[0]
        script = textwrap.dedent(step.split("        run: |\n", 1)[1])
        for published, released, needed in (
            ("2.9.0", "2.10.0", "true"),
            ("2.10.0", "2.9.0", "false"),
            ("2.10.0", "2.10.0", "true"),  # same version, new checksum
            (None, "2.9.0", "true"),  # a new package
            ("", "2.9.0", None),  # unreadable: stop
        ):
            # Python 3.8, on Ubuntu 20.04, has no parenthesized context managers.
            with self.subTest(
                published=published, released=released
            ), tempfile.TemporaryDirectory() as tmp:
                package = pathlib.Path(tmp, "aur-package")
                package.mkdir()
                # PKGBUILD may compute the version; .SRCINFO has the result.
                (package / "PKGBUILD").write_text(
                    f"pkgver=$_ver\nsha256sums=('{'0' * 64}')\n"
                )
                if published is not None:
                    (package / ".SRCINFO").write_text(
                        f"pkgbase = x\n\tpkgver = {published}\n\tpkgrel = 1\n"
                    )
                output = pathlib.Path(tmp, "output")
                run = script.replace(
                    "${{ steps.release_meta.outputs.pkgver }}", released
                ).replace("${{ steps.release_meta.outputs.sha256 }}", "1" * 64)
                self.assertNotIn("${{", run)
                result = subprocess.run(
                    ["bash", "-euo", "pipefail", "-c", run],
                    cwd=tmp,
                    env={**os.environ, "GITHUB_OUTPUT": str(output)},
                    check=False,
                    capture_output=True,
                )
                self.assertEqual(result.returncode == 0, needed is not None)
                self.assertEqual(
                    output.read_text() if output.exists() else None,
                    None
                    if needed is None
                    else f"current_pkgver={published or 0}\nneeds_update={needed}\n",
                )

    def test_dispatch_does_not_cancel_push_ci(self):
        workflow = (ROOT / ".github/workflows/ci.yml").read_text()
        concurrency = locks.block(workflow, "concurrency", 0)
        self.assertIn("${{ github.event_name }}", concurrency)

    @unittest.skipIf(os.name == "nt", "AUR metadata runs in the Linux job")
    def test_aur_recovery_uses_validated_release_not_dispatch_branch(self):
        jobs = locks.block((ROOT / ".github/workflows/ci.yml").read_text(), "jobs", 0)
        aur = locks.block(jobs, "update-aur-release", 2)
        self.assertIn("github.event_name == 'workflow_dispatch'", aur)
        self.assertIn("github.ref == 'refs/heads/main'", aur)
        self.assertIn("ref: ${{ needs.validate-release-tag.outputs.commit }}", aur)
        self.assertIn("RELEASE_TAG: ${{ needs.validate-release-tag.outputs.tag }}", aur)
        publisher = locks.block(jobs, "publish-release", 2)
        self.assertIn("!inputs.update_aur_only", publisher)
        step = aur.split("      - name: Compute release metadata\n", 1)[1].split("      - name:", 1)[0]
        script = textwrap.dedent(step.split("        run: |\n", 1)[1])
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            curl = root / "curl"
            curl.write_text("#!/bin/sh\nprintf '%s\\n' \"$@\" > \"$REQUEST_LOG\"\nprintf 'synthetic release source\\n'\n")
            curl.chmod(0o755)
            env = {**os.environ, "PATH": str(root) + os.pathsep + os.environ["PATH"],
                   "RELEASE_TAG": "v2.6.0", "GITHUB_REF_NAME": "main",
                   "GITHUB_REPOSITORY": "arancormonk/mbelib-neo",
                   "GITHUB_OUTPUT": str(root / "output"), "REQUEST_LOG": str(root / "request")}
            subprocess.run(["bash", "-euo", "pipefail", "-c", script], env=env, check=True, capture_output=True)
            self.assertIn("/archive/refs/tags/v2.6.0.tar.gz", (root / "request").read_text())
            self.assertEqual((root / "output").read_text(),
                             "pkgver=2.6.0\nsha256=" + hashlib.sha256(b"synthetic release source\n").hexdigest() + "\n")

    @unittest.skipIf(os.name == "nt", "AUR validation runs in the Linux job")
    def test_invalid_aur_recovery_options_fail_before_network_access(self):
        base = {**os.environ, "GITHUB_EVENT_NAME": "workflow_dispatch", "GITHUB_REF": "refs/heads/main",
                "RELEASE_RECOVERY_TAG": "v2.6.0", "RELEASE_RECOVERY_RUN_ID": "123",
                "RELEASE_REBUILD_PACKAGES": "false", "RELEASE_AUR_ONLY": "true"}
        for overrides, message in (
            ({"RELEASE_REBUILD_PACKAGES": "true"}, "either package rebuilding or AUR-only"),
            ({"RELEASE_AUR_ONLY": "invalid"}, "must be true or false"),
            ({"GITHUB_REF": "refs/heads/unreviewed"}, "reviewed workflow on main"),
            ({"RELEASE_RECOVERY_TAG": ""}, "existing tag and numeric source run ID"),
        ):
            with self.subTest(overrides=overrides):
                result = subprocess.run(["bash", str(ROOT / "tools/ci_validate_release_tag.sh")],
                                        env={**base, **overrides}, capture_output=True, text=True, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)

    def test_release_jobs_ignore_skipped_ancestors_but_require_successful_checks(self):
        jobs = locks.block((ROOT / ".github/workflows/ci.yml").read_text(), "jobs", 0)
        for name in ("package-release", "update-aur-release"):
            job = locks.block(jobs, name, 2)
            condition = re.search(r"^    if: >-\n((?:      .+(?:\n|$))+)", job, re.MULTILINE)[1]
            self.assertIn("!cancelled()", condition)
            needs = re.search(r"^    needs: \[([^\]]+)\]$", job, re.MULTILINE)[1].split(",")
            for dependency in needs:
                with self.subTest(job=name, dependency=dependency):
                    self.assertIn(f"needs.{dependency.strip()}.result == 'success'", condition)

    def test_codeql_category_does_not_follow_the_matrix(self):
        # The default category lists every matrix value, so a change to the
        # matrix would orphan the results already uploaded for main.
        source = (ROOT / ".github/workflows/codeql.yml").read_text()
        self.assertRegex(
            source,
            r"\n        uses: github/codeql-action/analyze@.*\n        with:\n"
            r"          category: /language:\$\{\{ matrix\.language \}\}\n",
        )


class FakeAPI:
    def __init__(self):
        self.pr = copy.deepcopy(PR)
        self.open_prs = []
        self.runs = [copy.deepcopy(RUN)]
        self.calls = []
        self.cancel_error = False
        self.completed = False
        self.reopen_after_listing = False

    def __call__(self, path, *, paginate=False, method="GET"):
        self.calls.append((path, method, paginate))
        if path.endswith("/pulls/12"):
            return copy.deepcopy(self.pr)
        if "/pulls?" in path:
            assert paginate
            return [[], self.open_prs]
        if "/actions/runs?" in path:
            assert paginate
            if self.reopen_after_listing:
                self.pr["state"] = "open"
            return [{"workflow_runs": []}, {"workflow_runs": copy.deepcopy(self.runs)}]
        if path.endswith("/cancel"):
            assert method == "POST"
            if self.cancel_error:
                raise subprocess.CalledProcessError(1, ["gh", "api"])
            return None
        if path.endswith("/actions/runs/34"):
            return {"status": "completed" if self.completed else "in_progress"}
        raise AssertionError(f"Unexpected request {path}")

    def cancellations(self):
        return [path for path, method, _ in self.calls if method == "POST"]


class CleanupTests(unittest.TestCase):
    def test_empty_association_after_merge_and_fork_identity(self):
        self.assertTrue(cleanup.belongs_to_pr(RUN, PR, 1))
        for field, value in (
            ("event", "push"),
            ("status", "completed"),
            ("repository", {"id": 99}),
            ("head_repository", {"id": 99}),
            ("head_repository", None),
            ("head_branch", "another-branch"),
            ("created_at", "2026-10-01T09:00:00Z"),
            ("created_at", "2026-10-01T11:01:00Z"),
            ("pull_requests", [{"number": 13}]),
            ("pull_requests", [{"number": 12}, {"number": 13}]),
        ):
            with self.subTest(field=field, value=value):
                self.assertFalse(cleanup.belongs_to_pr({**RUN, field: value}, PR, 1))

    def test_matching_explicit_association(self):
        self.assertTrue(
            cleanup.belongs_to_pr({**RUN, "pull_requests": [{"number": 12}]}, PR, 1)
        )

    def test_deleted_fork_does_not_match_another_fork(self):
        pr = copy.deepcopy(PR)
        pr["head"]["repo"] = None
        self.assertFalse(cleanup.belongs_to_pr(RUN, pr, 1))

    def test_all_pages_are_snapshotted_and_duplicate_runs_cancel_once(self):
        api = FakeAPI()
        api.runs.append({**RUN, "id": 35, "status": "pending"})
        self.assertEqual(cleanup.cancel_closed_pr("owner/repo", 12, api), [34, 35])
        self.assertEqual(len(api.cancellations()), 2)
        listing = [
            i for i, (path, _, _) in enumerate(api.calls) if "/actions/runs?" in path
        ]
        posting = [i for i, (_, method, _) in enumerate(api.calls) if method == "POST"]
        self.assertLess(max(listing), min(posting))

    def test_open_pr_and_reopened_pr_are_preserved(self):
        for reopen_later in (False, True):
            with self.subTest(reopen_later=reopen_later):
                api = FakeAPI()
                if reopen_later:
                    api.reopen_after_listing = True
                else:
                    api.pr["state"] = "open"
                self.assertEqual(cleanup.cancel_closed_pr("owner/repo", 12, api), [])
                self.assertEqual(api.cancellations(), [])

    def test_other_open_pr_on_same_source_branch_is_preserved(self):
        api = FakeAPI()
        api.open_prs = [{**PR, "number": 13, "state": "open"}]
        self.assertEqual(cleanup.cancel_closed_pr("owner/repo", 12, api), [])
        self.assertEqual(api.cancellations(), [])

    def test_other_fork_with_same_branch_does_not_block_cleanup(self):
        api = FakeAPI()
        other = copy.deepcopy(PR)
        other["head"]["repo"]["id"] = 99
        api.open_prs = [other]
        self.assertEqual(cleanup.cancel_closed_pr("owner/repo", 12, api), [34])

    def test_completion_race_is_harmless_but_api_failure_is_not_hidden(self):
        api = FakeAPI()
        api.cancel_error = True
        api.completed = True
        self.assertEqual(cleanup.cancel_closed_pr("owner/repo", 12, api), [])
        api.completed = False
        with self.assertRaises(subprocess.CalledProcessError):
            cleanup.cancel_closed_pr("owner/repo", 12, api)


if __name__ == "__main__":
    unittest.main()
