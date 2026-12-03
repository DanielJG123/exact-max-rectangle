#!/usr/bin/env python3
"""Unit tests for tools/profile_archive.py (issue #116)."""
from __future__ import annotations

import hashlib
import io
import json
import os
import pathlib
import subprocess
import sys
import tarfile
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest import mock

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import profile_archive as pa  # noqa: E402

SOLVER = "3aed5238628063a8dfb73d2dc490761b0ec39c7a"


def make_run_dir(path: pathlib.Path, workload: str = "general-smoke", **extra) -> pathlib.Path:
    path.mkdir(parents=True)
    meta = {"workload_name": workload, "solver_rev": SOLVER, **extra}
    (path / "run.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    for name in ("repeats.jsonl", "summary.csv", "report.md"):
        (path / name).write_text(f"{name}\n", encoding="utf-8")
    return path


def make_bundle(tmp: pathlib.Path, run_id: str, corrupt: bool = False) -> pathlib.Path:
    name = f"profile-general-smoke-3aed523-run{run_id}"
    src = make_run_dir(tmp / "src" / name)
    tarball = tmp / "dl" / f"{name}-bundle" / f"{name}.tar.gz"
    tarball.parent.mkdir(parents=True)
    with tarfile.open(tarball, "w:gz") as tf:
        tf.add(src, arcname=name)
    digest = hashlib.sha256(tarball.read_bytes()).hexdigest()
    if corrupt:
        digest = "0" * 64
    tarball.with_name(tarball.name + ".sha256").write_text(f"{digest}  {tarball.name}\n", encoding="utf-8")
    return tarball


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = pathlib.Path(self._tmp.name)
        self.repo = self.tmp / "repo"
        (self.repo / "spec").mkdir(parents=True)

    def tearDown(self):
        self._tmp.cleanup()

    def test_bundle_verified_extracted_and_archived(self):
        tarball = make_bundle(self.tmp, "46304636234")
        found, _ = pa.find_bundle(self.tmp / "dl", "46304636234")
        self.assertEqual(found, tarball)
        digest = pa.verify_sha256(tarball)
        src = pa.safe_extract(tarball, self.tmp / "x")
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(src, self.repo, "general-smoke-run46304636234", (digest, tarball.name), True, False)
        self.assertEqual(dest, (self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234").resolve())
        self.assertTrue((dest / "repeats.jsonl").is_file())
        # The sidecar names the original artifact, so `sha256sum -c` checks that file.
        self.assertEqual((dest / "bundle.sha256").read_text(encoding="utf-8"), f"{digest}  {tarball.name}\n")
        self.assertEqual(tarball.name, "profile-general-smoke-3aed523-run46304636234.tar.gz")
        # A second archive of the same run is refused unless forced.
        with self.assertRaises(SystemExit), redirect_stdout(io.StringIO()):
            pa.archive_dir(src, self.repo, "general-smoke-run46304636234", (digest, tarball.name), True, False)

    def test_root_reached_through_a_symlink(self):
        # macOS temp and checkout paths often run through /var -> /private/var.
        link = self.tmp / "repo-link"
        try:
            link.symlink_to(self.repo, target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("symlinks unavailable")
        src = make_run_dir(self.tmp / "local")
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(src, link, "general-smoke-run46304636234", None, True, False)
        self.assertTrue((self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234/run.json").is_file())
        self.assertEqual(dest, (self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234").resolve())

    def test_bundle_names_must_stay_inside_runs_dir(self):
        src = make_run_dir(self.tmp / "local")
        victim = self.repo / "spec/profile/keep.txt"
        victim.parent.mkdir(parents=True, exist_ok=True)
        victim.write_text("keep\n", encoding="utf-8")
        outside = self.repo / "spec/outside"
        outside.mkdir()
        for name in ("..", ".", "../../outside", "a/b", "a\\b", "/abs", "-flag", ".hidden", ""):
            with self.subTest(name=name), self.assertRaises(SystemExit), redirect_stdout(io.StringIO()):
                pa.archive_dir(src, self.repo, name, None, True, True)
        self.assertTrue(victim.is_file())
        self.assertTrue(outside.is_dir())
        # A workload label from a downloaded run.json goes through the same check.
        bad = make_run_dir(self.tmp / "bad", workload="../../outside")
        with self.assertRaises(SystemExit), redirect_stdout(io.StringIO()):
            pa.archive_dir(bad, self.repo, "../../outside-run123456", None, True, True)
        self.assertTrue(outside.is_dir())

    def test_redirected_runs_root_is_refused(self):
        outside = self.tmp / "outside-runs"
        outside.mkdir()
        runs = self.repo / "spec/profile/runs"
        runs.parent.mkdir(parents=True, exist_ok=True)
        if os.name == "nt":
            subprocess.run(["cmd", "/c", "mklink", "/J", str(runs), str(outside)], check=True, capture_output=True)
        else:
            runs.symlink_to(outside, target_is_directory=True)
        try:
            src = make_run_dir(self.tmp / "local")
            with self.assertRaises(SystemExit), redirect_stdout(io.StringIO()):
                pa.archive_dir(src, self.repo, "general-smoke-run46304636234", None, True, True)
            self.assertEqual(list(outside.iterdir()), [])
        finally:
            if os.name == "nt" and runs.exists():
                subprocess.run(["cmd", "/c", "rmdir", str(runs)], check=True, capture_output=True)

    def test_force_replacement_keeps_previous_archive_on_copy_error(self):
        v1 = make_run_dir(self.tmp / "v1")
        (v1 / "report.md").write_text("v1 report\n", encoding="utf-8")
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(v1, self.repo, "general-smoke-run46304636234", None, True, False)
        v2 = make_run_dir(self.tmp / "v2")
        (v2 / "report.md").write_text("v2 report\n", encoding="utf-8")

        def failing_copy(src, target, redact):
            (target / "partial.txt").write_text("incomplete\n", encoding="utf-8")
            raise OSError("simulated copy failure")

        with mock.patch.object(pa, "copy_bundle", side_effect=failing_copy):
            with self.assertRaises(OSError), redirect_stdout(io.StringIO()):
                pa.archive_dir(v2, self.repo, "general-smoke-run46304636234", None, True, True)
        self.assertEqual((dest / "report.md").read_text(encoding="utf-8"), "v1 report\n")
        self.assertEqual(pa.missing_evidence(dest), [])
        self.assertEqual([p.name for p in dest.parent.iterdir()], [dest.name])

    def test_force_replacement_rolls_back_on_publish_error(self):
        v1 = make_run_dir(self.tmp / "v1")
        (v1 / "report.md").write_text("v1 report\n", encoding="utf-8")
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(v1, self.repo, "general-smoke-run46304636234", None, True, False)
        v2 = make_run_dir(self.tmp / "v2")
        (v2 / "report.md").write_text("v2 report\n", encoding="utf-8")

        real_rename = pathlib.Path.rename

        def failing_publish(self_path, target):
            if ".stage-" in self_path.name and target == dest:
                raise OSError("simulated publish failure")
            return real_rename(self_path, target)

        with mock.patch.object(pathlib.Path, "rename", failing_publish):
            with self.assertRaises(OSError), redirect_stdout(io.StringIO()):
                pa.archive_dir(v2, self.repo, "general-smoke-run46304636234", None, True, True)
        self.assertEqual((dest / "report.md").read_text(encoding="utf-8"), "v1 report\n")
        self.assertEqual(pa.missing_evidence(dest), [])
        self.assertEqual([p.name for p in dest.parent.iterdir()], [dest.name])

    def test_empty_evidence_cannot_replace_or_satisfy_an_archive(self):
        run_id = "46304636234"
        src = make_run_dir(self.tmp / "complete")
        name = f"general-smoke-run{run_id}"
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(src, self.repo, name, None, True, False)
        original = {name: (dest / name).read_bytes() for name in pa.EXPECTED_FILES}
        (src / "repeats.jsonl").write_bytes(b"")
        with self.assertRaisesRegex(SystemExit, "lacks repeats.jsonl"):
            pa.archive_dir(src, self.repo, name, None, True, True)
        self.assertEqual({name: (dest / name).read_bytes() for name in original}, original)

        (dest / "repeats.jsonl").write_bytes(b"")
        (self.repo / "spec/09.md").write_text(f"Hosted run `{run_id}`.\n", encoding="utf-8")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("lacks repeats.jsonl", out.getvalue())

    def test_incomplete_run_is_not_archived_or_counted(self):
        partial = self.tmp / "partial"
        partial.mkdir()
        (partial / "run.json").write_text(json.dumps({"workload_name": "w", "solver_rev": SOLVER}), encoding="utf-8")
        with self.assertRaises(SystemExit) as cm, redirect_stdout(io.StringIO()):
            pa.archive_dir(partial, self.repo, "w-run46304636234", None, True, False)
        self.assertIn("repeats.jsonl", str(cm.exception))
        # A hand-copied directory holding only run.json does not satisfy the citation check.
        d = self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234"
        d.mkdir(parents=True)
        (d / "run.json").write_text("{}", encoding="utf-8")
        (self.repo / "spec/09.md").write_text("Hosted run `46304636234`.\n", encoding="utf-8")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("lacks repeats.jsonl, summary.csv, report.md", out.getvalue())

    def test_checksum_mismatch_is_refused(self):
        tarball = make_bundle(self.tmp, "1234567890", corrupt=True)
        with self.assertRaises(SystemExit) as cm:
            pa.verify_sha256(tarball)
        self.assertIn("checksum mismatch", str(cm.exception))

    def test_unsafe_tar_member_is_refused(self):
        bad = self.tmp / "bad.tar.gz"
        with tarfile.open(bad, "w:gz") as tf:
            data = b"x"
            info = tarfile.TarInfo("../escape.txt")
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
        with self.assertRaises(SystemExit):
            pa.safe_extract(bad, self.tmp / "x")

    def test_home_paths_redacted_runner_paths_kept(self):
        src = make_run_dir(
            self.tmp / "local",
            workload="thread-sweep-local-star24",
            binary="C:\\\\Users\\\\someone\\\\scratch\\\\choi_benchmark.exe",
            corpus="/home/someone/build/star24.txt",
            hosted="/home/runner/work/exact-max-rectangle/build/choi_benchmark",
            mac="/Users/someone/build/x",
            spaced="C:\\Users\\Example Person\\build\\choi_benchmark.exe",
            spaced_fwd="C:/Users/Example Person/build/star24.txt",
            lower_win="C:\\users\\Example Person\\benchmark.exe",
            unix_lower="/users/not-a-home/benchmark",
            command_line="python3 tools/profile_runner.py C:\\Users\\Example Person\\b.exe C:\\Users\\someone\\c.txt",
        )
        (src / "report.md").write_text(
            "Binary: `C:\\Users\\Example Person\\build\\choi_benchmark.exe`\n", encoding="utf-8"
        )
        with redirect_stdout(io.StringIO()):
            dest = pa.archive_dir(src, self.repo, "thread-sweep-local-star24", None, True, False)
        text = (dest / "run.json").read_text(encoding="utf-8")
        report = (dest / "report.md").read_text(encoding="utf-8")
        for t in (text, report):
            self.assertNotIn("someone", t)
            self.assertNotIn("Example", t)
            self.assertNotIn("Person", t)
        meta = json.loads(text)
        self.assertEqual(meta["spaced"], "<home>\\build\\choi_benchmark.exe")
        self.assertEqual(meta["spaced_fwd"], "<home>/build/star24.txt")
        self.assertEqual(meta["lower_win"], "<home>\\benchmark.exe")
        self.assertEqual(meta["unix_lower"], "/users/not-a-home/benchmark")
        self.assertEqual(report, "Binary: `<home>\\build\\choi_benchmark.exe`\n")
        self.assertIn("<home>", text)
        self.assertIn("/home/runner/work/exact-max-rectangle", text)
        json.loads(text)  # still valid JSON

    def test_check_finds_missing_and_accepts_archived_or_allowlisted(self):
        (self.repo / "spec/09.md").write_text(
            "| smoke (run `46304636234`) |\n"
            "Hosted runs `46306929004` and `46306926496`.\n"
            "See https://github.com/o/r/actions/runs/555555555 for details.\n"
            "A digest 9586460766004cd86121f3e346c831401083599b60dff83310f03b6079e1ec0e run.\n"
            "Counted 12345678901 events without the r-word.\n",
            encoding="utf-8",
        )
        cites = pa.cited_runs(self.repo)
        self.assertEqual(set(cites), {"46304636234", "46306929004", "46306926496", "555555555"})
        with redirect_stdout(io.StringIO()):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        for rid in ("46304636234", "46306929004"):
            make_run_dir(self.repo / f"spec/profile/runs/3aed523/general-smoke-run{rid}")
        (self.repo / "spec/profile/unarchived_runs.txt").write_text(
            "# id  reason\n46306926496  superseded\n555555555  scratch run\n", encoding="utf-8"
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 0)
        self.assertIn("0 missing", out.getvalue())

    def test_archived_reports_do_not_count_as_citations(self):
        d = make_run_dir(self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234")
        (d / "report.md").write_text("Run 99999999999 report\n", encoding="utf-8")
        self.assertEqual(pa.cited_runs(self.repo), {})

    def test_check_validates_linked_bundle_paths_and_targets(self):
        d1 = make_run_dir(self.repo / "spec/profile/runs/3aed523/general-smoke-run46304636234")
        (self.repo / "spec/09.md").write_text(
            "Hosted run `46304636234` archived at `spec/profile/runs/3aed523/general-smoke-run46304636234/`.\n"
            "Template `spec/profile/runs/<solver-short>/<workload>-run<id>/` is ignored.\n",
            encoding="utf-8",
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 0)
        self.assertIn("1 linked bundle(s), 1 complete, 0 broken", out.getvalue())

        # A link to a missing file inside an otherwise complete bundle fails.
        (self.repo / "spec/profile/notes.md").write_text(
            "See [missing](runs/3aed523/general-smoke-run46304636234/no-such-file.md).\n",
            encoding="utf-8",
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("no-such-file.md", out.getvalue())

        # An incomplete sibling directory for the same cited run ID also fails, even when d1 is complete.
        (self.repo / "spec/profile/notes.md").unlink()
        d2 = self.repo / "spec/profile/runs/50785c8/general-smoke-run46304636234"
        d2.mkdir(parents=True)
        (d2 / "run.json").write_text("{}", encoding="utf-8")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("50785c8/general-smoke-run46304636234", out.getvalue())
        self.assertTrue(d1.is_dir())

    def test_check_strips_fragments_and_validates_markdown_reference_links(self):
        bundle = make_run_dir(self.repo / "spec/profile/runs/3aed523/local")
        (bundle / "hotspots.md").write_text("# Timings\n", encoding="utf-8")
        # Inline link containing ../spec/profile/runs/...#timings must strip the fragment on both passes.
        example = self.repo / "spec/example.md"
        example.write_text(
            "See [Timings](../spec/profile/runs/3aed523/local/hotspots.md#timings) "
            "and [Summary][ok-ref] and [ok-short] and [ok-collapsed][].\n"
            "\n"
            "[ok-ref]: profile/runs/3aed523/local/report.md#section\n"
            "[ok-short]: profile/runs/3aed523/local/hotspots.md?raw=1#timings\n"
            "[ok-collapsed]: profile/runs/3aed523/local/\n"
            "[unused-ref]: profile/runs/3aed523/local/unused-missing.md\n",
            encoding="utf-8",
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 0)
        self.assertIn("3 linked bundle(s), 3 complete, 0 broken", out.getvalue())

        # A used reference link pointing to a missing file must fail.
        example.write_text(
            "See [Missing output][profile].\n"
            "\n"
            "[profile]: profile/runs/3aed523/local/missing.md\n",
            encoding="utf-8",
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("spec/profile/runs/3aed523/local/missing.md", out.getvalue())
        self.assertIn("1 linked bundle(s), 0 complete, 1 broken", out.getvalue())


class ReleaseNotesTests(unittest.TestCase):
    def test_profile_bundle_links_use_the_release_tag(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmpd = pathlib.Path(tmp)
            (tmpd / "assets").mkdir()
            out = tmpd / "notes.md"
            subprocess.run(
                [sys.executable, str(ROOT / "tools/release_helper.py"), "render-notes",
                 "--tag", "v0.2.0", "--version", "0.2.0", "--prs-version", "0.2.1", "--prs-minor", "0.2",
                 "--assets-dir", str(tmpd / "assets"), "--output", str(out),
                 "--prs-sha256", "a" * 64,
                 "--profile-bundle", "profile-general-smoke-0.2.0.tar.gz", "--repo", "owner/repo"],
                check=True, capture_output=True,
            )
            notes = out.read_text(encoding="utf-8")
        base = "https://github.com/owner/repo/releases/download/v0.2.0/profile-general-smoke-0.2.0.tar.gz"
        self.assertIn(f"[`profile-general-smoke-0.2.0.tar.gz`]({base})", notes)
        self.assertIn(f"[`profile-general-smoke-0.2.0.tar.gz.sha256`]({base}.sha256)", notes)
        self.assertIn(f"curl -fLO {base}.sha256", notes)
        self.assertIn("a" * 64 + "  pedestrian-ray-shooting-0.2.1.tar.gz", notes)


if __name__ == "__main__":
    unittest.main()
