#!/usr/bin/env python3
"""Unit tests for tools/perf_hotspots.py rendering and for archiving its matrix runs (#121)."""
from __future__ import annotations

import io
import json
import pathlib
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import perf_hotspots as ph  # noqa: E402
import profile_archive as pa  # noqa: E402

SOLVERS = ("3aed5238628063a8dfb73d2dc490761b0ec39c7a", "50785c8aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa")
LONG = "choi::TypeF::generate<" + "x" * 700 + ">()"

HEADER = "# Samples: 16K of event 'cpu/cycles/P'\n# Event count (approx.): 60765801604\n#\n"
SELF = HEADER + (
    "    23.90%  libflint.so.18  [.] qqbar_roots_fmpz_poly          \n"
    "     0.40%  choi_benchmark  [.] choi::small()\n"
)
CHILDREN = HEADER + (
    "    93.20%     0.10%  choi_benchmark  [.] choi::TypeF::run()\n"
    f"    41.20%     0.20%  choi_benchmark  [.] {LONG}\n"
    "            |\n            ---choi::TypeF::run()\n"
    "     0.50%     0.50%  choi_benchmark  [.] choi::below_cut()\n"
)
DSO = HEADER + "    60.00%  libflint.so.18\n     4.00%  choi_benchmark\n"


def make_perf_dir(path: pathlib.Path, solver: str, case: str = "star-n32-s1") -> pathlib.Path:
    path.mkdir(parents=True)
    meta = {"workload_name": f"perf-{case}-t1", "kind": "perf-hotspots", "case": case, "threads": 1,
            "solver_rev": solver, "build": "test", "binary_sha256": "0" * 64, "case_sha256": "1" * 64,
            "perf_version": "perf version 7", "freq_hz": 999, "call_graph": "fp", "wall_s_under_perf": 1.0,
            "record_command": "perf record -F 999 -- <build>/choi_benchmark"}
    (path / "run.json").write_text(json.dumps(meta), encoding="utf-8")
    (path / "perf-self.txt").write_text(SELF, encoding="utf-8")
    (path / "perf-children.txt").write_text(CHILDREN, encoding="utf-8")
    (path / "perf-dso.txt").write_text(DSO, encoding="utf-8")
    (path / "perf.data").write_bytes(b"\0" * 1024)
    return path


class RenderTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = pathlib.Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_render_only_writes_only_hotspots_md(self):
        d = make_perf_dir(self.tmp / "out", SOLVERS[0])
        before = {p.name: p.read_bytes() for p in d.iterdir()}
        with redirect_stdout(io.StringIO()):
            self.assertEqual(ph.main(["--render-only", str(d)]), 0)
        after = {p.name: p.read_bytes() for p in d.iterdir()}
        self.assertEqual(set(after) - set(before), {"hotspots.md"})
        for name, data in before.items():
            self.assertEqual(after[name], data, f"{name} changed")

    def test_tables_filter_in_memory_and_label_cycle_shares(self):
        d = make_perf_dir(self.tmp / "out", SOLVERS[0])
        md = ph.render(d, 25)
        self.assertIn("inclusive cycle share", md)
        self.assertIn("estimated shares of CPU cycles", md)
        self.assertIn("event count (approx.) 60,765,801,604", md)
        self.assertNotIn("below_cut", md)  # inclusive rows under 1% are not tabled
        self.assertIn("choi::TypeF::generate<...>()", md)  # long symbols parsed whole
        self.assertNotIn("samples per object", md.lower())
        self.assertNotIn("Call edges", md)  # bundles recorded before perf-edges.txt still render

    def test_call_edges_charge_library_time_to_the_nearest_solver_frame(self):
        script = (
            "    3000\n"
            "\t    7f01 __gmpn_hgcd2+0x55 (/usr/lib/x86_64-linux-gnu/libgmp.so.10.5.0)\n"
            "\t    7f02 __gmpz_gcd+0x10 (/usr/lib/x86_64-linux-gnu/libgmp.so.10.5.0)\n"
            "\t    5501 choi::operator*(std::vector<__gmp_expr<__mpq_struct [1], __mpq_struct [1]> > const&)+0x9"
            " (/home/r/build/choi_benchmark)\n"
            "\t    5502 choi::TypeB3::build_chart() const+0x1 (/home/r/build/choi_benchmark)\n"
            "\n"
            "    1000\n"
            "\t    5503 choi::TypeF::run()+0x4 (/home/r/build/choi_benchmark)\n"
            "\t    5504 main+0x2 (/home/r/build/choi_benchmark)\n"
            "\n"
            "    5\n"
            "\t    7f03 [unknown] ([unknown])\n"
        )
        edges, total = ph.call_edges(script)
        self.assertEqual(total, 4005)
        self.assertEqual(edges, {
            ("choi::operator*()", "choi::TypeB3::build_chart() const", "__gmpz_gcd"): 3000,
            ("choi::TypeF::run()", "main", ph.SOLVER_SELF): 1000,
            ("(outside the solver)", "", "[unknown]"): 5,
        })
        d = make_perf_dir(self.tmp / "out", SOLVERS[0])
        ph.write_edges(edges, total, d / "perf-edges.txt")
        md = ph.render(d, 25)
        self.assertIn("| 1 | 74.91% | `choi::operator*()` | `choi::TypeB3::build_chart() const` | `__gmpz_gcd` |", md)
        self.assertIn("| 2 | 24.97% | `choi::TypeF::run()` | `main` | `(self)` |", md)
        self.assertIn("| — | `[unknown]` |", md)


class ArchiveMatrixRunTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = pathlib.Path(self._tmp.name)
        self.repo = self.tmp / "repo"
        (self.repo / "spec").mkdir(parents=True)
        self.dl = self.tmp / "dl"
        for solver in SOLVERS:
            for case in ("star-n32-s1", "g2-convex-n128-s0"):
                art = f"perf-{case}-{solver[:7]}-t1-run46600305189"
                make_perf_dir(self.dl / art / f"perf-{case}-t1-run46600305189", solver, case)

    def tearDown(self):
        self._tmp.cleanup()

    def test_every_artifact_archived_without_perf_data(self):
        tarball, raw = pa.find_bundle(self.dl, "46600305189")
        self.assertIsNone(tarball)
        self.assertEqual(len(raw), 4)
        for r in raw:
            ph.render(r, 25)
        with redirect_stdout(io.StringIO()):
            dests = pa.archive_raw_dirs(raw, self.repo, "46600305189", True, False)
        names = sorted(d.relative_to((self.repo / pa.RUNS_DIR).resolve()).as_posix() for d in dests)
        self.assertEqual(names, [
            "3aed523/perf-g2-convex-n128-s0-t1-run46600305189", "3aed523/perf-star-n32-s1-t1-run46600305189",
            "50785c8/perf-g2-convex-n128-s0-t1-run46600305189", "50785c8/perf-star-n32-s1-t1-run46600305189",
        ])
        for d in dests:
            self.assertFalse((d / "perf.data").exists())
            self.assertEqual((d / "perf-children.txt").read_text(encoding="utf-8"), CHILDREN)
        (self.repo / "spec/hotspots.md").write_text("Hosted run [46600305189](x)\n", encoding="utf-8")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 0)
        self.assertIn("1 cited run(s), 1 archived", out.getvalue())

    def test_matrix_run_is_checked_whole_before_writing(self):
        _, raw = pa.find_bundle(self.dl, "46600305189")
        for r in raw:
            ph.render(r, 25)
        (raw[-1] / "hotspots.md").unlink()  # one artifact incomplete
        with self.assertRaises(SystemExit) as cm, redirect_stdout(io.StringIO()):
            pa.archive_raw_dirs(raw, self.repo, "46600305189", True, False)
        self.assertIn("hotspots.md", str(cm.exception))
        self.assertFalse((self.repo / pa.RUNS_DIR).exists())

    def test_perf_bundle_needs_its_reports(self):
        d = make_perf_dir(self.repo / "spec/profile/runs/3aed523/perf-star-n32-s1-t1-run46600305189", SOLVERS[0])
        self.assertEqual(pa.missing_evidence(d), ["hotspots.md"])
        ph.render(d, 25)
        self.assertEqual(pa.missing_evidence(d), [])

    def test_check_requires_every_linked_matrix_output_to_exist_and_be_complete(self):
        _, raw = pa.find_bundle(self.dl, "46600305189")
        for r in raw:
            ph.render(r, 25)
        with redirect_stdout(io.StringIO()):
            dests = pa.archive_raw_dirs(raw, self.repo, "46600305189", True, False)
        hotspots = self.repo / "spec/profile/hotspots.md"
        hotspots.parent.mkdir(parents=True, exist_ok=True)
        hotspots.write_text(
            "Hosted run [46600305189](https://github.com/o/r/actions/runs/46600305189).\n"
            "| `star` | [`runs/3aed523/perf-star-n32-s1-t1-run46600305189/hotspots.md`]"
            "(runs/3aed523/perf-star-n32-s1-t1-run46600305189/hotspots.md)"
            " | [`runs/50785c8/perf-star-n32-s1-t1-run46600305189/hotspots.md`]"
            "(runs/50785c8/perf-star-n32-s1-t1-run46600305189/hotspots.md) |\n"
            "| `convex` | [`runs/3aed523/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md`]"
            "(runs/3aed523/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md)"
            " | [`runs/50785c8/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md`]"
            "(runs/50785c8/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md) |\n",
            encoding="utf-8",
        )
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 0)
        self.assertIn("4 linked bundle(s), 4 complete, 0 broken", out.getvalue())

        # Removing one required evidence file from one matrix output must fail even while 3 are complete.
        victim_file = dests[0] / "perf-children.txt"
        saved = victim_file.read_text(encoding="utf-8")
        victim_file.unlink()
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        self.assertIn("perf-children.txt", out.getvalue())
        victim_file.write_text(saved, encoding="utf-8")

        # Removing three of the four matrix directories must fail and report all three broken links.
        for d in dests[1:]:
            shutil.rmtree(d)
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(pa.cmd_check(type("A", (), {"root": str(self.repo)})()), 1)
        text = out.getvalue()
        self.assertIn("4 linked bundle(s), 1 complete, 3 broken", text)
        for d in dests[1:]:
            self.assertIn(d.name, text)


if __name__ == "__main__":
    unittest.main()
