#!/usr/bin/env python3
"""Unit tests for the scripts of .github/workflows/pr-performance.yml: tools/select_cases.py and
tools/compare_pr_benchmark.py (issues #54, #160)."""
from __future__ import annotations

import io
import os
import pathlib
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest import mock

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import compare_pr_benchmark as cpb  # noqa: E402
import select_cases as sc  # noqa: E402

RINGS = (
    "POLYGON sq\nRING 0 0 1 0 1 1 0 1\n"
    "POLYGON tri\nRING 0 0 4 0 0 3\n"
    "POLYGON rect\nRING 0 0 2 0 2 1 0 1\n"
)
HEADER = "case,n,reflex,part,seconds,area,x0,y0,x1,y1,x2,y2,x3,y3,type\n"


def row(case: str, part: str, seconds: float, area: str = "1.0", typ: str = "F") -> str:
    return f"{case},4,0,{part},{seconds},{area},0,0,1,0,1,1,0,1,{typ}\n"


class SelectCasesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.src = pathlib.Path(self.tmp.name) / "rings.txt"
        self.src.write_text(RINGS, encoding="utf-8")

    def tearDown(self):
        self.tmp.cleanup()

    def select(self, ids: str) -> str:
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(sc.main([ids, str(self.src)]), 0)
        return out.getvalue()

    def test_order_given(self):
        text = self.select("rect sq")
        self.assertEqual([line for line in text.splitlines() if line.startswith("POLYGON")],
                         ["POLYGON rect", "POLYGON sq"])
        self.assertEqual(text.count("RING "), 2)

    def test_missing_and_repeated_ids_fail(self):
        with self.assertRaises(SystemExit) as e:
            sc.main(["sq nope", str(self.src)])
        self.assertIn("nope", str(e.exception))
        with self.assertRaises(SystemExit):
            sc.main(["sq sq", str(self.src)])


class CompareTest(unittest.TestCase):
    def run_compare(self, files: dict[str, str]) -> tuple[int, str]:
        with tempfile.TemporaryDirectory() as tmp:
            d = pathlib.Path(tmp)
            (d / "environment.txt").write_text("base aaaa\nhead bbbb\n", encoding="utf-8")
            for name, text in files.items():
                (d / name).write_text(HEADER + text, encoding="utf-8")
            out = io.StringIO()
            env = {k: v for k, v in os.environ.items() if k != "GITHUB_STEP_SUMMARY"}
            with mock.patch.dict(os.environ, env, clear=True), mock.patch.object(sys, "argv", ["x", tmp]), \
                    redirect_stdout(out):
                code = cpb.main()
            return code, out.getvalue()

    def test_pruned_only_run(self):
        code, text = self.run_compare({
            "base-pruned-1.csv": row("sq", "largest", 2.0),
            "head-pruned-1.csv": row("sq", "largest", 1.0),
        })
        self.assertEqual(code, 0)
        self.assertIn("| sq | 2.000 | 1.000 | -50.0% |", text)
        self.assertNotIn("Full per-type solver", text)
        self.assertNotIn("Full solver by part", text)
        self.assertNotIn("Missing results", text)

    def test_mode_missing_for_one_revision_fails(self):
        code, text = self.run_compare({
            "base-pruned-1.csv": row("sq", "largest", 2.0),
            "head-pruned-1.csv": row("sq", "largest", 1.0),
            "base-full-1.csv": row("sq", "total", 3.0),
        })
        self.assertEqual(code, 1)
        self.assertIn("no full results for head", text)

    def test_different_answers_are_flagged(self):
        code, text = self.run_compare({
            "base-pruned-1.csv": row("sq", "largest", 2.0, area="1.0"),
            "head-pruned-1.csv": row("sq", "largest", 1.0, area="0.5"),
        })
        self.assertEqual(code, 0)
        self.assertIn("Results differ between base and head", text)

    def test_no_results_fails(self):
        code, _ = self.run_compare({})
        self.assertEqual(code, 1)


if __name__ == "__main__":
    unittest.main()
