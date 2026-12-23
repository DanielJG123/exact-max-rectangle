#!/usr/bin/env python3
"""Unit tests for the notched polygon family of tools/benchmark.py and its case IDs in
tools/profile_runner.py (issue #156): k reflex vertices at a fixed n."""
from __future__ import annotations

import io
import pathlib
import random
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from types import SimpleNamespace

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import benchmark as bm  # noqa: E402
import profile_runner as pr  # noqa: E402


class NotchedRingTest(unittest.TestCase):
    def test_every_grid_ring_is_valid(self):
        # The scaling-notched grid: simple, counterclockwise, exactly k reflex vertices, no three
        # consecutive collinear vertices, n vertices.
        for n in (16, 24, 32):
            for k in (0, 1, 2, 4, 8):
                if n - 2 * k < 3:
                    continue
                for dname, depth in bm.NOTCH_DEPTHS.items():
                    for seed in range(3):
                        name = f"notched-n{n}-k{k}-{dname}-s{seed}"
                        ring = bm.notched_ring(n, k, depth, random.Random(name))
                        self.assertEqual(len(ring), n, name)
                        self.assertEqual(bm.ring_problems(ring, k), [], name)

    def test_deterministic(self):
        a = bm.notched_ring(24, 4, 0.1, random.Random("x"))
        b = bm.notched_ring(24, 4, 0.1, random.Random("x"))
        self.assertEqual(a, b)

    def test_too_many_notches(self):
        with self.assertRaises(ValueError):
            bm.notched_ring(16, 7, 0.1, random.Random(0))

    def test_ring_problems_detects_invalid_rings(self):
        square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        self.assertEqual(bm.ring_problems(square, 0), [])
        self.assertIn("not counterclockwise", bm.ring_problems(square[::-1], 0))
        self.assertTrue(any("reflex" in p for p in bm.ring_problems(square, 1)))
        collinear = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        self.assertIn("three consecutive collinear vertices", bm.ring_problems(collinear, 0))
        bowtie = [(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]
        self.assertTrue(any("meet" in p for p in bm.ring_problems(bowtie, 0)))

    def test_rings_command_ids(self):
        args = SimpleNamespace(corpus=None, family="notched", sizes=[16], notches=[0, 1, 8], depths=["d01"], seeds=2)
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(bm.cmd_rings(args), 0)
        names = [line.split()[1] for line in out.getvalue().splitlines() if line.startswith("POLYGON ")]
        # k = 8 needs n - 2k >= 3, so it is skipped at n = 16.
        self.assertEqual(names, ["notched-n16-k0-d01-s0", "notched-n16-k0-d01-s1",
                                 "notched-n16-k1-d01-s0", "notched-n16-k1-d01-s1"])


class CaseIdTest(unittest.TestCase):
    def test_scaling_ids(self):
        m = pr.SCALING_CASE_RE.match("notched-n32-k4-d10-s2")
        self.assertIsNotNone(m)
        self.assertEqual((m.group(1), m.group(2), m.group(3), m.group(4), m.group(5)), ("notched", "32", "4", "10", "2"))
        m = pr.SCALING_CASE_RE.match("star-n16-s0")
        self.assertEqual((m.group(1), m.group(2), m.group(3), m.group(5)), ("star", "16", None, "0"))

    def test_rings_file_properties(self):
        ring = bm.notched_ring(16, 2, 0.01, random.Random("p"))
        text = "POLYGON notched-n16-k2-d01-s0\nRING " + " ".join(f"{x!r} {y!r}" for x, y in ring) + "\n"
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "rings.txt"
            path.write_text(text, encoding="utf-8")
            cases, kind, _meta = pr.load_cases(path, None)
        self.assertEqual(kind, "rings_txt")
        self.assertEqual(cases[0]["family"], "notched")
        self.assertEqual(cases[0]["properties"]["notches"], 2)
        self.assertAlmostEqual(cases[0]["properties"]["notch_depth"], 0.01)


if __name__ == "__main__":
    unittest.main()
