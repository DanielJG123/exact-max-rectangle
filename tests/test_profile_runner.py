#!/usr/bin/env python3
"""Unit tests for tools/profile_runner.py (issue #10)."""
from __future__ import annotations

import csv
import io
import json
import math
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import profile_runner as pr  # noqa: E402


FAKE_BENCH_SCRIPT = r'''
import sys, time

args = sys.argv[1:]
emit_stats = False
if args and args[0] == "--stats":
    emit_stats = True
    args = args[1:]

rings_path = args[0]
pruned = len(args) >= 3
threads = int(args[2]) if pruned else 1

name = ""
with open(rings_path, "r", encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("POLYGON "):
            name = line[len("POLYGON "):].strip()

print("case,n,reflex,part,seconds,area,x0,y0,x1,y1,x2,y2,x3,y3,type")

if name == "case-timeout":
    time.sleep(2.5)
    sys.exit(0)
if name == "case-heartbeat":
    time.sleep(0.35)
if name == "case-collinear":
    print(f"{name},8,,error,,collinear vertices detected,,,,,,,,,")
    sys.exit(0)
if name == "case-error":
    print(f"{name},8,,error,,unexpected solver bug,,,,,,,,,")
    sys.exit(0)

# Deterministic timings: 4 threads faster than 1 thread; scaling grows ~ n^2
n = 8
if "-n16-" in name:
    n = 16
elif "-n32-" in name:
    n = 32
base_t = 0.01 * ((n / 8.0) ** 2)
if pruned:
    t = base_t / (2.0 if threads >= 4 else 1.0)
    print(f"{name},{n},2,largest,{t:.6f},12,0,0,4,0,4,3,0,3,F")
    if emit_stats:
        print(f"{name},{n},2,stage_setup,{t*0.2:.6f},,,,,,,,,,")
        print(f"{name},{n},2,stage_a_to_e,{t*0.3:.6f},,,,,,,,,,")
        print(f"{name},{n},2,stage_f_generate,{t*0.2:.6f},,,,,,,,,,")
        print(f"{name},{n},2,stage_f_evaluate,{t*0.3:.6f},,,,,,,,,,")
        print(f"{name},{n},2,counter_f_evaluated,30.000000,,,,,,,,,,")
        print(f"{name},{n},2,counter_f_pruned,70.000000,,,,,,,,,,")
else:
    t = base_t * 1.5
    print(f"{name},{n},2,setup,{t*0.2:.6f},,,,,,,,,,")
    print(f"{name},{n},2,A,{t*0.1:.6f},8,0,0,2,0,2,4,0,4,A")
    print(f"{name},{n},2,F,{t*0.7:.6f},12,0,0,4,0,4,3,0,3,F")
    print(f"{name},{n},2,total,{t:.6f},12,0,0,4,0,4,3,0,3,F")
'''


def make_fake_binary(directory: Path) -> Path:
    script = directory / "fake_bench.py"
    script.write_text(FAKE_BENCH_SCRIPT, encoding="utf-8")
    if os.name == "nt":
        wrapper = directory / "fake_bench.cmd"
        wrapper.write_text(f'@"{sys.executable}" "{script}" %*\r\n', encoding="utf-8")
        return wrapper
    wrapper = directory / "fake_bench.sh"
    wrapper.write_text(f'#!/usr/bin/env sh\nexec "{sys.executable}" "{script}" "$@"\n', encoding="utf-8")
    wrapper.chmod(wrapper.stat().st_mode | stat.S_IXUSR)
    return wrapper


class TestProfileRunner(unittest.TestCase):
    def test_progress_bar_and_interleaving(self) -> None:
        self.assertEqual(pr.render_bar(0, 10, width=10, unicode_chars=False), "[----------]   0.0%")
        self.assertEqual(pr.render_bar(5, 10, width=10, unicode_chars=False), "[#####-----]  50.0%")
        self.assertEqual(pr.render_bar(10, 10, width=10, unicode_chars=False), "[##########] 100.0%")
        self.assertEqual(pr.interleaved_order(["full", "1", "4"], 0), ["full", "1", "4"])
        self.assertEqual(pr.interleaved_order(["full", "1", "4"], 1), ["1", "4", "full"])
        self.assertEqual(pr.interleaved_order(["full", "1", "4"], 2), ["4", "full", "1"])

    def test_power_law_fit(self) -> None:
        alpha = pr.fit_power_law_exponent([(8, 0.01), (16, 0.04), (32, 0.16)])
        self.assertIsNotNone(alpha)
        self.assertTrue(math.isclose(alpha, 2.0, rel_tol=1e-9))

    def test_solved_stats_heartbeats_and_scaling(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            rings = root / "scaling.txt"
            def reg_ring(nv: int) -> str:
                pts = []
                for k in range(nv):
                    a = 2.0 * math.pi * k / nv
                    pts.append(f"{round(10.0 * math.cos(a), 6)} {round(10.0 * math.sin(a), 6)}")
                return " ".join(pts)
            rings.write_text(
                f"POLYGON star-n8-s0\nRING {reg_ring(8)}\n"
                f"POLYGON star-n16-s0\nRING {reg_ring(16)}\n"
                f"POLYGON star-n32-s0\nRING {reg_ring(32)}\n"
                f"POLYGON case-heartbeat\nRING {reg_ring(8)}\n",
                encoding="utf-8",
            )
            out_dir = root / "out"
            summary_md = root / "step_summary.md"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(rings),
                    str(out_dir),
                    "--workload-name", "unit-scaling",
                    "--solver-rev", "abc1234",
                    "--ray-rev", "def5678",
                    "--build", "Release test",
                    "--modes", "full", "1", "4",
                    "--repeats", "3",
                    "--timeout", "10",
                    "--progress", "line",
                    "--heartbeat", "0.15",
                    "--summary-file", str(summary_md),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            # Progress bar lines and heartbeat emitted
            self.assertIn("100.0%", proc.stdout)
            self.assertIn("running case-heartbeat", proc.stdout)
            self.assertIn("F=30/100 70% pruned", proc.stdout)

            # Check progress.json
            prog = json.loads((out_dir / "progress.json").read_text(encoding="utf-8"))
            self.assertEqual(prog["completed"], 36)
            self.assertEqual(prog["total"], 36)
            self.assertEqual(prog["counts"]["solved"], 36)
            self.assertFalse(prog["running"])

            # Check summary.csv stages, counters, and speedup
            with (out_dir / "summary.csv").open(encoding="utf-8") as fh:
                srows = list(csv.DictReader(fh))
            row_4t = [r for r in srows if r["case"] == "star-n8-s0" and r["mode"] == "4"][0]
            self.assertEqual(row_4t["f_evaluated"], "30")
            self.assertEqual(row_4t["f_pruned"], "70")
            self.assertEqual(row_4t["f_pruned_pct"], "70.00")
            self.assertAlmostEqual(float(row_4t["speedup_vs_1t"]), 2.0, places=2)
            self.assertTrue(float(row_4t["setup_median_s"]) > 0)

            # Check per_type_summary.csv, cohort_summary.csv, scaling_summary.csv, report.md
            self.assertTrue((out_dir / "per_type_summary.csv").is_file())
            self.assertTrue((out_dir / "cohort_summary.csv").is_file())
            self.assertTrue((out_dir / "scaling_summary.csv").is_file())
            self.assertIn("unit-scaling", summary_md.read_text(encoding="utf-8"))

            with (out_dir / "scaling_summary.csv").open(encoding="utf-8") as fh:
                sc_rows = list(csv.DictReader(fh))
            star_1t = [r for r in sc_rows if r["family"] == "star" and r["mode"] == "1"]
            self.assertTrue(len(star_1t) >= 2)
            self.assertAlmostEqual(float(star_1t[0]["fitted_exponent"]), 2.0, places=1)

    def test_scope_rejection_error_timeout_and_partial_preservation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            manifest = root / "corpus.json"
            manifest.write_text(
                json.dumps(
                    {
                        "cases": [
                            {
                                "id": "case-ok",
                                "cohort": "office",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            },
                            {
                                "id": "case-collinear",
                                "cohort": "office",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 1},
                            },
                            {
                                "id": "case-timeout",
                                "cohort": "stress",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            },
                            {
                                "id": "case-error",
                                "cohort": "stress",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            out_dir = root / "out"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(manifest),
                    str(out_dir),
                    "--workload-name", "outcomes-test",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--timeout", "0.4",
                    "--progress", "line",
                    "--heartbeat", "0",
                ],
                capture_output=True,
                text=True,
            )
            # Nonzero exit because timeout and error occurred, while all artifacts are preserved
            self.assertEqual(proc.returncode, 1)
            with (out_dir / "summary.csv").open(encoding="utf-8") as fh:
                by_id = {r["case"]: r for r in csv.DictReader(fh)}
            self.assertEqual(by_id["case-ok"]["solved"], "1")
            self.assertEqual(by_id["case-collinear"]["scope_rejection"], "1")
            self.assertEqual(by_id["case-timeout"]["timeout"], "1")
            self.assertEqual(by_id["case-error"]["error"], "1")

            # Cohort separation: office vs stress
            with (out_dir / "cohort_summary.csv").open(encoding="utf-8") as fh:
                cohorts = {r["cohort"]: r for r in csv.DictReader(fh)}
            self.assertIn("office", cohorts)
            self.assertIn("stress", cohorts)
            self.assertEqual(cohorts["office"]["solved_cases"], "1")
            self.assertEqual(cohorts["office"]["scope_rejection_cases"], "1")
            self.assertEqual(cohorts["stress"]["timeout_cases"], "1")
            self.assertEqual(cohorts["stress"]["error_cases"], "1")


if __name__ == "__main__":
    unittest.main()
