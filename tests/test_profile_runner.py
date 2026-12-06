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
check_mode = False
emit_stats = False
if args and args[0] == "--check":
    check_mode = True
    args = args[1:]
elif args and args[0] == "--stats":
    emit_stats = True
    args = args[1:]

rings_path = args[0]
pruned = (not check_mode) and len(args) >= 3
threads = int(args[2]) if pruned else 1

name = ""
with open(rings_path, "r", encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("POLYGON "):
            name = line[len("POLYGON "):].strip()

if check_mode:
    # Exact native 32-column choi_benchmark --check CSV schema (tests/choi_benchmark.cpp)
    print(
        "case,n,reflex,part,opt_index,opt_count,seconds_full,seconds_pruned,"
        "exact_agree,exact_oracle,exact_valid,"
        "area,x0,y0,x1,y1,x2,y2,x3,y3,type,"
        "pruned_area,px0,py0,px1,py1,px2,py2,px3,py3,pruned_type,message"
    )
    if name == "case-timeout":
        time.sleep(2.5)
        sys.exit(0)
    if name == "case-straight":
        print(f"{name},5,,error" + ("," * 28) + "prs: degenerate input: vertex 1 is collinear with its neighbours")
        sys.exit(0)
    if name == "case-collinear-err":
        print(f"{name},8,,error" + ("," * 28) + "GeneralPositionError: vertices 1 2 5 are collinear")
        sys.exit(0)
    if name == "case-empty-err":
        print(f"{name},8,,error" + ("," * 28))
        sys.exit(0)
    if name == "case-exit2-collinear":
        print(f"{name},8,,error" + ("," * 28) + "choi: vertices 0  3 and 5 are collinear")
        sys.exit(2)
    if name == "case-two-err":
        print(f"{name},8,,error" + ("," * 28) + "choi: vertices 0  3 and 5 are collinear")
        print(f"{name},8,,error" + ("," * 28) + "choi: second error")
        sys.exit(0)
    print(
        f"{name},4,0,check,0,1,0.010000,0.005000,true,n/a,true,"
        "12,0,0,4,0,4,3,0,3,F,"
        "12,0,0,4,0,4,3,0,3,F,"
    )
    sys.exit(0)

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
                    "--scope-policy", "general-position",  # the pre-#98 rule (#128)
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

            # The bounded release gallery can take a timeout as a result. Errors still fail.
            for case, expected in (("case-timeout", 0), ("case-error", 1)):
                bounded_dir = root / ("bounded-" + case)
                command = list(proc.args)
                command[command.index(str(out_dir))] = str(bounded_dir)
                bounded = subprocess.run(
                    [*command, "--allow-timeouts", "--case", case], capture_output=True, text=True
                )
                self.assertEqual(bounded.returncode, expected, bounded.stderr)
                rows = (bounded_dir / "repeats.jsonl").read_text(encoding="utf-8").splitlines()
                self.assertEqual(json.loads(rows[0])["status"], case.split("-", 1)[1])

    def test_scope_policy_classification(self) -> None:
        # #128: a valid polygon with a non-consecutive collinear triple, recorded as out of
        # scope by a pre-#98 manifest (in_scope_expected False).
        collinear = {"id": "office-collinear", "vertices": [[0, 0], [6, 0], [6, 4], [4, 4], [4, 2], [2, 2], [2, 6], [0, 6]],
                     "properties": {"collinear_triples": 1, "straight_vertices": 0, "in_scope_expected": False}}
        straight = {"id": "office-straight", "vertices": [[0, 0], [2, 0], [4, 0], [4, 3], [0, 3]],
                    "properties": {"collinear_triples": 1, "straight_vertices": 1, "in_scope_expected": False}}
        rejected = {"id": "reject-bowtie", "scope": "rejected", "properties": {"collinear_triples": 0}}
        diag = {"id": "diag", "expected_diagnostic": "self-intersect", "properties": {}}
        gp_msg = "GeneralPositionError: vertices 1, 2, 5 are collinear"
        # Current policy: the collinear polygon must be solved; an error for it is a regression.
        self.assertTrue(pr.expected_in_scope(collinear, "current"))
        self.assertFalse(pr.expected_in_scope(straight, "current"))
        self.assertFalse(pr.expected_in_scope(rejected, "current"))
        self.assertFalse(pr.expected_in_scope(diag, "current"))
        for c in (collinear, straight, rejected, diag):
            c.update(scope_policy="current", in_scope=pr.expected_in_scope(c, "current"))
        self.assertFalse(pr.is_expected_rejection(collinear, gp_msg))
        # Genuine rejections stay expected rejections.
        self.assertTrue(pr.is_expected_rejection(straight, "vertex 1 is collinear with its neighbours"))
        self.assertTrue(pr.is_expected_rejection(diag, "polygon self-intersects at edge 2"))
        self.assertFalse(pr.is_expected_rejection(diag, "vertices are collinear"))
        self.assertFalse(pr.is_expected_rejection(straight, ""))
        # The historical policy reproduces the archived counts.
        self.assertFalse(pr.expected_in_scope(collinear, "general-position"))
        collinear.update(scope_policy="general-position", in_scope=False)
        self.assertTrue(pr.is_expected_rejection(collinear, gp_msg))
        with self.assertRaises(ValueError):
            pr.expected_in_scope(collinear, "bogus")

    def test_current_policy_counts_and_flags_collinear_regression(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            manifest = root / "corpus.json"
            sq = [[0, 0], [4, 0], [4, 3], [0, 3]]
            manifest.write_text(json.dumps({"schema": "realistic-corpus-v1", "cases": [
                {"id": "case-ok", "cohort": "office", "vertices": sq,
                 "properties": {"collinear_triples": 0, "straight_vertices": 0, "in_scope_expected": True}},
                # The fake binary answers this id with a collinear error, as v0.1.0 did.
                {"id": "case-collinear", "cohort": "office", "vertices": sq,
                 "properties": {"collinear_triples": 1, "straight_vertices": 0, "in_scope_expected": False}},
            ]}), encoding="utf-8")
            results = {}
            for policy in ("current", "general-position"):
                out_dir = root / policy
                proc = subprocess.run(
                    [sys.executable, str(ROOT / "tools" / "profile_runner.py"), str(fake_bin), str(manifest), str(out_dir),
                     "--workload-name", f"scope-{policy}", "--scope-policy", policy,
                     "--solver-rev", "abc", "--ray-rev", "def", "--build", "Release",
                     "--modes", "1", "--repeats", "1", "--timeout", "10", "--progress", "none", "--heartbeat", "0"],
                    capture_output=True, text=True,
                )
                with (out_dir / "summary.csv").open(encoding="utf-8") as fh:
                    by_id = {r["case"]: r for r in csv.DictReader(fh)}
                run = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
                results[policy] = (proc.returncode, by_id["case-collinear"], run)
            rc, row, run = results["current"]
            self.assertEqual(rc, 1)  # the collinear error is a failure now
            self.assertEqual(row["error"], "1")
            self.assertEqual(row["scope_rejection"], "0")
            self.assertEqual(run["scope_policy"], "current")
            self.assertEqual(run["in_scope_cases"], 2)
            rc, row, run = results["general-position"]
            self.assertEqual(rc, 0)
            self.assertEqual(row["scope_rejection"], "1")
            self.assertEqual(run["in_scope_cases"], 1)

            # Check-only mode must also flag unexpected rejection under current and accept it under general-position.
            manifest_chk = root / "corpus_chk.json"
            manifest_chk.write_text(json.dumps({"schema": "realistic-corpus-v1", "cases": [
                {"id": "case-collinear-err", "cohort": "office", "vertices": sq,
                 "properties": {"collinear_triples": 1, "straight_vertices": 0, "in_scope_expected": False}},
            ]}), encoding="utf-8")
            for policy, want_rc, want_status in (("current", 1, "error"), ("general-position", 0, "scope_rejection")):
                out_csv = root / f"check-{policy}.csv"
                proc = subprocess.run(
                    [sys.executable, str(ROOT / "tools" / "profile_runner.py"), str(fake_bin), str(manifest_chk),
                     str(root / f"chk-{policy}"), "--check-only", "--check-output", str(out_csv),
                     "--scope-policy", policy, "--solver-rev", "abc", "--ray-rev", "def", "--build", "Release",
                     "--timeout", "10", "--progress", "none", "--heartbeat", "0"],
                    capture_output=True, text=True,
                )
                self.assertEqual(proc.returncode, want_rc, proc.stderr + proc.stdout)
                with out_csv.open(encoding="utf-8") as fh:
                    rows = list(csv.DictReader(fh))
                self.assertEqual(len(rows), 1)
                self.assertEqual(rows[0]["status"], want_status)

    def test_unexpected_acceptance_of_out_of_scope_case_fails_in_timing_and_check_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            straight_ring = [[0, 0], [2, 0], [4, 0], [4, 3], [0, 3]]
            collinear_ring = [[0, 0], [6, 0], [6, 4], [4, 4], [4, 2], [2, 2], [2, 6], [0, 6]]
            cases_by_policy = [
                (
                    "current",
                    {"id": "case-straight-accepted", "cohort": "office", "vertices": straight_ring,
                     "properties": {"collinear_triples": 1, "straight_vertices": 1, "in_scope_expected": False}},
                ),
                (
                    "general-position",
                    {"id": "case-collinear-accepted", "cohort": "office", "vertices": collinear_ring,
                     "properties": {"collinear_triples": 1, "straight_vertices": 0, "in_scope_expected": False}},
                ),
            ]
            for policy, case in cases_by_policy:
                with self.subTest(policy=policy, case=case["id"]):
                    manifest = root / f"unexpected-accept-{policy}.json"
                    manifest.write_text(json.dumps({"schema": "realistic-corpus-v1", "cases": [case]}), encoding="utf-8")

                    # Timing mode: fake solver succeeds on this id, which must fail as an error (not solved).
                    out_dir = root / f"timing-{policy}"
                    proc = subprocess.run(
                        [sys.executable, str(ROOT / "tools" / "profile_runner.py"), str(fake_bin), str(manifest),
                         str(out_dir), "--workload-name", f"unexpected-accept-{policy}", "--scope-policy", policy,
                         "--solver-rev", "abc", "--ray-rev", "def", "--build", "Release",
                         "--modes", "1", "--repeats", "1", "--timeout", "10", "--progress", "none", "--heartbeat", "0"],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(proc.returncode, 1, proc.stderr + proc.stdout)
                    run = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
                    self.assertEqual(run["in_scope_cases"], 0)
                    with (out_dir / "summary.csv").open(encoding="utf-8") as fh:
                        srows = list(csv.DictReader(fh))
                    self.assertEqual(len(srows), 1)
                    self.assertEqual(srows[0]["solved"], "0")
                    self.assertEqual(srows[0]["scope_rejection"], "0")
                    self.assertEqual(srows[0]["error"], "1")
                    rep = json.loads((out_dir / "repeats.jsonl").read_text(encoding="utf-8").splitlines()[0])
                    self.assertEqual(rep["status"], "error")
                    self.assertIn("unexpected acceptance", " ".join(rep.get("diagnostics") or []))

                    # Check-only mode: fake solver returns check rows, which must fail as mismatch.
                    out_csv = root / f"check-accept-{policy}.csv"
                    proc_chk = subprocess.run(
                        [sys.executable, str(ROOT / "tools" / "profile_runner.py"), str(fake_bin), str(manifest),
                         str(root / f"check-dir-{policy}"), "--check-only", "--check-output", str(out_csv),
                         "--scope-policy", policy, "--solver-rev", "abc", "--ray-rev", "def", "--build", "Release",
                         "--timeout", "10", "--progress", "none", "--heartbeat", "0"],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(proc_chk.returncode, 1, proc_chk.stderr + proc_chk.stdout)
                    with out_csv.open(encoding="utf-8") as fh:
                        crows = list(csv.DictReader(fh))
                    self.assertEqual(len(crows), 1)
                    self.assertEqual(crows[0]["status"], "mismatch")
                    self.assertIn("unexpected acceptance", crows[0]["diagnostic"])

    def test_generated_general_smoke_manifest_respects_both_scope_policies(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            corpus_dir = root / "general-smoke"
            proc = subprocess.run(
                [sys.executable, str(ROOT / "tools" / "general_corpus.py"), "rings",
                 "--tier", "smoke", "--output", str(corpus_dir)],
                capture_output=True, text=True, check=True,
            )
            self.assertEqual(proc.returncode, 0)
            manifest = corpus_dir / "general_manifest.json"
            cur_cases, _, cur_meta = pr.load_cases(manifest, tier="smoke", scope_policy="current")
            gp_cases, _, gp_meta = pr.load_cases(manifest, tier="smoke", scope_policy="general-position")

            cur_by_id = {c["id"]: c for c in cur_cases}
            gp_by_id = {c["id"]: c for c in gp_cases}
            self.assertIn("g1-collinear", cur_by_id)
            self.assertGreater(cur_by_id["g1-collinear"]["properties"]["collinear_triples"], 0)
            self.assertTrue(cur_by_id["g1-collinear"]["properties"]["in_scope"])
            # Under current policy g1-collinear is in scope; under historical general-position it is out of scope.
            self.assertTrue(cur_by_id["g1-collinear"]["in_scope"])
            self.assertFalse(gp_by_id["g1-collinear"]["in_scope"])
            self.assertEqual(gp_meta["in_scope_cases"], cur_meta["in_scope_cases"] - 1)
            self.assertFalse(pr.is_expected_rejection(cur_by_id["g1-collinear"], "GeneralPositionError: vertices are collinear"))
            self.assertTrue(pr.is_expected_rejection(gp_by_id["g1-collinear"], "GeneralPositionError: vertices are collinear"))

    def test_projectmir_reference_match_and_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            corpus = root / "corpus.json"
            corpus.write_text(
                json.dumps(
                    {
                        "schema": "realistic-corpus-v1",
                        "projectmir_revision": "deadbeef" * 5,
                        "cases": [
                            {
                                "id": f"case-{i}",
                                "cohort": "office",
                                "tier": "core",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0, "in_scope_expected": True},
                            }
                            for i in range(12)
                        ],
                    }
                ),
                encoding="utf-8",
            )
            refs = root / "projectmir_reference.jsonl"
            # Matching reference for case-0 (fake binary returns area 12)
            refs.write_text(
                json.dumps({"case": "case-0", "method": "E", "status": "solved", "area": 12.0, "rectangle_type": "F"}) + "\n",
                encoding="utf-8",
            )
            out_ok = root / "out_ok"
            proc_ok = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(out_ok),
                    "--workload-name", "dissertation-smoke",
                    "--expect-profile", "smoke",
                    "--require-projectmir",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--timeout", "5",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr + proc_ok.stdout)
            with (out_ok / "projectmir_comparison.csv").open(encoding="utf-8") as fh:
                crows = list(csv.DictReader(fh))
            self.assertEqual(len(crows), 1)
            self.assertEqual(crows[0]["area_match"], "yes")
            self.assertIn("1 matched", (out_ok / "report.md").read_text(encoding="utf-8"))

            # Now write a disagreeing ProjectMIR area -> must fail nonzero and mark NO
            refs.write_text(
                json.dumps({"case": "case-0", "method": "E", "status": "solved", "area": 99.0, "rectangle_type": "F"}) + "\n",
                encoding="utf-8",
            )
            out_bad = root / "out_bad"
            proc_bad = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(out_bad),
                    "--workload-name", "dissertation-smoke",
                    "--expect-profile", "smoke",
                    "--require-projectmir",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--timeout", "5",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_bad.returncode, 1)
            with (out_bad / "projectmir_comparison.csv").open(encoding="utf-8") as fh:
                crows = list(csv.DictReader(fh))
            self.assertEqual(crows[0]["area_match"], "NO")

    def test_dissertation_profile_validation_rejects_new_only_and_wrong_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            # --new-only bundle has projectmir_revision = null -> rejected by --require-projectmir
            corpus = root / "corpus.json"
            corpus.write_text(
                json.dumps(
                    {
                        "schema": "realistic-corpus-v1",
                        "projectmir_revision": None,
                        "cases": [
                            {
                                "id": "case-0",
                                "cohort": "office",
                                "tier": "core",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(root / "out"),
                    "--require-projectmir",
                    "--expect-profile", "smoke",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("projectmir_revision=null", proc.stderr)

            # With non-null projectmir_revision + reference but wrong case count for smoke (1 != 12)
            corpus.write_text(
                json.dumps(
                    {
                        "schema": "realistic-corpus-v1",
                        "projectmir_revision": "deadbeef" * 5,
                        "cases": [
                            {
                                "id": "case-0",
                                "cohort": "office",
                                "tier": "core",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            (root / "projectmir_reference.jsonl").write_text(
                json.dumps({"case": "case-0", "method": "E", "status": "solved", "area": 12.0}) + "\n",
                encoding="utf-8",
            )
            proc2 = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(root / "out2"),
                    "--require-projectmir",
                    "--expect-profile", "smoke",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc2.returncode, 0)
            self.assertIn("expected 12 cases, found 1", proc2.stderr)

    def test_check_timeout_preserves_status_while_collecting_timings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            corpus = root / "corpus.json"
            corpus.write_text(
                json.dumps(
                    {
                        "cases": [
                            {
                                "id": "case-ok",
                                "cohort": "general",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            },
                            {
                                "id": "case-timeout",
                                "cohort": "general",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0},
                            },
                        ]
                    }
                ),
                encoding="utf-8",
            )
            check_csv = root / "check-results.csv"
            # Step 4 (--check-only): one case times out -> exits 1 but flushes both rows
            p_chk = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(root / "out"),
                    "--check-only",
                    "--check-output", str(check_csv),
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--timeout", "0.4",
                    "--progress", "none",
                    "--heartbeat", "0",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_chk.returncode, 1)
            self.assertTrue(check_csv.is_file())

            # Step 5 (timing): continues despite check failure, collects timings for passing case-ok,
            # and prominently retains the failed/incomplete verification status in run.json & report.md.
            out_dir = root / "out"
            p_run = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(out_dir),
                    "--overwrite",
                    "--workload-name", "stress-check-timeout",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--timeout", "0.4",
                    "--check-exit-code", str(p_chk.returncode),
                    "--check-results-csv", str(check_csv),
                    "--progress", "none",
                    "--heartbeat", "0",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_run.returncode, 1)
            with (out_dir / "summary.csv").open(encoding="utf-8") as fh:
                by_id = {r["case"]: r for r in csv.DictReader(fh)}
            # Unrelated passing case still got full timing results!
            self.assertEqual(by_id["case-ok"]["solved"], "1")
            self.assertTrue(float(by_id["case-ok"]["median_s"]) > 0)
            self.assertEqual(by_id["case-timeout"]["timeout"], "1")
            # Verification failure/incomplete status is retained in run.json and report.md
            run_meta = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
            self.assertEqual(run_meta["verification"]["exit_code"], 1)
            report_text = (out_dir / "report.md").read_text(encoding="utf-8")
            self.assertIn("FAILED / INCOMPLETE", report_text)
            self.assertIn("case-timeout", report_text)

    def test_dissertation_stress_tier_permits_zero_reference_intersection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            # Full corpus with 4 stress cases + core cases, and references covering only core cases
            corpus = root / "corpus.json"
            corpus.write_text(
                json.dumps(
                    {
                        "schema": "realistic-corpus-v1",
                        "projectmir_revision": "deadbeef" * 5,
                        "cases": [
                            {
                                "id": f"core-{i}",
                                "cohort": "office",
                                "tier": "core",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0, "in_scope_expected": True},
                            }
                            for i in range(2)
                        ]
                        + [
                            {
                                "id": f"stress-{i}",
                                "cohort": "stress",
                                "tier": "stress",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0, "in_scope_expected": True},
                            }
                            for i in range(4)
                        ],
                    }
                ),
                encoding="utf-8",
            )
            # ProjectMIR reference JSONL covers ONLY core cases (zero intersection with stress tier)
            (root / "projectmir_reference.jsonl").write_text(
                json.dumps({"case": "core-0", "method": "E", "status": "solved", "area": 12.0, "rectangle_type": "F"}) + "\n",
                encoding="utf-8",
            )
            out_dir = root / "out_stress"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(fake_bin),
                    str(corpus),
                    str(out_dir),
                    "--workload-name", "dissertation-stress",
                    "--tier", "stress",
                    "--expect-profile", "stress",
                    "--require-projectmir",
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--modes", "1",
                    "--repeats", "1",
                    "--timeout", "5",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            run_meta = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
            self.assertEqual(run_meta["case_count"], 4)
            self.assertEqual(run_meta["reference_cases"], 0)
            self.assertEqual(run_meta["reference_file_cases"], 1)
            report = (out_dir / "report.md").read_text(encoding="utf-8")
            self.assertIn("0 cases in the selected profile", report)

    def test_check_only_native_schema_accepted_and_scope_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Prefer real choi_benchmark binary if built alongside the repo; otherwise use native-schema stub
            env_bin = os.environ.get("CHOI_BENCHMARK_BIN")
            candidates = [
                Path(env_bin) if env_bin else None,
                ROOT / "build" / ("choi_benchmark.exe" if os.name == "nt" else "choi_benchmark"),
            ]
            real_bin = next((p for p in candidates if p is not None and p.is_file()), None)
            bench_bin = real_bin if real_bin is not None else make_fake_binary(root)

            corpus = root / "corpus.json"
            corpus.write_text(
                json.dumps(
                    {
                        "schema": "realistic-corpus-v1",
                        "projectmir_revision": None,
                        "cases": [
                            {
                                "id": "rect-4x3",
                                "cohort": "control",
                                "tier": "core",
                                "vertices": [[0, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 0, "in_scope_expected": True},
                            },
                            {
                                "id": "case-collinear",
                                "cohort": "office",
                                "tier": "core",
                                "vertices": [[0, 0], [6, 0], [6, 4], [4, 4], [4, 2], [2, 2], [2, 6], [0, 6]],
                                "properties": {"collinear_triples": 1, "in_scope_expected": True},
                            },
                            {
                                "id": "case-straight",
                                "cohort": "office",
                                "tier": "core",
                                "expected_error": "collinear with its neighbours",
                                "vertices": [[0, 0], [2, 0], [4, 0], [4, 3], [0, 3]],
                                "properties": {"collinear_triples": 1, "straight_vertices": 1, "in_scope_expected": False},
                            },
                        ],
                    }
                ),
                encoding="utf-8",
            )
            refs = root / "projectmir_reference.jsonl"
            refs.write_text(
                json.dumps({"case": "rect-4x3", "method": "E", "status": "solved", "area": 12.0, "rectangle_type": "F"}) + "\n",
                encoding="utf-8",
            )
            check_csv = root / "check-native.csv"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "tools" / "profile_runner.py"),
                    str(bench_bin),
                    str(corpus),
                    str(root / "out"),
                    "--check-only",
                    "--check-output", str(check_csv),
                    "--solver-rev", "abc",
                    "--ray-rev", "def",
                    "--build", "Release",
                    "--timeout", "30",
                    "--progress", "none",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            with check_csv.open(encoding="utf-8") as fh:
                by_id = {r["case"]: r for r in csv.DictReader(fh)}
            self.assertEqual(by_id["rect-4x3"]["status"], "ok")
            self.assertEqual(by_id["rect-4x3"]["exact_agree"], "true")
            self.assertEqual(by_id["rect-4x3"]["exact_valid"], "true")
            self.assertEqual(by_id["rect-4x3"]["ref_match"], "yes")
            self.assertEqual(by_id["case-collinear"]["status"], "ok")
            self.assertEqual(by_id["case-collinear"]["exact_agree"], "true")
            self.assertEqual(by_id["case-collinear"]["exact_valid"], "true")
            self.assertEqual(by_id["case-straight"]["status"], "scope_rejection")
            self.assertIn("collinear", by_id["case-straight"]["diagnostic"].lower())

    def test_check_only_rejects_empty_error_message_and_nonzero_exit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_bin = make_fake_binary(root)
            for cid in ("case-empty-err", "case-exit2-collinear", "case-two-err"):
                corpus = root / f"{cid}.json"
                corpus.write_text(
                    json.dumps(
                        {
                            "cases": [
                                {
                                    "id": cid,
                                    "cohort": "office",
                                    "tier": "core",
                                    "vertices": [[0, 0], [6, 0], [6, 4], [4, 4], [4, 2], [2, 2], [2, 6], [0, 6]],
                                    "properties": {"collinear_triples": 1, "in_scope_expected": False},
                                }
                            ]
                        }
                    ),
                    encoding="utf-8",
                )
                out_csv = root / f"{cid}.csv"
                proc = subprocess.run(
                    [
                        sys.executable,
                        str(ROOT / "tools" / "profile_runner.py"),
                        str(fake_bin),
                        str(corpus),
                        str(root / "out"),
                        "--check-only",
                        "--check-output", str(out_csv),
                        "--solver-rev", "abc",
                        "--ray-rev", "def",
                        "--build", "Release",
                        "--timeout", "5",
                        "--progress", "none",
                    ],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(proc.returncode, 1, f"{cid}: expected failure exit code 1, got {proc.returncode}")
                with out_csv.open(encoding="utf-8") as fh:
                    rows = list(csv.DictReader(fh))
                self.assertEqual(len(rows), 1)
                self.assertEqual(rows[0]["status"], "error", f"{cid}: expected error, got {rows[0]['status']}")

    def test_workflow_boolean_inputs_and_triggers(self) -> None:
        wf = (ROOT / ".github" / "workflows" / "profile.yml").read_text(encoding="utf-8")
        self.assertIn("INPUT_RUN_CHECKS: ${{ inputs.run_checks }}", wf)
        self.assertIn("INPUT_INCLUDE_ASM: ${{ inputs.include_assembly_counters }}", wf)
        self.assertNotIn("inputs.run_checks ||", wf)
        self.assertNotIn("inputs.include_assembly_counters ||", wf)
        self.assertIn("scope_policy:", wf)
        self.assertIn("SCOPE_POLICY: ${{ inputs.scope_policy || 'current' }}", wf)
        self.assertIn("- general-position", wf)
        self.assertGreaterEqual(wf.count('--scope-policy "$SCOPE_POLICY"'), 3)
        self.assertIn("workflow_dispatch:", wf)
        self.assertIn("workflow_call:", wf)
        self.assertIn("release:", wf)
        self.assertNotIn("pull_request:", wf)
        # Ensure release.yml explicitly invokes profile.yml's public smoke baseline after publish
        rel = (ROOT / ".github" / "workflows" / "release.yml").read_text(encoding="utf-8")
        self.assertIn("profile-release-smoke:", rel)
        self.assertIn("needs: [prepare, publish-github-release]", rel)
        self.assertIn("uses: ./.github/workflows/profile.yml", rel)
        self.assertIn("workload: general-smoke", rel)


if __name__ == "__main__":
    unittest.main()
