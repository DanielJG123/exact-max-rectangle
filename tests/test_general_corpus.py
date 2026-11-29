"""Unit tests for tools/general_corpus.py (issue #86 / PR #91 review fixes)."""
import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import general_corpus as gc  # noqa: E402


class GeometryChecksTest(unittest.TestCase):
    def test_u_notch_rejects_outside_and_bridging_boxes(self):
        u_poly = [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)]
        # Entirely in the notch (2 crossings -> even parity -> outside).
        notch_box = [(2.5, 3.0), (3.5, 3.0), (3.5, 4.0), (2.5, 4.0)]
        self.assertFalse(gc.containment_ok(u_poly, notch_box))
        # Touching the notch walls, interior still outside.
        wall_box = [(2.0, 3.0), (4.0, 3.0), (4.0, 4.0), (2.0, 4.0)]
        self.assertFalse(gc.containment_ok(u_poly, wall_box))
        # Bridging across the notch (corners inside wings, sides cross notch walls).
        bridge_box = [(1.0, 3.0), (5.0, 3.0), (5.0, 4.0), (1.0, 4.0)]
        self.assertFalse(gc.containment_ok(u_poly, bridge_box))
        # Valid boxes inside the U.
        self.assertTrue(gc.containment_ok(u_poly, [(0.0, 0.0), (2.0, 0.0), (2.0, 6.0), (0.0, 6.0)]))
        self.assertTrue(gc.containment_ok(u_poly, [(0.0, 0.0), (6.0, 0.0), (6.0, 2.0), (0.0, 2.0)]))

    def test_segments_meet_zero_width_overlap_and_scales(self):
        # Horizontal crossing vertical: zero-width x-overlap and y-overlap.
        self.assertTrue(gc.segments_meet_f((1, 3), (3, 3), (2, 2), (2, 6)))
        # Scale invariance at 1e-9 and 1e9.
        for s in (1e-9, 1e9):
            self.assertTrue(gc.segments_meet_f((1 * s, 3 * s), (3 * s, 3 * s),
                                               (2 * s, 2 * s), (2 * s, 6 * s)))
        # Touching at endpoint is not a proper crossing.
        self.assertFalse(gc.segments_meet_f((0, 0), (2, 0), (2, 0), (2, 2)))

    def test_positive_area_rectangle_validation(self):
        rect = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]
        self.assertTrue(gc.is_positive_rectangle(rect))
        self.assertTrue(gc.containment_ok(rect, rect))
        # Collapsed, zero-area, bowtie, parallelogram, trapezoid must fail.
        for bad in (
            [(0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)],
            [(0.0, 0.0), (4.0, 0.0), (4.0, 0.0), (0.0, 0.0)],
            [(0.0, 0.0), (4.0, 0.0), (0.0, 3.0), (4.0, 3.0)],
            [(0.0, 0.0), (2.0, 0.0), (3.0, 1.0), (1.0, 1.0)],
            [(0.0, 0.0), (4.0, 0.0), (3.0, 2.0), (1.0, 2.0)],
        ):
            self.assertFalse(gc.is_positive_rectangle(bad))
            self.assertFalse(gc.containment_ok(rect, bad))

    def test_tiny_and_huge_scales(self):
        for s in (1e-9, 1e9):
            poly = [(0.0, 0.0), (4 * s, 0.0), (4 * s, 3 * s), (0.0, 3 * s)]
            self.assertTrue(gc.containment_ok(poly, poly))
            outside = [(5 * s, 0.0), (6 * s, 0.0), (6 * s, 1 * s), (5 * s, 1 * s)]
            self.assertFalse(gc.containment_ok(poly, outside))
            collapsed = [(0.0, 0.0)] * 4
            self.assertFalse(gc.containment_ok(poly, collapsed))


class ToleranceAndOracleTest(unittest.TestCase):
    def test_close_has_no_absolute_floor(self):
        self.assertFalse(gc.close(1e-18, 1.2e-17))
        self.assertTrue(gc.close(1.2e-17, 1.2e-17 * (1.0 + 1e-10)))
        self.assertFalse(gc.close(float("inf"), float("inf")))

    def test_cyclic_match_rejects_collapsed_tiny_corners(self):
        tiny = [(0.0, 0.0), (4e-9, 0.0), (4e-9, 3e-9), (0.0, 3e-9)]
        collapsed = [(0.0, 0.0)] * 4
        self.assertFalse(gc.cyclic_match(collapsed, tiny, tol=1e-6))
        self.assertTrue(gc.cyclic_match(tiny[2:] + tiny[:2], tiny, tol=1e-6))

    def test_oblique_oracle_is_exact_integer_similarity(self):
        smoke = {c["id"]: c for c in gc.fixtures()}
        oblique = smoke["g1-oblique-L"]
        self.assertEqual(oblique["oracle"]["area"], Fraction(250))
        for x, y in oblique["vertices"]:
            self.assertEqual(x, float(int(x)))
            self.assertEqual(y, float(int(y)))
        for tie in oblique["oracle"]["ties"]:
            for x, y in tie:
                self.assertIsInstance(x, int)
                self.assertIsInstance(y, int)


class ManifestAndCheckTest(unittest.TestCase):
    def test_smoke_manifest_preserves_expected_errors_and_oracle_count(self):
        accepted, manifest, _ = gc.assemble_cases(gc.fixtures(), "smoke")
        self.assertEqual(len(accepted), 8)
        self.assertEqual(len(manifest["cases"]), 11)
        numeric_oracles = [c for c in manifest["cases"]
                           if c["oracle"] and c["oracle"].get("area") is not None]
        self.assertEqual(len(numeric_oracles), 6)
        rejected = [c for c in manifest["cases"] if c["scope"] == "rejected"]
        self.assertEqual(len(rejected), 3)
        for case in rejected:
            self.assertTrue(case.get("expected_error", "").strip(), case["id"])

    def test_assembly_fails_on_invalid_accepted_or_missing_expected_error(self):
        bad_accepted = [{
            "id": "bad-bowtie", "family": "axis", "tier": "smoke", "scope": "accepted",
            "vertices": [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0], [4.0, 3.0]],
            "oracle": None, "provenance": "test", "seed": None,
        }]
        with self.assertRaises(ValueError):
            gc.assemble_cases(bad_accepted, "smoke")

        bad_rejected = [{
            "id": "reject-no-msg", "family": "reject", "tier": "smoke", "scope": "rejected",
            "vertices": [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0], [4.0, 3.0]],
            "oracle": None, "provenance": "test", "seed": None,
        }]
        with self.assertRaises(ValueError):
            gc.assemble_cases(bad_rejected, "smoke")

    def test_check_fails_on_empty_tier_and_separates_tier_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = gc.main(["rings", "--tier", "smoke", "--output", str(outdir)])
            self.assertEqual(rc, 0)
            # Running stress check on a smoke-only manifest must fail nonzero.
            err_buf = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(err_buf):
                rc = gc.main(["check", "dummy-bin", str(outdir), "--tier", "stress"])
            self.assertNotEqual(rc, 0)
            self.assertIn("no cases matching tier", err_buf.getvalue())

            # Missing expected_error in a hand-edited manifest must fail check even if solver errors.
            manifest_path = outdir / "general_manifest.json"
            manifest = json.loads(manifest_path.read_text())
            rejected_only = [c for c in manifest["cases"] if c["id"] == "reject-g1-bowtie"]
            rejected_only[0].pop("expected_error", None)
            manifest["cases"] = rejected_only
            manifest_path.write_text(json.dumps(manifest))

            # Stub binary that emits a valid error row for any --check call.
            stub = outdir / "stub_check.py"
            stub.write_text(
                "import sys\n"
                "print('case,n,reflex,part,seconds_full,seconds_pruned,exact_agree,exact_oracle,"
                "area,x0,y0,x1,y1,x2,y2,x3,y3,type,"
                "pruned_area,px0,py0,px1,py1,px2,py2,px3,py3,pruned_type,message')\n"
                "print('reject-g1-bowtie,4,,error,,,,,,,,,,,,,,,,,,,,,,,,,prs: polygon has zero area')\n"
            )
            orig_run = gc.run_check_case
            try:
                def fake_run(_binary, _case_dir, _case, _timeout):
                    import subprocess
                    p = subprocess.run([sys.executable, str(stub)], capture_output=True, text=True, check=True)
                    return p.stdout, ""
                gc.run_check_case = fake_run
                with redirect_stdout(io.StringIO()):
                    rc = gc.main(["check", "stub", str(outdir), "--tier", "smoke"])
                self.assertEqual(rc, 1)
                self.assertTrue((outdir / "results-smoke.csv").exists())
            finally:
                gc.run_check_case = orig_run


if __name__ == "__main__":
    unittest.main()
