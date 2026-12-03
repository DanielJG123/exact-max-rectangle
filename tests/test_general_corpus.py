"""Unit tests for tools/general_corpus.py (issue #86 / PR #91 review fixes)."""
import csv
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


CHECK_HEADER = ",".join(gc.REQUIRED_CHECK_COLUMNS)


def make_check_row(case_id, opt_index, opt_count, exact_agree, exact_oracle, exact_valid,
                   area, corners, rtype, pruned_area=None, pruned_corners=None, pruned_type=None):
    p_area = area if pruned_area is None else pruned_area
    p_corners = corners if pruned_corners is None else pruned_corners
    p_type = rtype if pruned_type is None else pruned_type
    fields = [
        case_id, "5", "1", "check", str(opt_index), str(opt_count), "0.01", "0.01",
        "true" if exact_agree else "false", exact_oracle, "true" if exact_valid else "false",
        str(area),
    ]
    for x, y in corners:
        fields.extend([str(x), str(y)])
    fields.append(rtype)
    fields.append(str(p_area))
    for x, y in p_corners:
        fields.extend([str(x), str(y)])
    fields.append(p_type)
    fields.append("")
    return ",".join(fields)


class GeometryChecksTest(unittest.TestCase):
    def test_u_notch_rejects_outside_and_bridging_boxes(self):
        u_poly = [(0, 0), (6, 0), (6, 6), (4, 6), (4, 2), (2, 2), (2, 6), (0, 6)]
        notch_box = [(2.5, 3.0), (3.5, 3.0), (3.5, 4.0), (2.5, 4.0)]
        self.assertEqual(gc.containment_status(u_poly, notch_box), "outside")
        self.assertFalse(gc.containment_ok(u_poly, notch_box))
        wall_box = [(2.0, 3.0), (4.0, 3.0), (4.0, 4.0), (2.0, 4.0)]
        self.assertEqual(gc.containment_status(u_poly, wall_box), "outside")
        self.assertFalse(gc.containment_ok(u_poly, wall_box))
        bridge_box = [(1.0, 3.0), (5.0, 3.0), (5.0, 4.0), (1.0, 4.0)]
        self.assertEqual(gc.containment_status(u_poly, bridge_box), "outside")
        self.assertFalse(gc.containment_ok(u_poly, bridge_box))
        self.assertEqual(gc.containment_status(u_poly, [(0.0, 0.0), (2.0, 0.0), (2.0, 6.0), (0.0, 6.0)]), "verified")
        self.assertTrue(gc.containment_ok(u_poly, [(0.0, 0.0), (6.0, 0.0), (6.0, 2.0), (0.0, 2.0)]))

    def test_near_collinear_smoke_rejects_protruding_box(self):
        smoke = {c["id"]: c for c in gc.fixtures()}
        poly = smoke["g1-near-collinear"]["vertices"]
        invalid_box = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]
        self.assertEqual(gc.containment_status(poly, invalid_box), "outside")
        self.assertFalse(gc.containment_ok(poly, invalid_box))
        valid_box = [(0.0, 1e-9), (4.0, 1e-9), (4.0, 3.0), (0.0, 3.0)]
        self.assertEqual(gc.containment_status(poly, valid_box), "verified")
        self.assertTrue(gc.containment_ok(poly, valid_box))

    def test_translation_invariance_and_ambiguous_boundary(self):
        poly = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]
        disjoint = [(5.0, 0.0), (9.0, 0.0), (9.0, 3.0), (5.0, 3.0)]
        protruding = [(2.0, 0.0), (4.5, 0.0), (4.5, 2.0), (2.0, 2.0)]
        for shift in (0.0, 1e9):
            sp = [(x + shift, y + shift) for x, y in poly]
            sd = [(x + shift, y + shift) for x, y in disjoint]
            sr = [(x + shift, y + shift) for x, y in protruding]
            self.assertEqual(gc.containment_status(sp, sp), "verified")
            self.assertEqual(gc.containment_status(sp, sd), "outside")
            self.assertFalse(gc.containment_ok(sp, sd))
            self.assertEqual(gc.containment_status(sp, sr), "outside")
            self.assertFalse(gc.containment_ok(sp, sr))
        # A 1e-15 protrusion is inside the display ULP band: ambiguous, NOT verified.
        near_box = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0 + 1e-15), (0.0, 3.0 + 1e-15)]
        self.assertEqual(gc.containment_status(poly, near_box), "ambiguous")
        self.assertFalse(gc.containment_ok(poly, near_box))
        # With exact zero corner uncertainty, even 1e-15 is outside.
        self.assertEqual(gc.containment_status(poly, near_box, corner_radius=0), "outside")

    def test_exact_rectangle_at_large_translation(self):
        offset = float(2**48)
        rect = [(offset + x, offset + y) for x, y in [(0, 0), (4, 0), (4, 3), (0, 3)]]
        self.assertTrue(gc.is_positive_rectangle(rect))
        self.assertEqual(gc.containment_status(rect, rect), "verified")

    def test_segments_meet_zero_width_overlap_and_scales(self):
        self.assertTrue(gc.segments_meet_f((1, 3), (3, 3), (2, 2), (2, 6)))
        for s in (1e-9, 1e9):
            self.assertTrue(gc.segments_meet_f((1 * s, 3 * s), (3 * s, 3 * s),
                                               (2 * s, 2 * s), (2 * s, 6 * s)))
        self.assertFalse(gc.segments_meet_f((0, 0), (2, 0), (2, 0), (2, 2)))

    def test_positive_area_rectangle_validation(self):
        rect = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]
        self.assertTrue(gc.is_positive_rectangle(rect))
        self.assertTrue(gc.containment_ok(rect, rect))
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
            self.assertEqual(gc.containment_status(poly, poly), "verified")
            outside = [(5 * s, 0.0), (6 * s, 0.0), (6 * s, 1 * s), (5 * s, 1 * s)]
            self.assertEqual(gc.containment_status(poly, outside), "outside")
            collapsed = [(0.0, 0.0)] * 4
            self.assertEqual(gc.containment_status(poly, collapsed), "outside")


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
        self.assertEqual(len(accepted), 9)
        self.assertEqual(len(manifest["cases"]), 11)
        numeric_oracles = [c for c in manifest["cases"]
                           if c["oracle"] and c["oracle"].get("area") is not None]
        self.assertEqual(len(numeric_oracles), 6)
        rejected = [c for c in manifest["cases"] if c["scope"] == "rejected"]
        self.assertEqual(len(rejected), 2)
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

    def test_area_reconciliation_and_tied_set_validation(self):
        smoke = {c["id"]: c for c in gc.fixtures()}
        case = smoke["g1-near-collinear"]
        in_box = [(1.0, 1.0), (3.0, 1.0), (3.0, 2.0), (1.0, 2.0)]
        out_box = [(5.0, 1.0), (7.0, 1.0), (7.0, 2.0), (5.0, 2.0)]

        # Bogus large area (1e12) and negative area (-1) must fail area_ok.
        for bad_area in (1e12, -1.0, 0.0):
            csv_text = CHECK_HEADER + "\n" + make_check_row(
                case["id"], 0, 1, True, "n/a", True, bad_area, in_box, "E") + "\n"
            rec = gc.evaluate_case_output(case, csv_text, "")
            self.assertEqual(rec["outcome"], "mismatch", f"area={bad_area}")
            self.assertFalse(rec["area_ok"])

        # Valid area 2 passes.
        good_csv = CHECK_HEADER + "\n" + make_check_row(
            case["id"], 0, 1, True, "n/a", True, 2.0, in_box, "E") + "\n"
        rec = gc.evaluate_case_output(case, good_csv, "")
        self.assertEqual(rec["outcome"], "ok")
        self.assertEqual(rec["containment_status"], "verified")

        # Second member of a tied set outside P must fail even when member 0 is valid.
        tied_csv = "\n".join([
            CHECK_HEADER,
            make_check_row(case["id"], 0, 2, True, "n/a", True, 2.0, in_box, "E"),
            make_check_row(case["id"], 1, 2, True, "n/a", True, 2.0, out_box, "E"),
        ]) + "\n"
        rec = gc.evaluate_case_output(case, tied_csv, "")
        self.assertEqual(rec["outcome"], "mismatch")
        self.assertEqual(rec["containment_status"], "outside")

        # Ambiguous display rounding passes only when C++ exact_valid is True.
        rect_case = dict(smoke["g1-near-collinear"])
        rect_case["vertices"] = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]
        near_box = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0 + 1e-15), (0.0, 3.0 + 1e-15)]
        ambig_bad = CHECK_HEADER + "\n" + make_check_row(
            rect_case["id"], 0, 1, True, "n/a", False, 12.0, near_box, "F") + "\n"
        rec_bad = gc.evaluate_case_output(rect_case, ambig_bad, "")
        self.assertEqual(rec_bad["outcome"], "mismatch")
        self.assertEqual(rec_bad["containment_status"], "ambiguous")

        ambig_ok = CHECK_HEADER + "\n" + make_check_row(
            rect_case["id"], 0, 1, True, "n/a", True, 12.0, near_box, "F") + "\n"
        rec_ok = gc.evaluate_case_output(rect_case, ambig_ok, "")
        self.assertEqual(rec_ok["outcome"], "ok")
        self.assertEqual(rec_ok["containment_status"], "ambiguous")

    def test_malformed_row_becomes_case_failure_and_preserves_other_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = gc.main(["rings", "--tier", "smoke", "--output", str(outdir)])
            self.assertEqual(rc, 0)

            # Empty tier check must exit nonzero.
            err_buf = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(err_buf):
                rc = gc.main(["check", "dummy-bin", str(outdir), "--tier", "stress"])
            self.assertNotEqual(rc, 0)
            self.assertIn("no cases matching tier", err_buf.getvalue())

            # Keep 3 cases in manifest: valid, malformed ("broken" area), valid.
            manifest_path = outdir / "general_manifest.json"
            manifest = json.loads(manifest_path.read_text())
            by_id = {c["id"]: c for c in manifest["cases"]}
            manifest["cases"] = [by_id["g1-axis-rect"], by_id["g1-near-collinear"], by_id["reject-g1-bowtie"]]
            manifest_path.write_text(json.dumps(manifest))

            rect_corners = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]
            in_box = [(1.0, 1.0), (3.0, 1.0), (3.0, 2.0), (1.0, 2.0)]
            err_row = "reject-g1-bowtie,4,,error" + "," * 28 + "prs: polygon has zero area"

            responses = {
                "g1-axis-rect": CHECK_HEADER + "\n" + make_check_row(
                    "g1-axis-rect", 0, 1, True, "ok", True, 12.0, rect_corners, "F") + "\n",
                "g1-near-collinear": CHECK_HEADER + "\n" + make_check_row(
                    "g1-near-collinear", 0, 1, True, "n/a", True, "broken", in_box, "E") + "\n",
                "reject-g1-bowtie": CHECK_HEADER + "\n" + err_row + "\n",
            }
            orig_run = gc.run_check_case
            try:
                gc.run_check_case = lambda _b, _d, case, _t: (responses[case["id"]], "")
                with redirect_stdout(io.StringIO()):
                    rc = gc.main(["check", "stub", str(outdir), "--tier", "smoke"])
                self.assertEqual(rc, 1)
                results_csv = outdir / "results-smoke.csv"
                self.assertTrue(results_csv.exists())
                with open(results_csv) as rf:
                    rows = list(csv.DictReader(rf))
                self.assertEqual([r["id"] for r in rows],
                                 ["g1-axis-rect", "g1-near-collinear", "reject-g1-bowtie"])
                self.assertEqual([r["outcome"] for r in rows], ["ok", "malformed", "ok"])
            finally:
                gc.run_check_case = orig_run

    def test_check_requires_every_row_to_match_the_case(self):
        case = next(c for c in gc.fixtures() if c["id"] == "g1-near-collinear")
        corners = [(1, 1), (3, 1), (3, 2), (1, 2)]
        matching = make_check_row(case["id"], 0, 2, True, "n/a", True, 2, corners, "E")
        wrong = make_check_row("other-case", 1, 2, True, "n/a", True, 2, corners, "E")
        result = gc.evaluate_case_output(case, "\n".join([CHECK_HEADER, matching, wrong]), "")
        self.assertEqual(result["outcome"], "malformed")
        self.assertIn("other-case", result["note"])

    def test_rejection_requires_one_error_row_for_the_current_case(self):
        case = next(c for c in gc.fixtures() if c["id"] == "reject-g1-bowtie")
        diagnostic = ",4,,error" + "," * 28 + "prs: polygon has zero area"
        matching = case["id"] + diagnostic
        valid_output = "\n".join([CHECK_HEADER, matching])
        self.assertEqual(gc.evaluate_case_output(case, valid_output, "")["outcome"], "ok")

        wrong_case = "\n".join([CHECK_HEADER, "other-case" + diagnostic])
        self.assertEqual(gc.evaluate_case_output(case, wrong_case, "")["outcome"], "malformed")

        corners = [(1, 1), (3, 1), (3, 2), (1, 2)]
        success = make_check_row(case["id"], 0, 1, True, "n/a", True, 2, corners, "E")
        extra_row = "\n".join([CHECK_HEADER, matching, success])
        result = gc.evaluate_case_output(case, extra_row, "")
        self.assertEqual(result["outcome"], "malformed")
        self.assertIn("exactly one error row", result["note"])

    def test_missing_expected_error_fails_check(self):
        smoke = {c["id"]: c for c in gc.fixtures()}
        case = dict(smoke["reject-g1-bowtie"])
        case.pop("expected_error", None)
        err_csv = CHECK_HEADER + "\nreject-g1-bowtie,4,,error" + "," * 28 + "prs: polygon has zero area\n"
        rec = gc.evaluate_case_output(case, err_csv, "")
        self.assertEqual(rec["outcome"], "mismatch")
        self.assertIn("missing expected_error", rec["note"])

    def test_check_scope_policy_applies_historical_general_position_to_collinear_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            with redirect_stdout(io.StringIO()):
                self.assertEqual(gc.main(["rings", "--tier", "smoke", "--output", str(outdir)]), 0)
            manifest = json.loads((outdir / "general_manifest.json").read_text())
            collinear = next(c for c in manifest["cases"] if c["id"] == "g1-collinear")
            self.assertEqual(collinear["scope"], "accepted")
            self.assertGreater(collinear["properties"]["collinear_triples"], 0)

            gp_case = gc.apply_scope_policy(collinear, "general-position")
            self.assertEqual(gp_case["scope"], "rejected")
            self.assertEqual(gp_case["expected_error"], "collinear")
            err_csv = CHECK_HEADER + "\ng1-collinear,8,,error" + "," * 28 + "GeneralPositionError: vertices 0 2 4 are collinear\n"
            self.assertEqual(gc.evaluate_case_output(gp_case, err_csv, "")["outcome"], "ok")
            # Under current policy the same error is still a failure.
            cur_case = gc.apply_scope_policy(collinear, "current")
            self.assertEqual(cur_case["scope"], "accepted")
            self.assertEqual(gc.evaluate_case_output(cur_case, err_csv, "")["outcome"], "error")
            # Under general-position, an unexpected solve of g1-collinear fails as mismatch.
            rect_corners = [(0, 0), (6, 0), (6, 2), (0, 2)]
            ok_csv = CHECK_HEADER + "\n" + make_check_row("g1-collinear", 0, 1, True, "ok", True, 12.0, rect_corners, "D") + "\n"
            self.assertEqual(gc.evaluate_case_output(gp_case, ok_csv, "")["outcome"], "mismatch")

    def test_parallel_check_preserves_manifest_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            smoke = {c["id"]: c for c in gc.fixtures()}
            manifest = {"cases": [
                {**smoke["g1-axis-rect"], "oracle": {"area": "12", "type": "F",
                                                      "corners": [[0, 0], [4, 0], [4, 3], [0, 3]]}},
                {**smoke["g1-near-collinear"], "oracle": {"area": None}},
                dict(smoke["reject-g1-bowtie"]),
            ]}
            (outdir / "general_manifest.json").write_text(json.dumps(manifest))
            responses = {
                "g1-axis-rect": CHECK_HEADER + "\n" + make_check_row(
                    "g1-axis-rect", 0, 1, True, "ok", True, 12, [(0, 0), (4, 0), (4, 3), (0, 3)], "F") + "\n",
                "g1-near-collinear": CHECK_HEADER + "\n" + make_check_row(
                    "g1-near-collinear", 0, 1, True, "n/a", True, 2, [(1, 1), (3, 1), (3, 2), (1, 2)], "E") + "\n",
                "reject-g1-bowtie": CHECK_HEADER + "\nreject-g1-bowtie,4,,error" + "," * 28 + "prs: polygon has zero area\n",
            }
            orig_run = gc.run_check_case
            try:
                gc.run_check_case = lambda _b, _d, case, _t: (responses[case["id"]], "")
                with redirect_stdout(io.StringIO()):
                    rc = gc.main(["check", "stub", str(outdir), "--tier", "smoke", "--jobs", "3"])
                self.assertEqual(rc, 0)
                with open(outdir / "results-smoke.csv") as rf:
                    rows = list(csv.DictReader(rf))
                self.assertEqual([r["id"] for r in rows],
                                 ["g1-axis-rect", "g1-near-collinear", "reject-g1-bowtie"])
                self.assertEqual([r["outcome"] for r in rows], ["ok", "ok", "ok"])
            finally:
                gc.run_check_case = orig_run


if __name__ == "__main__":
    unittest.main()
