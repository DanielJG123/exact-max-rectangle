"""Regression tests for the convex reference CLI without NumPy or SciPy."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "convex_reference.py"
CORPUS = ROOT / "tests" / "corpus" / "convex_reference"


def invoke(*args):
    return subprocess.run([sys.executable, str(TOOL), *args], capture_output=True, timeout=10)


class ConvexReferenceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        directory = Path(tmp.name)
        self.reference = directory / "reference.csv"
        self.solver = directory / "solver.csv"

    def compare(self, reference, solver):
        self.reference.write_bytes(reference)
        self.solver.write_bytes(solver)
        return invoke("compare", str(self.reference), str(self.solver))

    def test_compare_requires_a_valid_area_for_every_reference(self):
        for value in (b"", b"0", b"nan", b"inf", b"-1"):
            with self.subTest(value=value):
                reference = b"case,reference_area\nc0,12\n"
                solver = b"case,part,area\nc0,largest,12\n"
                for result in (
                    self.compare(reference, b"case,part,area\nc0,largest," + value + b"\n"),
                    self.compare(b"case,reference_area\nc0," + value + b"\n", solver),
                ):
                    self.assertEqual(result.returncode, 1)
                    self.assertIn(b"c0", result.stderr)
        self.assertEqual(self.compare(b"case,reference_area\n", solver).returncode, 1)
        self.assertEqual(self.compare(reference, b"case,part,area\nc0,error,\n").returncode, 1)

    def test_compare_passes_agreement_and_flags_overage(self):
        solver = b"case,part,area\nc0,setup,\nc0,largest,12\n"
        reference = b"case,reference_area\nc0,12\n"
        result = self.compare(reference, solver)
        self.assertEqual(result.returncode, 0)
        self.assertIn(b"1 compared", result.stdout)
        result = self.compare(b"case,reference_area\nc0,13\n", solver)
        self.assertEqual(result.returncode, 1)
        self.assertIn(b"c0: reference 13.0", result.stdout)

    def test_generate_rejects_impossible_arguments(self):
        for option, value in (("--count", "0"), ("--points", "5"), ("--range", "0")):
            with self.subTest(option=option):
                result = invoke("generate", option, value)
                self.assertEqual(result.returncode, 1)
                self.assertIn(option.encode(), result.stderr)

    def test_generated_rings_match_reference_cases(self):
        result = invoke("generate")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn(b"\r", result.stdout)
        self.assertEqual(result.stdout.decode("ascii"), (CORPUS / "rings.txt").read_text(encoding="ascii"))
        ids = [line.split()[1] for line in result.stdout.decode("ascii").splitlines() if line.startswith("POLYGON ")]
        with (CORPUS / "reference.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(ids), 300)
        self.assertEqual([row["case"] for row in rows], ids)
        self.assertTrue(all(0 < float(row["reference_area"]) < float("inf") for row in rows))


if __name__ == "__main__":
    unittest.main()
