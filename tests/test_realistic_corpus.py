#!/usr/bin/env python3
"""Tests for the committed realistic corpus (issue #132) and tools/realistic_corpus.py.

The committed tests/corpus/realistic is the archived issue #11 corpus. Each profile derived
from it with --committed must be byte-identical to the inputs of the archived section 9.7
runs, whose SHA-256 digests the specification publishes, so every reported result can be
tied to these exact rings.
"""
from __future__ import annotations

import hashlib
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMITTED = ROOT / "tests" / "corpus" / "realistic"
sys.path.insert(0, str(ROOT / "tools"))
import profile_runner as pr  # noqa: E402

# spec/09_speed_profile.md section 9.7: corpus-smoke, corpus-core and corpus-all.
PUBLISHED_CORPUS_SHA256 = {
    "smoke": "4a274e424ed732cc94e32fe0ce8f0e2d23cc92f4d5e126826110542bc63ca541",
    "core": "b7d5606c9bee20bb31123265993f71e1929f37acfd07f8690b466f236fa9135f",
    "all": "e217e8cc341db6fc94c4da17f9780a725fb2aca5c73c16a0591e061aee6864e0",
}
REFERENCE_SHA256 = "98775cd420dc231b1d343baa7969730d7f2f9d80ec35bd0c89c8cd84cb194248"
# Cases and recorded ProjectMIR reference areas per profile.
COUNTS = {"smoke": (12, 6), "core": (55, 38), "all": (59, 38)}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble(profile: str, output: Path) -> None:
    subprocess.run(
        [sys.executable, str(ROOT / "tools" / "realistic_corpus.py"), "--committed",
         "--profile", profile, "--output", str(output)],
        check=True, capture_output=True, text=True,
    )


class TestRealisticCorpus(unittest.TestCase):
    def test_committed_files_are_the_archived_corpus(self) -> None:
        self.assertEqual(sha256(COMMITTED / "corpus.json"), PUBLISHED_CORPUS_SHA256["all"])
        self.assertEqual(sha256(COMMITTED / "projectmir_reference.jsonl"), REFERENCE_SHA256)

    def test_profiles_match_published_digests_and_validate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            for profile, (n_cases, n_refs) in COUNTS.items():
                with self.subTest(profile=profile):
                    out = Path(tmp) / profile
                    assemble(profile, out)
                    self.assertEqual(sha256(out / "corpus.json"), PUBLISHED_CORPUS_SHA256[profile])
                    cases, kind, meta = pr.load_cases(out / "corpus.json", None, False, "current")
                    refs = pr.load_projectmir_references(out / "projectmir_reference.jsonl")
                    self.assertEqual(kind, "corpus_json")
                    self.assertEqual(len(cases), n_cases)
                    self.assertEqual(len(refs), n_refs)
                    # Since #98 every case is in scope, the six collinear ones included.
                    self.assertEqual(meta["in_scope_cases"], n_cases)
                    info = pr.validate_corpus_profile(cases, meta, refs, profile, require_projectmir=True)
                    self.assertEqual(info["case_count"], n_cases)

    def test_stress_tier_is_the_four_large_cases(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "all"
            assemble("all", out)
            cases, _, meta = pr.load_cases(out / "corpus.json", "stress", False, "current")
            refs = pr.load_projectmir_references(out / "projectmir_reference.jsonl")
            self.assertEqual(len(cases), 4)
            pr.validate_corpus_profile(cases, meta, refs, "stress", require_projectmir=True)

    def test_profile_workflow_offers_the_committed_corpus(self) -> None:
        workflow = (ROOT / ".github" / "workflows" / "profile.yml").read_text(encoding="utf-8")
        self.assertIn("- realistic\n", workflow)
        self.assertIn("realistic_corpus.py --committed", workflow)

    def test_ci_required_check_gates_on_realistic_smoke(self) -> None:
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        gate = re.search(r"(?ms)^  full-ctest-suite:\n(.*?)(?=^  \S|\Z)", ci)
        self.assertIsNotNone(gate, "missing full-ctest-suite job")
        job = gate.group(1)
        needs = re.search(r"(?m)^    needs: \[([^\n]+)\]$", job)
        self.assertIsNotNone(needs, "missing full-ctest-suite dependencies")
        dependencies = {name.strip() for name in needs.group(1).split(",")}
        self.assertIn("test", dependencies)
        self.assertIn("realistic-smoke", dependencies)
        self.assertIn("REALISTIC_RESULT: ${{ needs.realistic-smoke.result }}", job)


if __name__ == "__main__":
    unittest.main()
