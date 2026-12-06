import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import gallery
from gallery_site import build_site

AXIS = [(0, 0), (4, 0), (4, 3), (0, 3)]
L_SHAPE = [(0, 0), (4, 0), (4, 2), (2, 2), (2, 4), (0, 4)]
TOP_WING = [(0, 0), (4, 0), (4, 2), (0, 2)]
LEFT_WING = [(0, 0), (2, 0), (2, 4), (0, 4)]
TILTED_RING = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
TILTED_RECT = [(1.2133320029252914, 0.30333300073132285),
               (5.557775338696367, 3.3366630080445514), (3.0, 7.0),
               (-1.344443335771076, 3.9666699926867715)]


def solution(corners, exact, kind="F", decimal=None):
    return {"corners": corners, "type": kind, "area_rational": exact,
            "area_decimal": decimal or exact}


class GalleryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.output = self.root / "gallery"

    def make_profile(self, input_path):
        rows = [
            {"case": "axis<&", "mode": "1", "status": "solved", "area": 12, "seconds": .125},
            {"case": "axis<&", "mode": "full", "status": "timeout"},
            {"case": "timeout", "mode": "1", "status": "timeout"},
            {"case": "rejected", "mode": "1", "status": "scope_rejection", "diagnostics": ["bad <input>"]},
            {"case": "error", "mode": "1", "status": "error", "stderr": "bad <output>"},
        ]
        path = self.root / "profile"
        path.mkdir()
        (path / "run.json").write_text(json.dumps({
            "solver_rev": "tested", "modes": ["full", "1"], "timeout": 60, "repeats": 1,
            "cases": ["axis<&", "timeout", "rejected", "error"],
            "corpus_sha256": sha256(input_path.read_bytes()).hexdigest(),
        }), encoding="utf-8")
        (path / "repeats.jsonl").write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
        with (path / "summary.csv").open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(["case", "mode", "median_s"])
            writer.writerow(["axis<&", "1", ".125"])
        return path

    def test_profile_statuses_escaping_and_rerender(self):
        manifest = self.root / "manifest.json"
        manifest.write_text(json.dumps({"cases": [
            {"id": cid, "vertices": AXIS, "cohort": "<control>"} for cid in
            ("axis<&", "timeout", "rejected", "error")
        ]}), encoding="utf-8")
        profile = self.make_profile(manifest)
        with patch.object(gallery, "solve", return_value={
            "status": "solved", "rectangles": [solution(AXIS, "12")]
        }) as solve:
            gallery.main([str(manifest), "--profile-dir", str(profile), "--output", str(self.output)])
        solve.assert_called_once()
        report = json.loads((self.output / "gallery.json").read_text(encoding="utf-8"))
        self.assertEqual([case["status"] for case in report["cases"]], ["solved", "timeout", "rejected", "error"])
        page = (self.output / "index.html").read_text(encoding="utf-8")
        self.assertEqual(page.count('<article class="card">'), len(report["cases"]))
        self.assertEqual(len(list((self.output / "svg").glob("*.svg"))), len(report["cases"]))
        for expected in ("axis&lt;&amp;", "&lt;control&gt;", "Timeout (60 s limit)", "bad &lt;input&gt;",
                         "bad &lt;output&gt;", "0.125 s", "1 timed out",
                         "Profile time limit 60 s per invocation. One run per case and mode."):
            self.assertIn(expected, page)
        for unwanted in ("<script", "<iframe", 'href="https:', "@import", 'src="'):
            self.assertNotIn(unwanted, page)

        rendered = self.root / "regenerated"
        with patch.object(gallery, "solve", side_effect=AssertionError("rerender must not solve")):
            gallery.main([str(self.output / "gallery.json"), "--output", str(rendered)])
        original = {p.relative_to(self.output): p.read_bytes() for p in self.output.rglob("*") if p.is_file()}
        repeat = {p.relative_to(rendered): p.read_bytes() for p in rendered.rglob("*") if p.is_file()}
        self.assertEqual(original, repeat)
        self.assertEqual(report["profile_repeats"], 1)
        self.assertNotIn("medians", page)

        report["profile_repeats"] = 3
        gallery.write_gallery(report, rendered)
        repeated_page = (rendered / "index.html").read_text(encoding="utf-8")
        self.assertIn("3 repeats per case and mode. Times are medians of completed runs.", repeated_page)

    def test_rings_and_golden_svg_structure(self):
        cases = [("axis", AXIS, [solution(AXIS, "12")]),
                 ("tied", L_SHAPE, [solution(TOP_WING, "8"), solution(LEFT_WING, "8")]),
                 ("tilted", TILTED_RING, [solution(TILTED_RECT, None, decimal="23.6737366682179576")])]
        rings = self.root / "rings.txt"
        rings.write_text("".join(f"POLYGON {cid}\nRING " +
                                 " ".join(str(value) for point in vertices for value in point) + "\n"
                                 for cid, vertices, _ in cases), encoding="utf-8")
        with patch.object(gallery, "solve", side_effect=[
            {"status": "solved", "rectangles": rects} for _, _, rects in cases
        ]):
            gallery.main([str(rings), "--output", str(self.output)])
        expected = json.loads((ROOT / "tests" / "fixtures" / "gallery-svg.json").read_text(encoding="utf-8"))
        for name, _, _ in cases:
            tree = ElementTree.parse(self.output / "svg" / f"{name}.svg")
            svg = "{http://www.w3.org/2000/svg}"
            self.assertEqual(tree.find(f"{svg}title").text, name)
            self.assertIsNotNone(tree.find(f"{svg}desc"))
            self.assertEqual(tree.getroot().attrib["viewBox"], "0 0 300 170")
            actual = [[polygon.attrib["points"], polygon.attrib.get("stroke-dasharray")]
                      for polygon in tree.findall(f"{svg}polygon") if "stroke" in polygon.attrib]
            self.assertEqual(actual, expected[name], name)
        saved = json.loads((self.output / "gallery.json").read_text(encoding="utf-8"))["cases"]
        self.assertEqual([case["reflex"] for case in saved], [0, 1, 0])
        self.assertEqual([len(case["rectangles"]) for case in saved], [1, 2, 1])
        self.assertEqual(saved[0]["rectangles"][0]["tilt_radians"], 0)
        self.assertAlmostEqual(math.degrees(saved[2]["rectangles"][0]["tilt_radians"]), 8.358, places=3)

    def test_refuses_wrong_manifest(self):
        manifest = self.root / "input.json"
        manifest.write_text("{}", encoding="utf-8")
        profile = self.make_profile(manifest)
        manifest.write_text('{"cases":[]}', encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "input SHA-256"):
            gallery.collect(manifest, profile, None, 60, 1)

    def test_pages_site_uses_versioned_safe_archives(self):
        archives = {}
        for tag in ("v0.2.2", "v0.2.10"):
            archives[tag] = self.root / f"gallery-{tag}.zip"
            with ZipFile(archives[tag], "w") as bundle:
                bundle.writestr("gallery/index.html", tag)
                bundle.writestr("gallery/gallery.json", "{}")
                bundle.writestr("gallery/svg/axis.svg", "<svg/>")
        site = self.root / "site"
        build_site(archives, site)
        index = (site / "gallery" / "index.html").read_text(encoding="utf-8")
        self.assertLess(index.index("v0.2.10/"), index.index("v0.2.2/"))
        for tag in archives:
            self.assertEqual((site / "gallery" / tag / "index.html").read_text(), tag)
        bad = self.root / "bad.zip"
        with ZipFile(bad, "w") as bundle:
            bundle.writestr("gallery/svg/../../escaped.html", "")
        with self.assertRaisesRegex(ValueError, "Unexpected gallery archive entry"):
            build_site({"v0.3.0": bad}, site)


if __name__ == "__main__":
    unittest.main()
