#!/usr/bin/env python3
"""Draw maximum-area rectangles from a profile run, a corpus, or POLYGON/RING input."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from html import escape
from importlib.util import find_spec
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys

from general_corpus import exact_points, orient
from profile_runner import load_cases

SCHEMA = "rectangle-gallery-v1"
MODES = ("full", "1", "4")
MODE_NAMES = {"full": "Full", "1": "Pruned · 1 thread", "4": "Pruned · 4 threads"}
STATUS_NAMES = {"solved": "Solved", "timeout": "Timeout", "rejected": "Rejected", "error": "Error"}
ALIGNMENT_TOLERANCE = 1e-7
COHORTS = {"office": "Office-like", "control": "Control", "non_office": "Non-office"}


def pairs(points):
    return zip(points, points[1:] + points[:1])


def reflex_count(vertices):
    points, _ = exact_points(vertices)
    winding = sum(orient((0, 0), a, b) for a, b in pairs(points))
    if not winding:
        return None
    return sum(orient(points[i - 1], point, points[(i + 1) % len(points)]) * winding < 0
               for i, point in enumerate(points))


def tilt(vertices, corners):
    def direction(a, b):
        return math.atan2(b[1] - a[1], b[0] - a[0])

    angle = direction(*corners[:2])
    distance = min(abs(math.remainder(angle - direction(a, b), math.pi / 2))
                   for a, b in pairs(vertices) if a != b)
    return 0.0 if distance < ALIGNMENT_TOLERANCE else distance


def solve_worker(threads):
    from exact_max_rectangle import largest_rectangles

    try:
        rectangles = largest_rectangles(json.load(sys.stdin), threads=threads)
    except ValueError as error:
        print(json.dumps({"status": "rejected", "diagnostic": str(error)}))
        return
    result = []
    for rect in rectangles:
        area = rect.exact.area
        result.append({
            "corners": rect.corners,
            "type": rect.type,
            "area_decimal": area.decimal(digits=18),
            "area_rational": str(area.as_fraction()) if area.is_rational else None,
        })
    record = ({"status": "solved", "rectangles": result} if result else
              {"status": "error", "diagnostic": "The solver returned no rectangle."})
    print(json.dumps(record, allow_nan=False))


def solve(vertices, timeout, threads):
    if find_spec("exact_max_rectangle") is None:
        raise RuntimeError("Install exact-max-rectangle from the target solver revision to draw rectangles.")
    command = [sys.executable, str(Path(__file__).resolve()), "--solve-worker", str(threads)]
    try:
        result = subprocess.run(command, input=json.dumps(vertices, allow_nan=False),
                                capture_output=True, text=True, encoding="utf-8",
                                timeout=timeout, env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "timeout": timeout, "diagnostic": "Gallery solver timed out."}
    if result.returncode:
        return {"status": "error", "diagnostic": (result.stderr.strip().splitlines() or
                [f"Gallery solver exited with code {result.returncode}."])[-1]}
    return json.loads(result.stdout)


def read_profile(directory):
    metadata = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    repeats = defaultdict(list)
    with (directory / "repeats.jsonl").open(encoding="utf-8") as source:
        for line in source:
            row = json.loads(line)
            repeats[(row["case"], str(row["mode"]))].append(row)
    with (directory / "summary.csv").open(encoding="utf-8", newline="") as source:
        medians = {(row["case"], str(row["mode"])): float(row["median_s"])
                   for row in csv.DictReader(source) if row.get("median_s")}
    return metadata, repeats, medians


def diagnostic(rows, fallback):
    for row in rows:
        for message in row.get("diagnostics", []):
            if message:
                return message
        for key in ("stderr", "stdout"):
            if row.get(key, "").strip():
                return row[key].strip().splitlines()[-1]
    return fallback


def collect(input_path, profile_dir, tier, timeout, threads):
    metadata, repeats, medians = read_profile(profile_dir) if profile_dir else ({}, {}, {})
    if metadata.get("corpus_sha256") and sha256(input_path.read_bytes()).hexdigest() != metadata["corpus_sha256"]:
        raise ValueError("The manifest or rings file does not match the profile input SHA-256.")
    run_tier = metadata.get("tier")
    cases, _, _ = load_cases(input_path, tier=tier or run_tier, include_rejected=True,
                             scope_policy=metadata.get("scope_policy", "current"))
    ids = {case["id"] for case in cases}
    if not cases or len(ids) != len(cases) or "" in ids:
        raise ValueError("Expected at least one case with a unique nonempty ID.")
    if not (set(metadata.get("cases", [])) | {key[0] for key in repeats} |
            {key[0] for key in medians}) <= ids:
        raise ValueError("Profile cases are missing from the selected input.")
    modes = list(dict.fromkeys((*MODES, *map(str, metadata.get("modes", [])))))
    result = []
    for case in cases:
        case_id, vertices = case["id"], case["vertices"]
        mode_results, all_rows = {}, []
        for mode in modes:
            rows = repeats.get((case_id, mode), [])
            all_rows.extend(rows)
            counts = Counter(row["status"] for row in rows)
            times = [row["seconds"] for row in rows if row["status"] == "solved"]
            mode_results[mode] = {
                "median_seconds": medians.get((case_id, mode), statistics.median(times) if times else None),
                "counts": dict(counts),
            }

        solved = [row for row in all_rows if row["status"] == "solved"]
        outcome = {"rectangles": [], "diagnostic": "", "timeout": None}
        if solved or (not profile_dir and case["in_scope"]):
            outcome.update(solve(vertices, timeout, threads))
            if outcome["status"] == "solved" and solved:
                area = float(outcome["rectangles"][0]["area_decimal"])
                if not all(math.isclose(area, row["area"], rel_tol=1e-12) for row in solved):
                    outcome.update(status="error", rectangles=[],
                                   diagnostic="Gallery solver area differs from the recorded profile area.")
            elif solved and outcome["status"] == "rejected":
                outcome["status"] = "error"
        elif any(row["status"] == "error" for row in all_rows):
            failures = [row for row in all_rows if row["status"] == "error"]
            outcome.update(status="error", diagnostic=diagnostic(failures, "The benchmark reported an error."))
        elif any(row["status"] == "timeout" for row in all_rows):
            outcome.update(status="timeout", timeout=metadata.get("timeout"))
        elif not case["in_scope"] or any(row["status"] == "scope_rejection" for row in all_rows):
            outcome.update(status="rejected", diagnostic=diagnostic(
                all_rows, case["expected_diagnostic"] or "Outside the profile input scope."))
        else:
            outcome.update(status="error", diagnostic="No benchmark result was recorded for this case.")

        for rectangle in outcome["rectangles"]:
            rectangle["tilt_radians"] = tilt(vertices, rectangle["corners"])
        reflex = case["properties"].get("reflex")
        if reflex is None and outcome["status"] in ("solved", "timeout"):
            reflex = reflex_count(vertices)
        result.append({"id": case_id, "cohort": case["cohort"], "vertices": vertices, "reflex": reflex,
                       "modes": mode_results, **outcome})
    return {"schema": SCHEMA, "solver_revision": metadata.get("solver_rev"),
            "ray_revision": metadata.get("ray_rev"), "profile_timeout": metadata.get("timeout"),
            "profile_repeats": metadata.get("repeats"), "modes": modes, "cases": result}


def fmt_area(rectangle):
    rational = rectangle["area_rational"]
    if rational and len(rational) <= 16:
        return rational
    return f"≈ {Decimal(rectangle['area_decimal']):.8g}"


def fmt_tilt(rectangle):
    angle = rectangle["tilt_radians"]
    return "0°" if angle == 0 else f"{math.degrees(angle):.4g}°"


def scale_and_project(vertices):
    points = [(Fraction(x), Fraction(y)) for x, y in vertices]
    left, bottom = map(min, zip(*points))
    right, top = map(max, zip(*points))
    width, height = right - left, top - bottom
    scale = min((Fraction(size, 1) / extent for size, extent in ((284, width), (154, height)) if extent),
                default=Fraction(1))
    x_start = (300 - width * scale) / 2
    y_start = (170 - height * scale) / 2

    def project(ring):
        return " ".join(f"{float(x_start + (Fraction(x) - left) * scale):.4f},"
                        f"{float(y_start + (top - Fraction(y)) * scale):.4f}" for x, y in ring)

    def fmt(value):
        return f"{Decimal(value.numerator) / Decimal(value.denominator):.4g}"

    return project, f"{fmt(width)} × {fmt(height)}"


def svg(case, index):
    project, size = scale_and_project(case["vertices"])
    tag = f"case-{index}"
    rectangles = case["rectangles"]
    desc = [f"{len(case['vertices'])} vertices. {STATUS_NAMES[case['status']]}."]
    desc += [f"Area {fmt_area(r)}, type {r['type']}, tilt {fmt_tilt(r)}." for r in rectangles]
    if case["diagnostic"]:
        desc.append(case["diagnostic"])
    rows = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="300" height="170" viewBox="0 0 300 170" role="img" '
        f'aria-labelledby="{tag}-title {tag}-desc">',
        f'<title id="{tag}-title">{escape(case["id"])}</title>',
        f'<desc id="{tag}-desc">{escape(" ".join(desc))}</desc>',
        f'<polygon points="{project(case["vertices"])}" fill="#fff" stroke="#414b52" stroke-width="1.2"/>',
    ]
    outlines = []
    for index, rectangle in enumerate(rectangles):
        points = project(rectangle["corners"])
        dash = f' stroke-dasharray="{index + 2} 2"' if index else ""
        rows.append(f'<polygon points="{points}" fill="#e6edf1" fill-opacity=".65"/>')
        outlines.append(f'<polygon points="{points}" fill="none" stroke="#102d3f" stroke-width="1.7"{dash}/>')
    rows.extend(outlines)
    rows.append("</svg>")
    return "\n".join(rows) + "\n", size


CSS = """
:root { font: 16px/1.5 system-ui, sans-serif; color: #18252d; background: #f3f5f6; }
body { margin: auto; max-width: 76rem; padding: 2rem 1rem 4rem; }
h1, h2, h3 { line-height: 1.2; margin: 0 0 .6rem; }
h1 { font-size: clamp(1.7rem, 4vw, 2.65rem); }
h2 { border-bottom: 1px solid #bac6ce; margin-top: 2rem; padding-bottom: .4rem; }
h3 { font-size: 1rem; overflow-wrap: anywhere; }
p { margin: .5rem 0; }
a { color: #164e70; }
.summary { width: 100%; background: white; border-collapse: collapse; margin: 1rem 0; }
.summary caption { text-align: left; font-weight: 650; margin-bottom: .3rem; }
.summary th, .summary td { text-align: right; padding: .45rem .6rem; border-bottom: 1px solid #dbe2e6; }
.summary :is(th, td):first-child { text-align: left; }
.grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(min(100%, 19rem), 1fr)); gap: .9rem; }
.card { background: white; border: 1px solid #bac6ce; padding: .85rem; overflow-wrap: anywhere; }
.card svg { display: block; width: 100%; height: 11rem; background: #f7f9fa; border: 1px solid #dbe2e6; }
.card dl { margin: .6rem 0; display: grid; grid-template-columns: auto minmax(0, 1fr); gap: .1rem .65rem; }
.card dd { margin: 0; }
.card ol { padding-inline-start: 1.35rem; margin: .45rem 0; }
.status { font-weight: 650; }
.note { color: #44545e; font-size: .9rem; }
@media print {
  :root, .card svg { background: white; }
  body { padding: 0; }
  .card { break-inside: avoid; }
  .grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  svg { print-color-adjust: exact; }
}
"""


def status_text(case):
    status = STATUS_NAMES[case["status"]]
    if case["status"] == "timeout" and case["timeout"]:
        return f"{status} ({case['timeout']:g} s limit)"
    return status


def mode_text(record):
    seconds = record["median_seconds"]
    notes = [f"{count} {label}" for key, label in (
        ("timeout", "timed out"), ("scope_rejection", "rejected"), ("error", "failed")
    ) if (count := record["counts"].get(key))]
    timing = f"{seconds:.4g} s" if seconds is not None else ""
    return ", ".join(filter(None, [timing, *notes])) or "—"


def card(case, diagram, size, filename, modes):
    rows = [f'<article class="card"><h3>{escape(case["id"])}</h3>', diagram,
            f'<p class="status">{escape(status_text(case))}</p>']
    if case["diagnostic"]:
        rows.append(f'<p>{escape(case["diagnostic"])}</p>')
    reflex = case["reflex"] if case["reflex"] is not None else "—"
    rows.append(f'<dl><dt>Vertices</dt><dd>{len(case["vertices"])} ({reflex} reflex)</dd>'
                f'<dt>Bounding box</dt><dd>{escape(size)}</dd>')
    rectangles = case["rectangles"]
    if rectangles:
        rows.append(f'<dt>Area</dt><dd>{escape(fmt_area(rectangles[0]))}</dd>')
    for mode in modes:
        name = MODE_NAMES.get(mode, f"Pruned · {mode} threads")
        rows.append(f'<dt>{escape(name)}</dt><dd>{escape(mode_text(case["modes"][mode]))}</dd>')
    rows.append("</dl>")
    if rectangles:
        rows.append("<ol aria-label=\"Largest rectangles\">")
        rows.extend(f'<li>Type {escape(rect["type"])} · tilt {escape(fmt_tilt(rect))}</li>'
                    for rect in rectangles)
        rows.append("</ol>")
    rows.append(f'<a href="svg/{filename}">Standalone SVG</a></article>')
    return "\n".join(rows)


def write_gallery(data, output):
    svg_dir = output / "svg"
    svg_dir.mkdir(parents=True, exist_ok=True)
    cases = data["cases"]
    modes = data["modes"]
    groups = defaultdict(list)
    for case in cases:
        groups[case["cohort"]].append(case)

    html = ['<!doctype html><html lang="en"><head><meta charset="utf-8">',
            '<meta name="viewport" content="width=device-width, initial-scale=1">',
            '<title>Benchmark rectangle gallery</title>', f"<style>{CSS}</style></head><body><main>",
            '<h1>Benchmark rectangle gallery</h1>',
            '<p>Corners are rounded for display. The solver decides containment and maximality exactly. '
            'Distinct outlines identify tied optima when a case has several answers.</p>',
            '<p class="note">Tilt is the angle to the nearest parallel or perpendicular wall direction. '
            'Differences below 10⁻⁷ radians are shown as zero. A case counts as aligned when at least '
            'one optimum is aligned.</p>']
    if data["solver_revision"]:
        html.append(f'<p class="note">Solver revision <code>{escape(data["solver_revision"])}</code></p>')
    if data["profile_timeout"]:
        profile_note = f'Profile time limit {data["profile_timeout"]:g} s per invocation.'
        repeats = data.get("profile_repeats")
        if repeats == 1:
            profile_note += " One run per case and mode. Displayed times are single-run values."
        elif repeats:
            profile_note += f" {repeats} repeats per case and mode. Times are medians of completed runs."
        else:
            profile_note += " Times are medians of completed runs."
        html.append(f'<p class="note">{profile_note}</p>')
    html.append('<table class="summary"><caption>Results by cohort</caption><thead><tr>'
                '<th scope="col">Cohort</th><th scope="col">Cases</th><th scope="col">Solved</th>'
                '<th scope="col">Timeouts</th><th scope="col">Aligned</th></tr></thead><tbody>')
    for cohort, members in groups.items():
        name = escape(COHORTS.get(cohort, cohort))
        counts = Counter(case["status"] for case in members)
        aligned = sum(any(rect["tilt_radians"] == 0 for rect in case["rectangles"]) for case in members)
        html.append(f'<tr><th scope="row">{name}</th><td>{len(members)}</td><td>{counts["solved"]}</td>'
                    f'<td>{counts["timeout"]}</td><td>{aligned}</td></tr>')
    html.append('</tbody></table><p><a href="gallery.json">Gallery data (JSON)</a></p>')
    used_filenames = set()
    number = 0
    for cohort, members in groups.items():
        html.append(f'<section><h2>{escape(COHORTS.get(cohort, cohort))}</h2><div class="grid">')
        for case in members:
            number += 1
            slug = re.sub(r"[^a-zA-Z0-9_-]+", "-", case["id"]).strip("-")[:72] or "case"
            filename = f"{slug}.svg"
            if filename.casefold() in used_filenames or re.fullmatch(
                r"(?i)(aux|con|nul|prn|com[0-9]|lpt[0-9])", slug
            ):
                filename = f"{number}-{slug}.svg"
                while filename.casefold() in used_filenames:
                    filename = "case-" + filename
            used_filenames.add(filename.casefold())
            diagram, size = svg(case, number)
            (svg_dir / filename).write_text(diagram, encoding="utf-8")
            html.append(card(case, diagram, size, filename, modes))
        html.append("</div></section>")
    html.append("</main></body></html>")
    (output / "index.html").write_text("\n".join(html) + "\n", encoding="utf-8")
    (output / "gallery.json").write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                                         encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, help="manifest, rings file, or saved gallery.json")
    parser.add_argument("--profile-dir", type=Path, help="directory containing run.json, repeats.jsonl and summary.csv")
    parser.add_argument("--output", type=Path, default=Path("gallery"))
    parser.add_argument("--tier", help="optional manifest tier filter")
    parser.add_argument("--timeout", type=float, help="time limit per gallery solve in seconds")
    parser.add_argument("--threads", type=int, default=4, help="threads per gallery solve (default 4)")
    parser.add_argument("--solve-worker", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.solve_worker is not None:
        solve_worker(args.solve_worker)
        return
    if args.input is None or args.threads < 1 or (args.timeout is not None and
            (not math.isfinite(args.timeout) or args.timeout <= 0)):
        parser.error("an input file, a positive thread count, and a positive time limit are required")
    if args.input.suffix.lower() == ".json":
        data = json.loads(args.input.read_text(encoding="utf-8"))
        if data.get("schema") == SCHEMA:
            if args.profile_dir or args.tier:
                parser.error("gallery data already contains the profile results")
            write_gallery(data, args.output)
            return
    timeout = args.timeout
    if timeout is None:
        timeout = (json.loads((args.profile_dir / "run.json").read_text(encoding="utf-8")).get("timeout", 120)
                   if args.profile_dir else 120)
    data = collect(args.input, args.profile_dir, args.tier, timeout, args.threads)
    write_gallery(data, args.output)


if __name__ == "__main__":
    main()
