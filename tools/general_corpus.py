"""Assemble and check issue #86's general-purpose polygon corpus.

    python tools/general_corpus.py rings --tier smoke > general_rings.txt
    python tools/general_corpus.py rings --tier all --output build/general-corpus
    python tools/general_corpus.py check build/choi_benchmark build/general-corpus --tier smoke

Everything is deterministic and works from this repository alone. Coordinates are binary64
values (the solver converts them exactly with prs::exact); the validation predicates use
exact integer arithmetic on their dyadic rational values, as tools/realistic_corpus.py does
for the issue #11 corpus. The office/dissertation workload stays in that corpus and is
reported separately; this corpus is standalone and general-purpose.

The `rings` command writes, into the output directory (or stdout for a single tier without
--output): `general_rings.txt` (POLYGON/RING lines for tools/benchmark.py and choi_benchmark),
`general_manifest.json` (per-case provenance, seeds, properties and the recorded oracle), and
`inventory.csv`. Rejection cases carry ids starting with `reject-` and are listed in the
manifest only; they never enter the rings file.

The `check` command runs choi_benchmark once per accepted case (full solver and the pruned
single-thread solver) with a per-case timeout, verifies recorded oracle answers exactly,
checks full/pruned agreement, verifies geometric containment independently of the candidate
generator, and confirms each rejection case produces its expected error. Every outcome,
including errors and timeouts, is recorded in `results.csv`.
"""
import argparse
import csv
import json
import math
import random
import subprocess
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path


# ---------------------------------------------------------------------------
# Exact validation predicates on the dyadic rational values of binary64 inputs.
# ---------------------------------------------------------------------------

def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def segments_meet(a, b, c, d):
    if any(max(min(a[k], b[k]), min(c[k], d[k])) > min(max(a[k], b[k]), max(c[k], d[k]))
           for k in (0, 1)):
        return False
    return orient(a, b, c) * orient(a, b, d) <= 0 and orient(c, d, a) * orient(c, d, b) <= 0


def exact_points(vertices):
    ratios = [float(v).as_integer_ratio() for vertex in vertices for v in vertex]
    denominator = max(d for _, d in ratios)
    xy = [p * (denominator // q) for p, q in ratios]
    return list(zip(xy[::2], xy[1::2])), denominator


def properties(vertices):
    """Exact shape properties of the input the solver sees (issue #11's assembler)."""
    if len(vertices) < 3 or any(len(vertex) != 2 for vertex in vertices):
        raise ValueError("expected at least three coordinate pairs")
    if not all(math.isfinite(float(v)) for vertex in vertices for v in vertex):
        raise ValueError("non-finite coordinate")
    points, _ = exact_points(vertices)
    n = len(points)
    if len(set(points)) != n:
        raise ValueError("repeated binary64 vertex")
    turns = [orient(points[i - 1], points[i], points[(i + 1) % n]) for i in range(n)]
    for i in range(n):
        b = points[i]
        a, c = points[i - 1], points[(i + 1) % n]
        if turns[i] == 0 and sum((a[k] - b[k]) * (c[k] - b[k]) for k in (0, 1)) > 0:
            raise ValueError("adjacent edges overlap")
    for i, j in combinations(range(n), 2):
        if j in (i + 1, i + n - 1):
            continue
        if segments_meet(points[i], points[(i + 1) % n], points[j], points[(j + 1) % n]):
            raise ValueError("nonadjacent edges meet")
    area2 = sum(orient((0, 0), points[i - 1], points[i]) for i in range(n))
    if not area2:
        raise ValueError("zero signed area")
    triples = sum(orient(a, b, c) == 0 for a, b, c in combinations(points, 3))
    return {"n": n, "reflex": sum(t * area2 < 0 for t in turns), "collinear_triples": triples,
            "straight_vertices": turns.count(0), "in_scope": triples == 0}


# ---------------------------------------------------------------------------
# Fixtures with analytic answers, and seeded generators.
# ---------------------------------------------------------------------------

def rotate35(ring):
    """The exact 3-4-5 rational rotation: (x, y) -> ((3x - 4y) / 5, (4x + 3y) / 5)."""
    return [((3 * x - 4 * y) / 5, (4 * x + 3 * y) / 5) for x, y in ring]


def convex_ring(n, rng):
    angles = sorted(rng.uniform(0, 2 * math.pi) for _ in range(n))
    return [(math.cos(a), math.sin(a)) for a in angles]


def star_ring(n, rmin, rng):
    angles = [(i + rng.uniform(0.1, 0.9)) * 2 * math.pi / n for i in range(n)]
    return [(r * math.cos(a), r * math.sin(a))
            for a, r in ((a, rng.uniform(rmin, 1.0)) for a in angles)]


def staircase_ring(steps, rng):
    """Orthogonal staircase with irregular steps: distinct random heights and widths, so
    each horizontal and vertical line carries exactly two vertices and no two consecutive
    corner slopes repeat; the caller's retry loop discards any draw that is still
    collinear somewhere."""
    hs = rng.sample(range(1, 4 * steps + 3), steps)
    ws = rng.sample(range(1, 4 * steps + 3), steps)
    x, y = float(sum(ws)), 0.0
    ring = [(0.0, 0.0), (x, 0.0)]
    for i in range(steps):
        y += hs[i]
        ring.append((x, float(y)))
        x -= ws[i]
        ring.append((x, float(y)))
    return ring


def jitter_ring(ring, eps, rng):
    return [(x + rng.uniform(-eps, eps), y + rng.uniform(-eps, eps)) for x, y in ring]


def parabola_ring(n, rng):
    """A parabola arc closed along a chord: adjacent triples are nearly collinear, and no
    three are exactly collinear, so the input is in scope but stresses exact orientation."""
    return [(i / n, (i / n) ** 2 + rng.uniform(0, 1e-9)) for i in range(n)] + [(1.0, -1.0)]


def fixtures():
    """Explicit fixtures, each with provenance and, where available, an analytic oracle.
    Analytic corners are exact rationals; the solver's answer must match them exactly."""
    out = []

    def add(cid, family, tier, vertices, oracle, note, scope="accepted"):
        out.append({"id": cid, "family": family, "tier": tier, "scope": scope,
                    "vertices": [[float(x), float(y)] for x, y in vertices],
                    "oracle": oracle, "provenance": "explicit fixture; " + note, "seed": None})

    add("g1-axis-rect", "axis", "smoke", [(0, 0), (4, 0), (4, 3), (0, 3)],
        {"area": Fraction(12), "corners": [(0, 0), (4, 0), (4, 3), (0, 3)], "type": "F",
         "limit": "the largest rectangle is the polygon itself"},
        "4x3 rectangle; area 12 exactly")
    add("g1-axis-L", "axis", "smoke", [(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)],
        {"area": Fraction(10), "ties": [[(0, 0), (2, 0), (2, 5), (0, 5)], [(0, 0), (5, 0), (5, 2), (0, 2)]],
         "limit": "two tied 10-area wings: the 2x5 left wing and the 5x2 bottom wing"},
        "L-shaped floor plan, 3x3 notch; tied wings of area 10")
    add("g1-square-notch", "axis", "smoke",
        [(0, 0), (4, 0), (4, 3), (3, 3), (3, 4), (0, 4)],
        {"area": Fraction(12), "ties": [[(0, 0), (4, 0), (4, 3), (0, 3)], [(0, 0), (3, 0), (3, 4), (0, 4)]],
         "limit": "two tied 12-area rectangles: the 4x3 bottom strip and the 3x4 left strip"},
        "4x4 square with a 1x1 corner notch; tied optima of area 12")
    add("g1-oblique-L", "oblique", "smoke", rotate35([(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)]),
        {"area": Fraction(10),
         "ties": [rotate35([(0, 0), (2, 0), (2, 5), (0, 5)]), rotate35([(0, 0), (5, 0), (5, 2), (0, 2)])],
         "limit": "the 3-4-5 rotations of the two tied wings"},
        "the L rotated by the exact 3-4-5 rotation; tied wings of area 10")
    corridor_base = [(0, 0), (2, 0), (2, 0.8), (4, 0.9), (4, 0), (6, 0), (6, 2), (4, 2),
                     (4, 1.3), (2, 1.2), (2, 2), (0, 2)]
    corridor = jitter_ring(corridor_base, 0.05, random.Random("g1-corridor-jit"))
    add("g1-corridor", "narrow", "smoke", corridor,
        {"area": None,
         "limit": "no analytic oracle; the 0.3-0.5 wide passage admits nothing larger than a room, checked by full/pruned agreement and containment"},
        "two 2x2 rooms joined by a narrow slanted corridor, jittered to general position")
    add("g1-scale-tiny", "scale", "smoke",
        [(0, 0), (4e-9, 0), (4e-9, 3e-9), (0, 3e-9)],
        {"area": Fraction.from_float(4e-9) * Fraction.from_float(3e-9), "corners": [(0, 0), (4e-9, 0), (4e-9, 3e-9), (0, 3e-9)],
         "type": "F", "limit": "the 4x3 rectangle scaled by 1e-9"},
        "coordinate scale 1e-9; area 12e-18")
    add("g1-scale-huge", "scale", "smoke",
        [(0, 0), (4e9, 0), (4e9, 3e9), (0, 3e9)],
        {"area": Fraction.from_float(4e9) * Fraction.from_float(3e9), "corners": [(0, 0), (4e9, 0), (4e9, 3e9), (0, 3e9)],
         "type": "F", "limit": "the 4x3 rectangle scaled by 1e9"},
        "coordinate scale 1e9; area 12e18")
    add("g1-near-collinear", "near-collinear", "smoke",
        [(0, 0), (2, 1e-9), (4, 0), (4, 3), (0, 3)],
        {"area": None, "limit": "no analytic oracle; checked by full/pruned agreement and containment"},
        "a nearly flat top edge: (0,0), (2,1e-9), (4,0) are nearly but not exactly collinear")
    # Rejection cases: outside the solver's input scope, labelled and kept apart.
    out.append({"id": "reject-g1-bowtie", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0, 0], [4, 0], [0, 3], [4, 3]], "oracle": None,
                "expected_error": "zero area",
                "provenance": "explicit fixture; a degenerate self-intersecting ring", "seed": None})
    out.append({"id": "reject-g1-collinear", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0, 0], [6, 0], [6, 4], [4, 4], [4, 2], [2, 2], [2, 6], [0, 6]],
                "oracle": None, "expected_error": "collinear",
                "provenance": "explicit fixture; (0,0), (2,2), (4,4) are collinear", "seed": None})
    out.append({"id": "reject-g1-straight", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0, 0], [2, 0], [4, 0], [4, 3], [0, 3]], "oracle": None,
                "expected_error": "straight",
                "provenance": "explicit fixture; a 180-degree vertex at (2, 0)", "seed": None})
    return out
# ---------------------------------------------------------------------------
# Generated stress families: portable generators with fixed seeds.
# ---------------------------------------------------------------------------

def generated_cases(tier):
    cases = []

    def add(cid, family, vertices, note, seed):
        vertices = [(float(round(x, 12)), float(round(y, 12))) for x, y in vertices]
        cases.append({"id": cid, "family": family, "tier": tier, "scope": "accepted",
                      "vertices": vertices, "oracle": {"area": None, "limit": "no analytic oracle; checked by full/pruned agreement and containment"},
                      "provenance": "portable generator: " + note, "seed": seed})

    def make(cid, family, note, label, build):
        """Build a ring and retry (deterministically, with a reseeded generator) until the
        exact validation finds no collinear triples, so every accepted case is in scope."""
        for attempt in range(200):
            use_label = label if attempt == 0 else f"{label}-r{attempt}"
            rng = random.Random(use_label)
            vertices = [(float(round(x, 12)), float(round(y, 12))) for x, y in build(rng)]
            try:
                if properties(vertices)["in_scope"]:
                    add(cid, family, vertices, note + f", seed {use_label!r}", use_label)
                    return
            except ValueError:
                pass
        raise ValueError(f"{cid}: no in-scope ring after 200 attempts")

    rmin = {"star": 0.2, "spiky": 0.05, "mild": 0.6}
    for family in ("convex", "star", "spiky", "mild"):
        for n in (16, 32, 64, 128):
            for seed in range(3):
                label = f"{family}-{n}-{seed}"
                if family == "convex":
                    make(f"g2-{family}-n{n}-s{seed}", family, f"{family} ring", label,
                         lambda rng: convex_ring(n, rng))
                else:
                    make(f"g2-{family}-n{n}-s{seed}", family, f"{family} ring", label,
                         lambda rng: star_ring(n, rmin[family], rng))
    for bars in (12, 24, 48):
        for seed in range(3):
            label = f"histogram-{bars}-{seed}"
            make(f"g2-stairs-t{bars}-s{seed}", "rectilinear", "orthogonal staircase", label,
                 lambda rng: staircase_ring(bars, rng))
            make(f"g2-jittered-t{bars}-s{seed}", "near-rectilinear", "staircase with 0.05 jitter",
                 label + "-jit", lambda rng: jitter_ring(staircase_ring(bars, rng), 0.05, rng))
    for n in (16, 32, 64):
        for seed in range(3):
            label = f"parabola-{n}-{seed}"
            make(f"g2-parabola-n{n}-s{seed}", "near-collinear", "parabola arc", label,
                 lambda rng: parabola_ring(n, rng))
    for n in (16, 32):
        for seed in range(3):
            label = f"rotated-{n}-{seed}"
            make(f"g2-rotated-n{n}-s{seed}", "rotated", "3-4-5 rotation of a star ring", label,
                 lambda rng: rotate35(star_ring(n, 0.2, rng)))
    for n in (32, 64):
        for seed in range(2):
            label = f"scaled-{n}-{seed}"
            make(f"g2-scaledtiny-n{n}-s{seed}", "scale", "star ring scaled by 1e-06", label,
                 lambda rng: [(x * 1e-6, y * 1e-6) for x, y in star_ring(n, 0.2, rng)])
            make(f"g2-scaledhuge-n{n}-s{seed}", "scale", "star ring scaled by 1e+06", label,
                 lambda rng: [(x * 1e6, y * 1e6) for x, y in star_ring(n, 0.2, rng)])
    return cases


def all_cases(tier):
    cases = fixtures()
    if tier in ("stress", "all"):
        cases.extend(generated_cases("stress"))
    return cases


def select(cases, tier):
    if tier == "all":
        return cases
    return [c for c in cases if c["tier"] == tier]


# ---------------------------------------------------------------------------
# The rings command: assemble the corpus, validate it exactly, and write it out.
# ---------------------------------------------------------------------------

def cmd_rings(args):
    cases = select(all_cases(args.tier), args.tier)
    accepted, manifest = [], {"schema": "general-corpus-manifest-v1",
                               "generated_by": "tools/general_corpus.py",
                               "tier": args.tier, "cases": []}
    inventory = []
    for case in cases:
        record = {k: case[k] for k in ("id", "family", "tier", "scope", "vertices", "oracle",
                                       "provenance", "seed")}
        oracle = record.get("oracle")
        if oracle and oracle.get("area") is not None:
            oracle = dict(oracle)
            oracle["area"] = str(oracle["area"])  # an exact fraction, serialized
            record["oracle"] = oracle
        try:
            record["properties"] = properties(case["vertices"])
        except ValueError as e:
            record["properties"] = None
            record["validation_error"] = str(e)
        manifest["cases"].append(record)
        prop = record["properties"] or {}
        inventory.append({"id": case["id"], "family": case["family"], "tier": case["tier"],
                          "scope": case["scope"], "n": prop.get("n", ""), "reflex": prop.get("reflex", ""),
                          "collinear_triples": prop.get("collinear_triples", ""),
                          "in_scope": prop.get("in_scope", ""),
                          "oracle_area": "" if not case["oracle"] or case["oracle"].get("area") is None
                          else str(case["oracle"]["area"]), "seed": case["seed"] or ""})
        if case["scope"] == "accepted":
            if prop and not prop["in_scope"]:
                raise ValueError(f"{case['id']}: an accepted case has collinear triples")
            accepted.append(case)
    out_lines = []
    for case in accepted:
        out_lines.append(f"POLYGON {case['id']}")
        out_lines.append("RING " + " ".join(f"{x!r} {y!r}" for x, y in case["vertices"]))
    rings_text = "\n".join(out_lines) + ("\n" if out_lines else "")
    sys.stdout.write(rings_text)
    if args.output:
        outdir = Path(args.output)
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "general_rings.txt").write_text(rings_text)
        (outdir / "general_manifest.json").write_text(json.dumps(manifest, indent=2))
        with open(outdir / "inventory.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(inventory[0].keys()))
            w.writeheader()
            w.writerows(inventory)
        print(f"wrote {outdir / 'general_rings.txt'}, "
              f"{outdir / 'general_manifest.json'}, {outdir / 'inventory.csv'}", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------
# The check command: run the solver per case and verify everything.
# ---------------------------------------------------------------------------

def read_benchmark(path):
    rows = list(csv.DictReader(open(path)))
    return rows


def row_for(rows, part):
    for r in rows:
        if r["part"] == part:
            return r
    return None


def parse_rect(row):
    if not row or row["area"].strip() == "":
        return None
    return (float(row["area"]), [(float(row[f"x{i}"]), float(row[f"y{i}"])) for i in range(4)],
            row["type"])


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def cyclic_match(a, b, tol=1e-9):
    if len(a) != len(b):
        return False
    for k in range(len(b)):
        if all(close(x[0], y[0], tol) and close(x[1], y[1], tol) for x, y in zip(a, b[k:] + b[:k])):
            return True
    return False


def containment_ok(vertices, corners):
    """Independent check: every corner in or on the boundary of the polygon, and no
    rectangle side crosses a polygon edge in its relative interior (float, 1e-9 tolerance)."""
    n = len(vertices)
    inside = []
    for px, py in corners:
        crossings = 0
        for i in range(n):
            ax, ay = vertices[i]
            bx, by = vertices[(i + 1) % n]
            o = (bx - ax) * (py - ay) - (by - ay) * (px - ax)
            if abs(o) <= 1e-9 and min(ax, bx) - 1e-9 <= px <= max(ax, bx) + 1e-9 \
                    and min(ay, by) - 1e-9 <= py <= max(ay, by) + 1e-9:
                crossings = -1  # on the boundary
                break
            if (ay > py) != (by > py):
                xi = ax + (py - ay) * (bx - ax) / (by - ay)
                if px < xi:
                    crossings += 1
        inside.append(crossings != 0)
    if not all(inside):
        return False
    for k in range(4):
        a = corners[k]
        b = corners[(k + 1) % 4]
        for i in range(n):
            c = vertices[i]
            d = vertices[(i + 1) % n]
            # skip polygon edges that the rectangle side only touches at an endpoint
            if close(a[0], c[0]) and close(a[1], c[1]) or close(b[0], d[0]) and close(b[1], d[1]):
                continue
            if segments_meet_f(a, b, c, d):
                return False
    return True


def segments_meet_f(a, b, c, d):
    """True only when the open segments properly cross. Touching endpoints and overlapping
    the boundary are allowed (the rectangle may lie on the polygon's boundary), and the
    solver's corner prints carry about 1e-16 of noise, so near-zero orientations count as
    touches, not crossings."""
    def o(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    if any(max(min(a[k], b[k]), min(c[k], d[k])) >= min(max(a[k], b[k]), max(c[k], d[k]))
           for k in (0, 1)):
        return False
    ab = math.hypot(b[0] - a[0], b[1] - a[1])
    cd = math.hypot(d[0] - c[0], d[1] - c[1])
    tol = 1e-9 * max(ab, cd, 1.0) ** 2
    o1, o2, o3, o4 = o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b)
    return o1 * o2 < 0 and o3 * o4 < 0 and min(abs(o1), abs(o2), abs(o3), abs(o4)) > tol


def run_case(binary, case_dir, cid, vertices, timeout):
    rings = case_dir / (cid + ".txt")
    rings.write_text(f"POLYGON {cid}\nRING " + " ".join(f"{x!r} {y!r}" for x, y in vertices) + "\n")

    def run(extra):
        cmd = [str(binary), str(rings), "1"] + extra
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return None, "timeout"
        if proc.returncode != 0:
            return None, "exit " + str(proc.returncode)
        return proc.stdout, ""

    full_out, full_err = run([])
    pruned_out, pruned_err = run(["1"])
    return full_out, full_err, pruned_out, pruned_err


def cmd_check(args):
    manifest = json.load(open(Path(args.output) / "general_manifest.json"))
    cases = [c for c in manifest["cases"] if c["tier"] == args.tier or args.tier == "all"]
    case_dir = Path(args.output) / "cases"
    case_dir.mkdir(exist_ok=True)
    results = []
    for case in cases:
        cid = case["id"]
        if case["scope"] == "rejected":
            full_out, full_err, _, _ = run_case(args.binary, case_dir, cid, case["vertices"], args.timeout)
            rows = list(csv.DictReader(full_out.splitlines())) if full_out else []
            errors = [r for r in rows if r["part"] == "error"]
            expected = case.get("expected_error", "")
            ok = bool(errors) and expected in errors[0]["area"]
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "rejected", "outcome": "ok" if ok else "mismatch",
                            "full_area": "", "pruned_area": "", "agree": "", "oracle_ok": "",
                            "containment_ok": "", "seconds_full": "", "seconds_pruned": "",
                            "note": (errors[0]["area"][:80] if errors else full_err[:80])})
            print(f"{cid}: rejected {'ok' if ok else 'MISMATCH'}")
            continue
        full_out, full_err, pruned_out, pruned_err = run_case(args.binary, case_dir, cid,
                                                              case["vertices"], args.timeout)
        if full_err:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": full_err, "full_area": "",
                            "pruned_area": "", "agree": "", "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": full_err[:80]})
            print(f"{cid}: {full_err}")
            continue
        full_rows = list(csv.DictReader(full_out.splitlines()))
        pruned_rows = list(csv.DictReader(pruned_out.splitlines())) if pruned_out else []
        err_rows = [r for r in full_rows if r["part"] == "error"]
        if err_rows:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": "error", "full_area": "",
                            "pruned_area": "", "agree": "", "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "",
                            "note": err_rows[0]["area"][:120]})
            print(f"{cid}: error {err_rows[0]['area'][:60]}")
            continue
        full = parse_rect(row_for(full_rows, "total"))
        pruned = parse_rect(row_for(pruned_rows, "largest"))
        if not full or not pruned:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": "no result", "full_area": "",
                            "pruned_area": "", "agree": "", "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": "no total/largest row"})
            print(f"{cid}: no result")
            continue
        agree = close(full[0], pruned[0]) and full[2] == pruned[2] and cyclic_match(full[1], pruned[1])
        oracle = case["oracle"] or {}
        oracle_ok = "n/a"
        if oracle.get("area") is not None:
            target = float(Fraction(oracle["area"]))
            area_ok = close(full[0], target, 1e-9)
            corners_ok = False
            if oracle.get("corners"):
                analytic = [(float(x), float(y)) for x, y in oracle["corners"]]
                corners_ok = cyclic_match(full[1], analytic, 1e-6)
            elif oracle.get("ties"):
                for tied in oracle["ties"]:
                    if cyclic_match(full[1], [(float(x), float(y)) for x, y in tied], 1e-6):
                        corners_ok = True
                        break
            oracle_ok = "ok" if area_ok and corners_ok else "FAIL"
        contain = containment_ok(case["vertices"], full[1])
        outcome = "ok" if agree and oracle_ok != "FAIL" and contain else "mismatch"
        results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                        "scope": "accepted", "outcome": outcome, "full_area": f"{full[0]:.17g}",
                        "pruned_area": f"{pruned[0]:.17g}", "agree": agree, "oracle_ok": oracle_ok,
                        "containment_ok": contain,
                        "seconds_full": row_for(full_rows, "total")["seconds"],
                        "seconds_pruned": row_for(pruned_rows, "largest")["seconds"],
                        "note": full[2]})
        print(f"{cid}: {outcome} (area {full[0]:.17g}, type {full[2]}, agree {agree}, "
              f"oracle {oracle_ok}, containment {contain})")
    with open(Path(args.output) / "results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "family", "tier", "scope", "outcome", "full_area",
                                          "pruned_area", "agree", "oracle_ok", "containment_ok",
                                          "seconds_full", "seconds_pruned", "note"])
        w.writeheader()
        w.writerows(results)
    bad = [r for r in results if r["outcome"] not in ("ok",)]
    print(f"{len(results)} cases, {len(bad)} unexpected")
    return 1 if bad else 0


def main(argv=None):
    p = argparse.ArgumentParser(prog="general_corpus.py", description="Issue #86's general-purpose corpus")
    sub = p.add_subparsers(dest="cmd", required=True)
    rings = sub.add_parser("rings", help="assemble the corpus")
    rings.add_argument("--tier", choices=["smoke", "stress", "all"], default="smoke")
    rings.add_argument("--output", help="directory for the manifest, rings file and inventory")
    check = sub.add_parser("check", help="run the solver per case and verify")
    check.add_argument("binary", help="path to the built choi_benchmark")
    check.add_argument("output", help="directory written by the rings command")
    check.add_argument("--tier", choices=["smoke", "stress", "all"], default="smoke")
    check.add_argument("--timeout", type=float, default=120.0)
    args = p.parse_args(argv)
    if args.cmd == "rings":
        return cmd_rings(args)
    return cmd_check(args)


if __name__ == "__main__":
    sys.exit(main())