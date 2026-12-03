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
`general_manifest.json` (per-case provenance, seeds, properties, expected diagnostics and
exact rational oracles), and `inventory.csv`. Rejection cases carry ids starting with
`reject-` and are listed in the manifest only; they never enter the rings file.

The `check` command runs `choi_benchmark --check` once per case with a per-case timeout.
Inside C++, the solver verifies exact algebraic full/pruned agreement across the full tied
set, exact rational oracles, and exact rectangle geometry, area reconciliation and polygon
containment (`exact_valid`) for every returned optimum. In Python, the checker independently
validates every returned optimum's positive area consistency, rectangle geometry, scale- and
translation-invariant display containment (`verified` / `ambiguous` / `outside`), and
rejection diagnostics. Results are flushed to `results-<tier>.csv` after every case so
malformed rows or late failures never discard earlier outcomes.
"""
import argparse
import concurrent.futures
import csv
import json
import math
import os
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


def exact_fraction(value):
    """Exact Fraction for an int, Fraction, rational string, or binary64 float."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value)
    if isinstance(value, float):
        return Fraction.from_float(value)
    raise TypeError(f"unsupported rational value: {value!r}")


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
    straight = turns.count(0)
    return {"n": n, "reflex": sum(t * area2 < 0 for t in turns), "collinear_triples": triples,
            "straight_vertices": straight, "in_scope": straight == 0}


# ---------------------------------------------------------------------------
# Fixtures with analytic answers, and seeded generators.
# ---------------------------------------------------------------------------

def rotate35(ring):
    """Exact 3-4-5 similarity transform: (x, y) -> (3x - 4y, 4x + 3y).
    Preserves integer coordinates exactly in binary64 (no /5 rounding) and scales area by 25."""
    return [(3 * x - 4 * y, 4 * x + 3 * y) for x, y in ring]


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
    Analytic areas and corners are exact rationals verified directly inside the solver."""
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
        {"area": Fraction(250),
         "ties": [rotate35([(0, 0), (2, 0), (2, 5), (0, 5)]), rotate35([(0, 0), (5, 0), (5, 2), (0, 2)])],
         "limit": "the (3x-4y, 4x+3y) 3-4-5 similarity of the two tied wings; area scaled by 25"},
        "the L under exact integer 3-4-5 similarity (3x-4y, 4x+3y); tied wings of area 250")
    corridor_base = [(0, 0), (2, 0), (2, 0.8), (4, 0.9), (4, 0), (6, 0), (6, 2), (4, 2),
                     (4, 1.3), (2, 1.2), (2, 2), (0, 2)]
    corridor = jitter_ring(corridor_base, 0.05, random.Random("g1-corridor-jit"))
    add("g1-corridor", "narrow", "smoke", corridor,
        {"area": None,
         "limit": "no analytic oracle; the 0.3-0.5 wide passage admits nothing larger than a room, checked by exact full/pruned agreement and exact containment"},
        "two 2x2 rooms joined by a narrow slanted corridor, jittered to general position")
    add("g1-scale-tiny", "scale", "smoke",
        [(0, 0), (4e-9, 0), (4e-9, 3e-9), (0, 3e-9)],
        {"area": Fraction.from_float(4e-9) * Fraction.from_float(3e-9),
         "corners": [(0, 0), (4e-9, 0), (4e-9, 3e-9), (0, 3e-9)],
         "type": "F", "limit": "the 4x3 rectangle scaled by 1e-9"},
        "coordinate scale 1e-9; exact dyadic area near 12e-18")
    add("g1-scale-huge", "scale", "smoke",
        [(0, 0), (4e9, 0), (4e9, 3e9), (0, 3e9)],
        {"area": Fraction.from_float(4e9) * Fraction.from_float(3e9),
         "corners": [(0, 0), (4e9, 0), (4e9, 3e9), (0, 3e9)],
         "type": "F", "limit": "the 4x3 rectangle scaled by 1e9"},
        "coordinate scale 1e9; area 12e18")
    add("g1-near-collinear", "near-collinear", "smoke",
        [(0, 0), (2, 1e-9), (4, 0), (4, 3), (0, 3)],
        {"area": None, "limit": "no analytic oracle; checked by exact full/pruned agreement and exact containment"},
        "a nearly flat bottom edge: (0,0), (2,1e-9), (4,0) are nearly but not exactly collinear")
    add("g1-collinear", "collinear", "smoke",
        [(0, 0), (6, 0), (6, 4), (4, 4), (4, 2), (2, 2), (2, 6), (0, 6)],
        {"area": None, "limit": "no analytic oracle; non-consecutive collinear vertices (0,0), (2,2), (4,4) checked by exact full/pruned agreement and exact containment"},
        "explicit fixture; non-consecutive collinear vertices (0,0), (2,2), (4,4) accepted by the public solver")
    # Rejection cases: outside prs::SimplePolygon's input scope, labelled and kept apart.
    out.append({"id": "reject-g1-bowtie", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0], [4.0, 3.0]], "oracle": None,
                "expected_error": "zero area",
                "provenance": "explicit fixture; a degenerate self-intersecting ring", "seed": None})
    out.append({"id": "reject-g1-straight", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0.0, 0.0], [2.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]], "oracle": None,
                "expected_error": "collinear with its neighbours",
                "provenance": "explicit fixture; a 180-degree vertex at (2, 0)", "seed": None})
    return out


# ---------------------------------------------------------------------------
# Generated stress families: portable generators with fixed seeds.
# ---------------------------------------------------------------------------

def generated_cases(tier):
    cases = []

    def add(cid, family, vertices, note, seed):
        vertices = [[float(round(x, 12)), float(round(y, 12))] for x, y in vertices]
        cases.append({"id": cid, "family": family, "tier": tier, "scope": "accepted",
                      "vertices": vertices,
                      "oracle": {"area": None, "limit": "no analytic oracle; checked by exact full/pruned agreement and exact containment"},
                      "provenance": "portable generator: " + note, "seed": seed})

    def make(cid, family, note, label, build):
        """Build a ring and retry (deterministically, with a reseeded generator) until the
        exact validation finds no collinear triples, keeping generated stress baselines stable."""
        for attempt in range(200):
            use_label = label if attempt == 0 else f"{label}-r{attempt}"
            rng = random.Random(use_label)
            vertices = [(float(round(x, 12)), float(round(y, 12))) for x, y in build(rng)]
            try:
                prop = properties(vertices)
                if prop["in_scope"] and prop["collinear_triples"] == 0:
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
            make(f"g2-rotated-n{n}-s{seed}", "rotated", "3-4-5 similarity (3x-4y, 4x+3y) of a star ring", label,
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


def serialize_oracle(oracle):
    """Serialize exact rational areas and corners losslessly as exact fraction strings."""
    if not oracle:
        return oracle
    out = dict(oracle)
    if out.get("area") is not None:
        out["area"] = str(exact_fraction(out["area"]))
    if out.get("corners"):
        out["corners"] = [[str(exact_fraction(x)), str(exact_fraction(y))] for x, y in out["corners"]]
    if out.get("ties"):
        out["ties"] = [[[str(exact_fraction(x)), str(exact_fraction(y))] for x, y in tie]
                       for tie in out["ties"]]
    return out


# ---------------------------------------------------------------------------
# The rings command: assemble the corpus, validate it exactly, and write it out.
# ---------------------------------------------------------------------------

def assemble_cases(cases, tier):
    """Validate cases and build (accepted, manifest, inventory)."""
    accepted = []
    manifest = {"schema": "general-corpus-manifest-v1",
                "generated_by": "tools/general_corpus.py",
                "tier": tier, "cases": []}
    inventory = []
    for case in cases:
        record = {k: case[k] for k in ("id", "family", "tier", "scope", "vertices",
                                       "provenance", "seed")}
        record["oracle"] = serialize_oracle(case.get("oracle"))
        if case["scope"] == "rejected":
            expected = (case.get("expected_error") or "").strip()
            if not expected:
                raise ValueError(f"{case['id']}: rejected case must define a non-empty expected_error")
            record["expected_error"] = expected
        try:
            record["properties"] = properties(case["vertices"])
        except ValueError as e:
            record["properties"] = None
            record["validation_error"] = str(e)
        prop = record["properties"]
        if case["scope"] == "accepted":
            if prop is None:
                raise ValueError(f"{case['id']}: accepted case failed validation: {record['validation_error']}")
            if not prop["in_scope"]:
                raise ValueError(f"{case['id']}: an accepted case has straight-angle vertices")
            accepted.append(case)
        elif case["scope"] == "rejected":
            if prop is not None and prop["in_scope"]:
                raise ValueError(f"{case['id']}: rejected case unexpectedly validated as in scope")
        else:
            raise ValueError(f"{case['id']}: unknown scope {case['scope']!r}")
        manifest["cases"].append(record)
        prop_dict = prop or {}
        inventory.append({"id": case["id"], "family": case["family"], "tier": case["tier"],
                          "scope": case["scope"], "n": prop_dict.get("n", ""),
                          "reflex": prop_dict.get("reflex", ""),
                          "collinear_triples": prop_dict.get("collinear_triples", ""),
                          "in_scope": prop_dict.get("in_scope", ""),
                          "oracle_area": "" if not record["oracle"] or record["oracle"].get("area") is None
                          else str(record["oracle"]["area"]), "seed": case["seed"] or ""})
    return accepted, manifest, inventory


def cmd_rings(args):
    cases = select(all_cases(args.tier), args.tier)
    accepted, manifest, inventory = assemble_cases(cases, args.tier)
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
# Scale- and translation-invariant float comparisons & exact geometry checks.
# ---------------------------------------------------------------------------

REQUIRED_CHECK_COLUMNS = (
    "case", "n", "reflex", "part", "opt_index", "opt_count",
    "seconds_full", "seconds_pruned", "exact_agree", "exact_oracle", "exact_valid",
    "area", "x0", "y0", "x1", "y1", "x2", "y2", "x3", "y3", "type",
    "pruned_area", "px0", "py0", "px1", "py1", "px2", "py2", "px3", "py3", "pruned_type",
    "message",
)


def float_ulp(v):
    """One ULP of binary64 value v (Python 3.8 compatible)."""
    fv = float(v)
    if hasattr(math, "ulp"):
        return math.ulp(fv)
    return abs(fv) * sys.float_info.epsilon


def parse_finite_float(raw, field):
    s = (raw or "").strip()
    if not s:
        raise ValueError(f"missing float for {field}")
    v = float(s)
    if not math.isfinite(v):
        raise ValueError(f"non-finite float for {field}: {raw!r}")
    return v


def parse_rect(row, prefix=""):
    area_key = "area" if not prefix else f"{prefix}_area"
    type_key = "type" if not prefix else f"{prefix}_type"
    coord_prefix = "" if not prefix else "p"
    if not row:
        raise ValueError("empty row")
    area_raw = (row.get(area_key) or "").strip()
    if not area_raw:
        return None
    area = parse_finite_float(area_raw, area_key)
    corners = [(parse_finite_float(row.get(f"{coord_prefix}x{i}"), f"{coord_prefix}x{i}"),
                parse_finite_float(row.get(f"{coord_prefix}y{i}"), f"{coord_prefix}y{i}"))
               for i in range(4)]
    rtype = (row.get(type_key) or "").strip()
    if not rtype:
        raise ValueError(f"missing {type_key}")
    return (area, corners, rtype)


def close(a, b, tol=1e-9, abs_tol=0.0):
    """Relative comparison by default (abs_tol=0); never applies a 1.0 floor."""
    return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tol, abs_tol=abs_tol)


def span_scale(points):
    """Translation-invariant diameter scale max(dx, dy) across points."""
    if not points:
        return 0.0
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    return max(max(xs) - min(xs), max(ys) - min(ys))


def cyclic_match(a, b, tol=1e-9, scale=None):
    if len(a) != len(b):
        return False
    s = scale if scale is not None else max(span_scale(a), span_scale(b))
    ulp = max((float_ulp(v) for pt in list(a) + list(b) for v in pt), default=0.0)
    abs_tol = max(tol * s, 32.0 * ulp)
    for k in range(len(b)):
        if all(abs(x[0] - y[0]) <= abs_tol and abs(x[1] - y[1]) <= abs_tol
               for x, y in zip(a, b[k:] + b[:k])):
            return True
    return False


def rect_area(corners):
    """Positive area of the rectangle defined by corners (translation-invariant)."""
    if len(corners) != 4:
        return 0.0
    c0, c1, c2 = corners[0], corners[1], corners[2]
    e0x, e0y = c1[0] - c0[0], c1[1] - c0[1]
    e1x, e1y = c2[0] - c1[0], c2[1] - c1[1]
    return abs(e0x * e1y - e0y * e1x)


def is_positive_rectangle(corners, rel_tol=1e-6):
    """Check that the display corners form a non-degenerate, approximately rectangular quad."""
    if len(corners) != 4:
        return False
    if not all(math.isfinite(x) and math.isfinite(y) for x, y in corners):
        return False
    edges = [(corners[(i + 1) % 4][0] - corners[i][0],
              corners[(i + 1) % 4][1] - corners[i][1]) for i in range(4)]
    lens = [math.hypot(dx, dy) for dx, dy in edges]
    if any(length <= 0.0 or not math.isfinite(length) for length in lens):
        return False
    side_scale = max(lens)
    ulp = max((float_ulp(v) for pt in corners for v in pt), default=0.0)
    eff_tol = max(rel_tol, 64.0 * ulp / side_scale)
    if math.hypot(edges[0][0] + edges[2][0], edges[0][1] + edges[2][1]) > eff_tol * side_scale:
        return False
    if math.hypot(edges[1][0] + edges[3][0], edges[1][1] + edges[3][1]) > eff_tol * side_scale:
        return False
    signs = []
    for i in range(4):
        ax, ay = edges[i]
        bx, by = edges[(i + 1) % 4]
        la, lb = lens[i], lens[(i + 1) % 4]
        dot = ax * bx + ay * by
        cross = ax * by - ay * bx
        if abs(dot) > eff_tol * la * lb:
            return False
        # The rounding allowance relaxes the right-angle test, never the minimum turn.
        if not math.isfinite(cross) or abs(cross) <= rel_tol * la * lb:
            return False
        signs.append(1 if cross > 0 else -1)
    return len(set(signs)) == 1


def segments_meet_f(a, b, c, d, rel_tol=1e-9):
    """True when the open segments properly cross (scale- and translation-invariant;
    allows zero-width bbox overlap such as horizontal vs vertical crossings)."""
    # Translate by a so large translations do not inflate orientation noise.
    ox, oy = a
    a0 = (0.0, 0.0)
    b0 = (b[0] - ox, b[1] - oy)
    c0 = (c[0] - ox, c[1] - oy)
    d0 = (d[0] - ox, d[1] - oy)
    if any(max(min(a0[k], b0[k]), min(c0[k], d0[k])) > min(max(a0[k], b0[k]), max(c0[k], d0[k]))
           for k in (0, 1)):
        return False
    ab = math.hypot(b0[0], b0[1])
    cd = math.hypot(d0[0] - c0[0], d0[1] - c0[1])
    if ab == 0.0 or cd == 0.0:
        return False
    tol = rel_tol * ab * cd

    def o(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    o1, o2, o3, o4 = o(a0, b0, c0), o(a0, b0, d0), o(c0, d0, a0), o(c0, d0, b0)
    return o1 * o2 < 0 and o3 * o4 < 0 and min(abs(o1), abs(o2), abs(o3), abs(o4)) > tol


def _exact_point_strictly_inside_polygon(poly, point):
    """Exact Fraction odd-even ray casting; returns False on boundary or outside."""
    px, py = point
    n = len(poly)
    crossings = 0
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        if orient(a, b, point) == 0:
            if (min(a[0], b[0]) <= px <= max(a[0], b[0])
                    and min(a[1], b[1]) <= py <= max(a[1], b[1])):
                return False
        if (a[1] > py) != (b[1] > py):
            # Exact crossing test without division: (px - ax) * (by - ay) < (py - ay) * (bx - ax)
            dy = b[1] - a[1]
            lhs = (px - a[0]) * dy
            rhs = (py - a[1]) * (b[0] - a[0])
            if (dy > 0 and lhs < rhs) or (dy < 0 and lhs > rhs):
                crossings += 1
    return (crossings % 2) == 1


def _exact_segment_meets_open_quad(a, b, quad, margins):
    """Exact Fraction Liang-Barsky clip: whether closed segment ab intersects the open
    convex quad {p : orient(quad[k], quad[k+1], p) > margins[k] for k in 0..3}."""
    lo, hi = Fraction(0), Fraction(1)
    lo_open, hi_open = False, False
    dx, dy = b[0] - a[0], b[1] - a[1]
    for k in range(4):
        p = quad[k]
        q = quad[(k + 1) % 4]
        ex, ey = q[0] - p[0], q[1] - p[1]
        # f(t) = orient(p, q, a + t*(b - a)) - margins[k] = f0 + t * df > 0
        f0 = ex * (a[1] - p[1]) - ey * (a[0] - p[0]) - margins[k]
        df = ex * dy - ey * dx
        if df == 0:
            if f0 <= 0:
                return False
            continue
        t = -f0 / df
        if df > 0:
            if t > lo or (t == lo and not lo_open):
                lo, lo_open = t, True
        else:
            if t < hi or (t == hi and not hi_open):
                hi, hi_open = t, True
    return lo < hi or (lo == hi and not lo_open and not hi_open)


def containment_status(vertices, corners, corner_radius=None):
    """Classify rectangle containment in P using exact Fraction geometry on translated
    coordinates, returning one of:
      - "verified":  exact rectangle lies completely inside closed P (zero tolerance);
      - "ambiguous": center is strictly inside P and no polygon edge intrudes deeper than
                     the display-float rounding band `delta`, but an edge enters (0, delta];
      - "outside":   not a positive-area rectangle, center outside P, or an edge intrudes
                     deeper than `delta`.

    `corner_radius` overrides the rounding band `delta` (pass 0 for exact corners).
    """
    if not is_positive_rectangle(corners):
        return "outside"

    # Convert to exact Fractions and translate by c0 (strictly translation-invariant).
    c0x, c0y = exact_fraction(corners[0][0]), exact_fraction(corners[0][1])
    quad = [(exact_fraction(x) - c0x, exact_fraction(y) - c0y) for x, y in corners]
    poly = [(exact_fraction(x) - c0x, exact_fraction(y) - c0y) for x, y in vertices]
    if orient(quad[0], quad[1], quad[2]) < 0:
        quad = [quad[0], quad[3], quad[2], quad[1]]
    if any(orient(quad[k], quad[(k + 1) % 4], quad[(k + 2) % 4]) <= 0 for k in range(4)):
        return "outside"

    center = (sum(p[0] for p in quad) / 4, sum(p[1] for p in quad) / 4)
    if not _exact_point_strictly_inside_polygon(poly, center):
        return "outside"

    n = len(poly)
    zero_margins = (Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    if not any(_exact_segment_meets_open_quad(poly[i], poly[(i + 1) % n], quad, zero_margins)
               for i in range(n)):
        return "verified"

    if corner_radius is not None:
        delta = exact_fraction(corner_radius)
    else:
        ulp = max((float_ulp(float(v)) for pt in corners for v in pt), default=0.0)
        delta = Fraction.from_float(32.0 * ulp)
    if delta <= 0:
        return "outside"

    side_lens = [math.hypot(float(quad[(k + 1) % 4][0] - quad[k][0]),
                            float(quad[(k + 1) % 4][1] - quad[k][1])) for k in range(4)]
    min_side = min(side_lens)
    if float(delta) >= 0.25 * min_side:
        return "ambiguous"

    shrunk_margins = tuple(delta * Fraction.from_float(length) for length in side_lens)
    if any(_exact_segment_meets_open_quad(poly[i], poly[(i + 1) % n], quad, shrunk_margins)
           for i in range(n)):
        return "outside"
    return "ambiguous"


def containment_ok(vertices, corners, corner_radius=None):
    """Strict boolean containment check: True only when containment_status is 'verified'."""
    return containment_status(vertices, corners, corner_radius=corner_radius) == "verified"


# ---------------------------------------------------------------------------
# The check command: run choi_benchmark --check per case and verify everything.
# ---------------------------------------------------------------------------

def write_check_spec(path, case):
    lines = [
        f"POLYGON {case['id']}",
        "RING " + " ".join(f"{x!r} {y!r}" for x, y in case["vertices"]),
    ]
    oracle = case.get("oracle") or {}
    if case["scope"] == "accepted" and oracle.get("area") is not None:
        lines.append(f"ORACLE_AREA {exact_fraction(oracle['area'])}")
        if oracle.get("type"):
            lines.append(f"ORACLE_TYPE {oracle['type']}")
        corner_sets = []
        if oracle.get("corners"):
            corner_sets.append(oracle["corners"])
        elif oracle.get("ties"):
            corner_sets.extend(oracle["ties"])
        for cs in corner_sets:
            tokens = " ".join(f"{exact_fraction(x)} {exact_fraction(y)}" for x, y in cs)
            lines.append(f"ORACLE_CORNERS {tokens}")
    path.write_text("\n".join(lines) + "\n")


def run_check_case(binary, case_dir, case, timeout):
    spec = case_dir / (case["id"] + ".txt")
    write_check_spec(spec, case)
    cmd = [str(binary), "--check", str(spec)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, "timeout"
    if proc.returncode != 0:
        err = (proc.stderr or "").strip()
        return None, f"exit {proc.returncode}" + (f": {err[:80]}" if err else "")
    return proc.stdout, ""


def parse_check_csv(text):
    """Parse choi_benchmark --check CSV output with strict schema validation."""
    reader = csv.DictReader(text.splitlines())
    if not reader.fieldnames:
        raise ValueError("missing CSV header")
    missing = [col for col in REQUIRED_CHECK_COLUMNS if col not in reader.fieldnames]
    if missing:
        raise ValueError(f"missing CSV columns: {', '.join(missing[:5])}")
    rows = []
    for idx, row in enumerate(reader):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f"malformed column count at row {idx}")
        rows.append(row)
    return rows


def evaluate_case_output(case, out, run_err):
    """Evaluate one case's solver output, turning malformed rows into per-case failures."""
    cid = case["id"]

    def make_row(outcome, note="", full_area="", pruned_area="", opt_count="",
                 exact_agree="", exact_valid="", csv_agree="", area_ok="",
                 oracle_ok="", containment="", seconds_full="", seconds_pruned=""):
        return {
            "id": cid, "family": case["family"], "tier": case["tier"], "scope": case["scope"],
            "outcome": outcome, "opt_count": opt_count,
            "full_area": full_area, "pruned_area": pruned_area,
            "exact_agree": exact_agree, "exact_valid": exact_valid,
            "csv_agree": csv_agree, "area_ok": area_ok,
            "oracle_ok": oracle_ok, "containment_status": containment,
            "seconds_full": seconds_full, "seconds_pruned": seconds_pruned, "note": note[:120],
        }

    if run_err:
        return make_row(run_err, note=run_err)

    try:
        rows = parse_check_csv(out)
    except ValueError as e:
        return make_row("malformed", note=str(e))

    if not rows:
        return make_row("malformed", note="empty solver output")
    for row in rows:
        if row["case"] != cid:
            return make_row("malformed", note=f"expected case {cid!r}, got {row['case']!r}")
    if (case["scope"] == "rejected" or rows[0]["part"] == "error") and len(rows) != 1:
        return make_row("malformed", note="expected exactly one error row")

    if case["scope"] == "rejected":
        row = rows[0]
        expected = (case.get("expected_error") or "").strip()
        if not expected:
            return make_row("mismatch", note="missing expected_error in manifest")
        if row["part"] != "error":
            return make_row("mismatch", note=f"expected error row, got part={row['part']!r}")
        msg = row["message"]
        ok = expected in msg
        return make_row("ok" if ok else "mismatch", note=msg or "empty error message")

    if rows[0]["part"] == "error":
        return make_row("error", note=rows[0]["message"])

    try:
        if any(r["part"] != "check" for r in rows):
            raise ValueError("unexpected part value in check output")
        opt_count = int(rows[0]["opt_count"])
        if opt_count < 1:
            return make_row("no result", opt_count=opt_count, note="solver returned zero optima")
        if len(rows) != opt_count:
            raise ValueError(f"expected {opt_count} optimum rows, got {len(rows)}")
        for expected_idx, r in enumerate(rows):
            if int(r["opt_count"]) != opt_count or int(r["opt_index"]) != expected_idx:
                raise ValueError(f"inconsistent opt_index/opt_count at row {expected_idx}")
        seconds_full = parse_finite_float(rows[0]["seconds_full"], "seconds_full")
        seconds_pruned = parse_finite_float(rows[0]["seconds_pruned"], "seconds_pruned")

        parsed = []
        for idx, r in enumerate(rows):
            full = parse_rect(r, prefix="")
            pruned = parse_rect(r, prefix="pruned")
            if not full or not pruned:
                raise ValueError(f"missing rectangle fields at optimum {idx}")
            ea = r["exact_agree"].strip()
            ev = r["exact_valid"].strip()
            eo = r["exact_oracle"].strip()
            if ea not in ("true", "false") or ev not in ("true", "false") or eo not in ("ok", "FAIL", "n/a"):
                raise ValueError(f"invalid boolean/oracle flag at optimum {idx}")
            parsed.append((full, pruned, ea == "true", ev == "true", eo))
    except ValueError as e:
        return make_row("malformed", note=str(e))

    exact_agree = all(item[2] for item in parsed)
    exact_valid = all(item[3] for item in parsed)
    exact_oracle_vals = {item[4] for item in parsed}
    exact_oracle = next(iter(exact_oracle_vals)) if len(exact_oracle_vals) == 1 else "FAIL"

    poly_span = span_scale(case["vertices"])
    first_area = parsed[0][0][0]
    csv_agree_all = True
    area_ok_all = True
    statuses = []

    for full, pruned, _, _, _ in parsed:
        f_area, f_corners, f_type = full
        p_area, p_corners, p_type = pruned
        span = max(poly_span, span_scale(f_corners), span_scale(p_corners))

        # Positive reported area and independent reconciliation with corners' area.
        f_corner_area = rect_area(f_corners)
        p_corner_area = rect_area(p_corners)
        opt_area_ok = (
            f_area > 0.0 and p_area > 0.0
            and f_corner_area > 0.0 and p_corner_area > 0.0
            and close(f_area, f_corner_area, tol=1e-6)
            and close(p_area, p_corner_area, tol=1e-6)
            and close(f_area, first_area, tol=1e-9)
        )
        area_ok_all = area_ok_all and opt_area_ok

        opt_csv_agree = (
            close(f_area, p_area, tol=1e-9)
            and f_type == p_type
            and cyclic_match(f_corners, p_corners, tol=1e-9, scale=span)
        )
        csv_agree_all = csv_agree_all and opt_csv_agree

        # Independent display-geometry classification for every returned optimum.
        statuses.append(containment_status(case["vertices"], f_corners))

    if "outside" in statuses:
        overall_containment = "outside"
    elif all(s == "verified" for s in statuses):
        overall_containment = "verified"
    else:
        overall_containment = "ambiguous"

    oracle = case.get("oracle") or {}
    if oracle.get("area") is not None:
        target_area = float(exact_fraction(oracle["area"]))
        csv_area_ok = all(close(full[0], target_area, tol=1e-9) for full, _, _, _, _ in parsed)
        csv_type_ok = not oracle.get("type") or parsed[0][0][2] == oracle["type"]
        want_sets = []
        if oracle.get("corners"):
            want_sets = [[(float(exact_fraction(x)), float(exact_fraction(y)))
                          for x, y in oracle["corners"]]]
        elif oracle.get("ties"):
            want_sets = [[(float(exact_fraction(x)), float(exact_fraction(y)))
                          for x, y in tie] for tie in oracle["ties"]]
        if want_sets:
            # Every expected tie must match a distinct returned optimum (1-to-1).
            csv_corners_ok = len(parsed) == len(want_sets)
            if csv_corners_ok:
                used = set()
                for full, _, _, _, _ in parsed:
                    span = max(poly_span, span_scale(full[1]))
                    matched = None
                    for idx, want in enumerate(want_sets):
                        if idx not in used and cyclic_match(full[1], want, tol=1e-6, scale=span):
                            matched = idx
                            break
                    if matched is None:
                        csv_corners_ok = False
                        break
                    used.add(matched)
        else:
            csv_corners_ok = True
        oracle_ok = "ok" if (exact_oracle == "ok" and csv_area_ok and csv_type_ok and csv_corners_ok) else "FAIL"
    else:
        oracle_ok = "n/a"

    # Ambiguous display rounding is accepted only when C++ exact geometry proved exact_valid.
    containment_pass = (overall_containment != "outside") and exact_valid
    ok = exact_agree and exact_valid and csv_agree_all and area_ok_all and oracle_ok != "FAIL" and containment_pass
    return make_row(
        "ok" if ok else "mismatch",
        note=parsed[0][0][2],
        full_area=f"{parsed[0][0][0]:.17g}",
        pruned_area=f"{parsed[0][1][0]:.17g}",
        opt_count=opt_count,
        exact_agree=exact_agree,
        exact_valid=exact_valid,
        csv_agree=csv_agree_all,
        area_ok=area_ok_all,
        oracle_ok=oracle_ok,
        containment=overall_containment,
        seconds_full=f"{seconds_full:.6f}",
        seconds_pruned=f"{seconds_pruned:.6f}",
    )


RESULT_FIELDS = [
    "id", "family", "tier", "scope", "outcome", "opt_count",
    "full_area", "pruned_area", "exact_agree", "exact_valid", "csv_agree", "area_ok",
    "oracle_ok", "containment_status", "seconds_full", "seconds_pruned", "note",
]

SCOPE_POLICIES = ("current", "general-position")


def apply_scope_policy(case, scope_policy="current"):
    """Return case adjusted for scope_policy ('current' or pre-#98 'general-position')."""
    if scope_policy not in SCOPE_POLICIES:
        raise ValueError(f"unknown scope policy {scope_policy!r} (expected one of {SCOPE_POLICIES})")
    if scope_policy == "general-position" and case.get("scope") == "accepted":
        props = case.get("properties") or {}
        if int(props.get("collinear_triples", 0) or 0) > 0:
            updated = dict(case)
            updated["scope"] = "rejected"
            updated["expected_error"] = "collinear"
            return updated
    return case


def cmd_check(args):
    manifest_path = Path(args.output) / "general_manifest.json"
    with open(manifest_path) as mf:
        manifest = json.load(mf)
    scope_policy = getattr(args, "scope_policy", "current")
    cases = [
        apply_scope_policy(c, scope_policy)
        for c in manifest["cases"]
        if c["tier"] == args.tier or args.tier == "all"
    ]
    if not cases:
        print(f"error: no cases matching tier {args.tier!r} in {manifest_path}", file=sys.stderr)
        return 1
    jobs = args.jobs
    if jobs == 0:
        jobs = os.cpu_count() or 1
    if jobs < 1:
        print(f"error: --jobs must be >= 0 (got {jobs})", file=sys.stderr)
        return 1
    case_dir = Path(args.output) / "cases"
    case_dir.mkdir(exist_ok=True)
    results_path = Path(args.results) if args.results else Path(args.output) / f"results-{args.tier}.csv"
    results_path.parent.mkdir(parents=True, exist_ok=True)

    def run_one(case):
        out, run_err = run_check_case(args.binary, case_dir, case, args.timeout)
        return case, evaluate_case_output(case, out, run_err)

    total = 0
    unexpected = 0
    with open(results_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=RESULT_FIELDS)
        writer.writeheader()
        f.flush()

        def record(case, rec):
            nonlocal total, unexpected
            writer.writerow(rec)
            f.flush()
            total += 1
            if rec["outcome"] != "ok":
                unexpected += 1
            if case["scope"] == "rejected":
                print(f"{rec['id']}: rejected {rec['outcome']} ({rec['note']})")
            else:
                print(f"{rec['id']}: {rec['outcome']} (optima {rec['opt_count']}, area {rec['full_area']}, "
                      f"type {rec['note']}, exact_agree {rec['exact_agree']}, exact_valid {rec['exact_valid']}, "
                      f"area_ok {rec['area_ok']}, oracle {rec['oracle_ok']}, containment {rec['containment_status']})")

        if jobs == 1 or len(cases) <= 1:
            for case in cases:
                record(*run_one(case))
        else:
            # Run cases concurrently while flushing rows in deterministic manifest order
            # as soon as each contiguous prefix completes.
            ready = {}
            next_idx = 0
            with concurrent.futures.ThreadPoolExecutor(max_workers=min(jobs, len(cases))) as pool:
                futures = {pool.submit(run_one, case): idx for idx, case in enumerate(cases)}
                for fut in concurrent.futures.as_completed(futures):
                    idx = futures[fut]
                    ready[idx] = fut.result()
                    while next_idx in ready:
                        record(*ready.pop(next_idx))
                        next_idx += 1
    print(f"{total} cases, {unexpected} unexpected -> {results_path}")
    return 1 if unexpected else 0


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
    check.add_argument("--scope-policy", choices=SCOPE_POLICIES, default="current",
                       help="inputs the solver is expected to accept: 'current' (post-#98) or 'general-position' (pre-#98)")
    check.add_argument("--timeout", type=float, default=120.0)
    check.add_argument(
        "--jobs",
        type=int,
        default=1,
        help=(
            "concurrent check worker processes (default: 1; 0: CPU count); "
            "concurrent workers share CPUs, so allow extra --timeout headroom on the stress tier"
        ),
    )
    check.add_argument("--results", help="override output CSV path (default: <output>/results-<tier>.csv)")
    args = p.parse_args(argv)
    if args.cmd == "rings":
        return cmd_rings(args)
    return cmd_check(args)


if __name__ == "__main__":
    sys.exit(main())
