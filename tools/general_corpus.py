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
Exact full/pruned agreement and exact rational oracle verification run inside the C++ solver
over exact algebraic numbers; Python additionally runs scale-aware checks on the display CSV
and an independent geometric containment and rectangle-validity check, and confirms every
rejection case produces its expected diagnostic. Outcomes are written to
`results-<tier>.csv` by default (override with `--results`).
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
    return {"n": n, "reflex": sum(t * area2 < 0 for t in turns), "collinear_triples": triples,
            "straight_vertices": turns.count(0), "in_scope": triples == 0}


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
         "limit": "no analytic oracle; the 0.3-0.5 wide passage admits nothing larger than a room, checked by exact full/pruned agreement and containment"},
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
        {"area": None, "limit": "no analytic oracle; checked by exact full/pruned agreement and containment"},
        "a nearly flat bottom edge: (0,0), (2,1e-9), (4,0) are nearly but not exactly collinear")
    # Rejection cases: outside the solver's input scope, labelled and kept apart.
    out.append({"id": "reject-g1-bowtie", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0], [4.0, 3.0]], "oracle": None,
                "expected_error": "zero area",
                "provenance": "explicit fixture; a degenerate self-intersecting ring", "seed": None})
    out.append({"id": "reject-g1-collinear", "family": "reject", "tier": "smoke", "scope": "rejected",
                "vertices": [[0.0, 0.0], [6.0, 0.0], [6.0, 4.0], [4.0, 4.0], [4.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]],
                "oracle": None, "expected_error": "general position",
                "provenance": "explicit fixture; (0,0), (2,2), (4,4) are collinear", "seed": None})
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
                      "oracle": {"area": None, "limit": "no analytic oracle; checked by exact full/pruned agreement and containment"},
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
                raise ValueError(f"{case['id']}: an accepted case has collinear triples")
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
# Scale-aware float comparisons and independent geometry checks.
# ---------------------------------------------------------------------------

def parse_rect(row, prefix=""):
    area_key = "area" if not prefix else f"{prefix}_area"
    type_key = "type" if not prefix else f"{prefix}_type"
    coord_prefix = "" if not prefix else "p"
    if not row or row.get(area_key, "").strip() == "":
        return None
    return (float(row[area_key]),
            [(float(row[f"{coord_prefix}x{i}"]), float(row[f"{coord_prefix}y{i}"])) for i in range(4)],
            row[type_key])


def close(a, b, tol=1e-9, abs_tol=0.0):
    """Relative comparison by default (abs_tol=0); never applies a 1.0 floor."""
    return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tol, abs_tol=abs_tol)


def coord_scale(points):
    return max((max(abs(x), abs(y)) for x, y in points), default=0.0)


def cyclic_match(a, b, tol=1e-9, scale=None):
    if len(a) != len(b):
        return False
    s = scale if scale is not None else max(coord_scale(a), coord_scale(b))
    abs_tol = tol * s
    for k in range(len(b)):
        if all(close(x[0], y[0], tol, abs_tol) and close(x[1], y[1], tol, abs_tol)
               for x, y in zip(a, b[k:] + b[:k])):
            return True
    return False


def is_positive_rectangle(corners, rel_tol=1e-6):
    """Verify corners form a non-degenerate, positive-area rectangle (scale-invariant)."""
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
    # Opposite edges must be equal and opposite.
    if math.hypot(edges[0][0] + edges[2][0], edges[0][1] + edges[2][1]) > rel_tol * side_scale:
        return False
    if math.hypot(edges[1][0] + edges[3][0], edges[1][1] + edges[3][1]) > rel_tol * side_scale:
        return False
    # Adjacent edges must be perpendicular and consistently oriented (positive area).
    signs = []
    for i in range(4):
        ax, ay = edges[i]
        bx, by = edges[(i + 1) % 4]
        la, lb = lens[i], lens[(i + 1) % 4]
        dot = ax * bx + ay * by
        cross = ax * by - ay * bx
        if abs(dot) > rel_tol * la * lb:
            return False
        if abs(cross) <= rel_tol * la * lb:
            return False
        signs.append(1 if cross > 0 else -1)
    return len(set(signs)) == 1


def point_in_polygon_f(vertices, point, tol):
    """True if point is inside (odd-even parity) or within tol of the boundary of vertices."""
    px, py = point
    n = len(vertices)
    crossings = 0
    for i in range(n):
        ax, ay = vertices[i]
        bx, by = vertices[(i + 1) % n]
        dx, dy = bx - ax, by - ay
        edge_len = math.hypot(dx, dy)
        if edge_len > 0.0:
            cross = dx * (py - ay) - dy * (px - ax)
            if (abs(cross) <= tol * edge_len
                    and min(ax, bx) - tol <= px <= max(ax, bx) + tol
                    and min(ay, by) - tol <= py <= max(ay, by) + tol):
                return True
        if (ay > py) != (by > py):
            xi = ax + (py - ay) * (bx - ax) / (by - ay)
            if px < xi:
                crossings += 1
    return (crossings % 2) == 1


def segments_meet_f(a, b, c, d, rel_tol=1e-9):
    """True when the open segments properly cross (scale-aware; allows zero-width bbox overlap)."""
    def o(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    if any(max(min(a[k], b[k]), min(c[k], d[k])) > min(max(a[k], b[k]), max(c[k], d[k]))
           for k in (0, 1)):
        return False
    ab = math.hypot(b[0] - a[0], b[1] - a[1])
    cd = math.hypot(d[0] - c[0], d[1] - c[1])
    if ab == 0.0 or cd == 0.0:
        return False
    tol = rel_tol * ab * cd
    o1, o2, o3, o4 = o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b)
    return o1 * o2 < 0 and o3 * o4 < 0 and min(abs(o1), abs(o2), abs(o3), abs(o4)) > tol


def _segment_meets_open_box(a, b, lo_x, hi_x, lo_y, hi_y):
    """Liang-Barsky test: whether closed segment ab intersects open box (lo_x, hi_x) x (lo_y, hi_y)."""
    lo, hi = 0.0, 1.0
    lo_open, hi_open = False, False
    dx, dy = b[0] - a[0], b[1] - a[1]
    for p0, d, lim, upper in ((a[0], dx, lo_x, False), (a[0], dx, hi_x, True),
                              (a[1], dy, lo_y, False), (a[1], dy, hi_y, True)):
        if d == 0.0:
            if not (p0 < lim if upper else p0 > lim):
                return False
            continue
        t = (lim - p0) / d
        if upper == (d > 0.0):
            if t < hi or (t == hi and not hi_open):
                hi, hi_open = t, True
        else:
            if t > lo or (t == lo and not lo_open):
                lo, lo_open = t, True
    return lo < hi or (lo == hi and not lo_open and not hi_open)


def containment_ok(vertices, corners, rel_tol=1e-7):
    """Independent check: corners form a positive-area rectangle, corners/midpoints/center
    lie in the polygon (odd-even parity, scale-aware boundary tolerance), no polygon edge
    properly crosses a rectangle side, and no polygon edge enters the shrunken open box."""
    if not is_positive_rectangle(corners):
        return False
    c0, c1, c2, c3 = corners
    e0 = (c1[0] - c0[0], c1[1] - c0[1])
    e1 = (c2[0] - c1[0], c2[1] - c1[1])
    w = math.hypot(e0[0], e0[1])
    h = math.hypot(e1[0], e1[1])
    scale = max(coord_scale(vertices), coord_scale(corners), w, h)
    tol = rel_tol * scale

    center = (0.25 * sum(p[0] for p in corners), 0.25 * sum(p[1] for p in corners))
    midpoints = [((corners[k][0] + corners[(k + 1) % 4][0]) * 0.5,
                  (corners[k][1] + corners[(k + 1) % 4][1]) * 0.5) for k in range(4)]
    for pt in list(corners) + midpoints + [center]:
        if not point_in_polygon_f(vertices, pt, tol):
            return False

    n = len(vertices)
    for k in range(4):
        a = corners[k]
        b = corners[(k + 1) % 4]
        for i in range(n):
            c = vertices[i]
            d = vertices[(i + 1) % n]
            if segments_meet_f(a, b, c, d):
                return False

    # Transform polygon into the rectangle's orthonormal frame [0, w] x [0, h] and verify
    # no polygon edge enters the shrunken open interior (eps, w - eps) x (eps, h - eps).
    ux, uy = e0[0] / w, e0[1] / w
    vx, vy = e1[0] / h, e1[1] / h
    local = [((px - c0[0]) * ux + (py - c0[1]) * uy,
              (px - c0[0]) * vx + (py - c0[1]) * vy) for px, py in vertices]
    eps = min(tol, 0.25 * min(w, h))
    for i in range(n):
        if _segment_meets_open_box(local[i], local[(i + 1) % n], eps, w - eps, eps, h - eps):
            return False
    return True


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


def cmd_check(args):
    manifest_path = Path(args.output) / "general_manifest.json"
    manifest = json.load(open(manifest_path))
    cases = [c for c in manifest["cases"] if c["tier"] == args.tier or args.tier == "all"]
    if not cases:
        print(f"error: no cases matching tier {args.tier!r} in {manifest_path}", file=sys.stderr)
        return 1
    case_dir = Path(args.output) / "cases"
    case_dir.mkdir(exist_ok=True)
    results_path = Path(args.results) if args.results else Path(args.output) / f"results-{args.tier}.csv"
    results = []
    for case in cases:
        cid = case["id"]
        out, run_err = run_check_case(args.binary, case_dir, case, args.timeout)
        if run_err:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": case["scope"], "outcome": run_err, "full_area": "",
                            "pruned_area": "", "exact_agree": "", "csv_agree": "",
                            "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": run_err[:120]})
            print(f"{cid}: {run_err}")
            continue
        rows = list(csv.DictReader(out.splitlines()))
        row = rows[0] if rows else None

        if case["scope"] == "rejected":
            expected = (case.get("expected_error") or "").strip()
            msg = row["message"] if row and row.get("part") == "error" else ""
            if not expected:
                ok = False
                note = "missing expected_error in manifest"
            else:
                ok = bool(row and row.get("part") == "error" and expected in msg)
                note = msg[:120] if msg else "no error row"
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "rejected", "outcome": "ok" if ok else "mismatch",
                            "full_area": "", "pruned_area": "", "exact_agree": "", "csv_agree": "",
                            "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": note})
            print(f"{cid}: rejected {'ok' if ok else 'MISMATCH'} ({note})")
            continue

        if not row:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": "no result", "full_area": "",
                            "pruned_area": "", "exact_agree": "", "csv_agree": "",
                            "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": "empty solver output"})
            print(f"{cid}: no result")
            continue
        if row.get("part") == "error":
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": "error", "full_area": "",
                            "pruned_area": "", "exact_agree": "", "csv_agree": "",
                            "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "",
                            "note": row.get("message", "")[:120]})
            print(f"{cid}: error {row.get('message', '')[:80]}")
            continue

        full = parse_rect(row, prefix="")
        pruned = parse_rect(row, prefix="pruned")
        if not full or not pruned:
            results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                            "scope": "accepted", "outcome": "no result", "full_area": "",
                            "pruned_area": "", "exact_agree": "", "csv_agree": "",
                            "oracle_ok": "", "containment_ok": "",
                            "seconds_full": "", "seconds_pruned": "", "note": "missing rectangle fields"})
            print(f"{cid}: no result")
            continue

        exact_agree = row.get("exact_agree") == "true"
        exact_oracle = row.get("exact_oracle", "n/a")
        scale = max(coord_scale(case["vertices"]), coord_scale(full[1]), coord_scale(pruned[1]))
        csv_agree = (close(full[0], pruned[0], tol=1e-9)
                     and full[2] == pruned[2]
                     and cyclic_match(full[1], pruned[1], tol=1e-9, scale=scale))

        oracle = case.get("oracle") or {}
        if oracle.get("area") is not None:
            target_area = float(exact_fraction(oracle["area"]))
            csv_area_ok = close(full[0], target_area, tol=1e-9)
            csv_type_ok = not oracle.get("type") or full[2] == oracle["type"]
            csv_corners_ok = False
            if oracle.get("corners"):
                analytic = [(float(exact_fraction(x)), float(exact_fraction(y)))
                            for x, y in oracle["corners"]]
                csv_corners_ok = cyclic_match(full[1], analytic, tol=1e-6, scale=scale)
            elif oracle.get("ties"):
                for tied in oracle["ties"]:
                    analytic = [(float(exact_fraction(x)), float(exact_fraction(y)))
                                for x, y in tied]
                    if cyclic_match(full[1], analytic, tol=1e-6, scale=scale):
                        csv_corners_ok = True
                        break
            else:
                csv_corners_ok = True
            oracle_ok = "ok" if (exact_oracle == "ok" and csv_area_ok and csv_type_ok and csv_corners_ok) else "FAIL"
        else:
            oracle_ok = "n/a"

        contain = containment_ok(case["vertices"], full[1])
        outcome = "ok" if (exact_agree and csv_agree and oracle_ok != "FAIL" and contain) else "mismatch"
        results.append({"id": cid, "family": case["family"], "tier": case["tier"],
                        "scope": "accepted", "outcome": outcome,
                        "full_area": f"{full[0]:.17g}", "pruned_area": f"{pruned[0]:.17g}",
                        "exact_agree": exact_agree, "csv_agree": csv_agree,
                        "oracle_ok": oracle_ok, "containment_ok": contain,
                        "seconds_full": row["seconds_full"], "seconds_pruned": row["seconds_pruned"],
                        "note": full[2]})
        print(f"{cid}: {outcome} (area {full[0]:.17g}, type {full[2]}, exact_agree {exact_agree}, "
              f"csv_agree {csv_agree}, oracle {oracle_ok}, containment {contain})")

    results_path.parent.mkdir(parents=True, exist_ok=True)
    with open(results_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "family", "tier", "scope", "outcome", "full_area",
                                          "pruned_area", "exact_agree", "csv_agree", "oracle_ok",
                                          "containment_ok", "seconds_full", "seconds_pruned", "note"])
        w.writeheader()
        w.writerows(results)
    bad = [r for r in results if r["outcome"] != "ok"]
    print(f"{len(results)} cases, {len(bad)} unexpected -> {results_path}")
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
    check.add_argument("--results", help="override output CSV path (default: <output>/results-<tier>.csv)")
    args = p.parse_args(argv)
    if args.cmd == "rings":
        return cmd_rings(args)
    return cmd_check(args)


if __name__ == "__main__":
    sys.exit(main())
