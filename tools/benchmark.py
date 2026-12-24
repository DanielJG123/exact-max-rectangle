"""Benchmark this library: generate polygons, time the library per type, summarise, and compare
with ProjectMIR's recorded exact runs.

    python tools/benchmark.py rings --family star --sizes 8 16 32 --seeds 3 > rings.txt
    python tools/benchmark.py rings --corpus <corpus.json> > corpus_rings.txt
    python tools/benchmark.py run <choi_benchmark> rings.txt --repeats 3 > results.csv
    python tools/benchmark.py run <choi_benchmark> rings.txt --threads 4 > pruned.csv
    python tools/benchmark.py summary results.csv
    python tools/benchmark.py projectmir results.csv <combined.jsonl>

Rings files use the format of tools/compare_projectmir_results.py ("POLYGON <name>",
"RING x0 y0 ..."). Generated polygons are random star-shaped polygons (n >= 4; one vertex at a
random angle in each of n equal sectors around the origin, random radii), simple by
construction and in general
position with probability 1; coordinates are rounded to 9 decimals and written exactly.
Families:
  star   radii in [0.2, 1]      (moderately reflex)
  spiky  radii in [0.05, 1]     (deep notches, many reflex vertices)
  mild   radii in [0.6, 1]      (close to convex)
  notched  a convex polygon with k notches at a fixed n (issue #156): --notches k... --depths
         d01 (1% of the diameter) d10 (10%); IDs notched-n<n>-k<k>-<depth>-s<seed>
Corpus polygons with collinear vertex triples are skipped (outside this library's scope).

The results CSV is choi_benchmark's: one row per polygon and part (a type, "setup",
"total"), times in seconds (the minimum over the repeats). With --threads, only the pruned
largest() is timed, on that many threads (0: all), as the part "largest".
"""

import argparse
import csv
import json
import math
import os
import random
import statistics
import subprocess
import sys

FAMILIES = {"star": 0.2, "spiky": 0.05, "mild": 0.6}
# The notched family (issue #156): k reflex vertices at a fixed n, notch depth as a fraction of
# the diameter (case IDs notched-n<n>-k<k>-d<depth in hundredths>-s<seed>).
NOTCH_DEPTHS = {"d01": 0.01, "d10": 0.10}


def star_ring(n, rmin, rng):
    # One angle in each of n equal sectors (away from the sector ends): consecutive angles
    # differ by less than 4 pi / n <= pi (n >= 4), so the origin sees every edge and the
    # polygon is simple.
    angles = [(i + rng.uniform(0.1, 0.9)) * 2 * math.pi / n for i in range(n)]
    return [(round(r * math.cos(a), 9), round(r * math.sin(a), 9))
            for a, r in ((a, rng.uniform(rmin, 1.0)) for a in angles)]


def _cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _segments_cross(p1, p2, q1, q2):
    """Closed segments p1p2 and q1q2 meet (exact on Fractions)."""
    d1, d2 = _cross(q1, q2, p1), _cross(q1, q2, p2)
    d3, d4 = _cross(p1, p2, q1), _cross(p1, p2, q2)
    if ((d1 > 0) != (d2 > 0)) and d1 != 0 and d2 != 0 and ((d3 > 0) != (d4 > 0)) and d3 != 0 and d4 != 0:
        return True

    def on(a, b, c):  # c on the closed segment ab, given collinear
        return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])

    return ((d1 == 0 and on(q1, q2, p1)) or (d2 == 0 and on(q1, q2, p2)) or
            (d3 == 0 and on(p1, p2, q1)) or (d4 == 0 and on(p1, p2, q2)))


def ring_problems(ring, k):
    """Why `ring` is not a valid notched polygon with k reflex vertices: [] when it is simple
    and counterclockwise, has exactly k reflex vertices and no three consecutive collinear
    vertices. Exact, on the binary64 values the solver reads (choi_benchmark parses RING
    coordinates with strtod)."""
    from fractions import Fraction
    pts = [(Fraction(float(x)), Fraction(float(y))) for x, y in ring]
    n = len(pts)
    problems = []
    area2 = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n))
    if area2 <= 0:
        problems.append("not counterclockwise")
    turns = [_cross(pts[i - 1], pts[i], pts[(i + 1) % n]) for i in range(n)]
    if any(t == 0 for t in turns):
        problems.append("three consecutive collinear vertices")
    reflex = sum(1 for t in turns if t < 0)
    if reflex != k:
        problems.append(f"{reflex} reflex vertices, not {k}")
    for i in range(n):
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue  # adjacent through the closing edge
            if _segments_cross(pts[i], pts[(i + 1) % n], pts[j], pts[(j + 1) % n]):
                problems.append(f"edges {i} and {j} meet")
                return problems
    return problems


def notched_ring(n, k, depth, rng):
    """A convex polygon with n - 2k vertices on the unit circle (one per sector, as star_ring
    with radius 1), with a notch cut at k distinct vertices V: V is replaced by a point on each
    incident edge, depth * diameter from V (at most 0.4 of the edge), and between them a point
    R moved inwards from their midpoint by the same distance. R is reflex; the others stay
    convex. Retries until ring_problems finds none."""
    m = n - 2 * k
    if k < 0 or m < 3:
        raise ValueError(f"notched: need n - 2k >= 3, got n={n}, k={k}")
    diameter = 2.0
    for _attempt in range(1000):
        angles = [(i + rng.uniform(0.1, 0.9)) * 2 * math.pi / m for i in range(m)]
        base = [(math.cos(a), math.sin(a)) for a in angles]
        notched = set(rng.sample(range(m), k))
        ring = []
        for i, v in enumerate(base):
            if i not in notched:
                ring.append(v)
                continue
            prev, nxt = base[i - 1], base[(i + 1) % m]
            pts = []
            for w in (prev, nxt):
                edge = math.dist(v, w)
                f = min(depth * diameter, 0.4 * edge) / edge
                pts.append((v[0] + f * (w[0] - v[0]), v[1] + f * (w[1] - v[1])))
            mid = ((pts[0][0] + pts[1][0]) / 2, (pts[0][1] + pts[1][1]) / 2)
            r = math.hypot(*mid)
            inward = min(depth * diameter, 0.5 * r)
            R = (mid[0] * (1 - inward / r), mid[1] * (1 - inward / r))
            ring.extend([pts[0], R, pts[1]])
        ring = [(round(x, 9), round(y, 9)) for x, y in ring]
        if not ring_problems(ring, k):
            return ring
    raise RuntimeError(f"notched: no valid ring for n={n}, k={k}, depth={depth}")


def cmd_rings(args):
    if args.corpus:
        for case in json.load(open(args.corpus))["cases"]:
            if case["properties"]["collinear_triples"]:
                continue
            print(f"POLYGON {case['id']}")
            print("RING " + " ".join(f"{x!r} {y!r}" for x, y in case["vertices"]))
        return 0
    if args.family == "notched":
        for n in args.sizes:
            for k in args.notches:
                if n - 2 * k < 3:
                    continue
                for dname in args.depths:
                    for seed in range(args.seeds):
                        name = f"notched-n{n}-k{k}-{dname}-s{seed}"
                        ring = notched_ring(n, k, NOTCH_DEPTHS[dname], random.Random(name))
                        print(f"POLYGON {name}")
                        print("RING " + " ".join(f"{x!r} {y!r}" for x, y in ring))
        return 0
    rmin = FAMILIES[args.family]
    for n in args.sizes:
        for seed in range(args.seeds):
            rng = random.Random(f"{args.family}-{n}-{seed}")
            ring = star_ring(n, rmin, rng)
            print(f"POLYGON {args.family}-n{n}-s{seed}")
            print("RING " + " ".join(f"{x!r} {y!r}" for x, y in ring))
    return 0


def translated_rings(text, offsets, grid_bits=20):
    """The polygons of a rings file translated by (o, o) for each offset o (issue #156).
    Coordinates are first snapped to multiples of 2^-grid_bits (with |x| < 2^11, as for these
    families), so that x + o, for |o| < 2^31, is exact in binary64: every translate is exactly
    the snapped polygon moved by o, the exact areas must agree, and only the coordinates'
    magnitude changes. IDs get the suffix -o<offset> (for example -o1e6)."""
    from fractions import Fraction
    scale = 1 << grid_bits
    out = []
    name = None
    for line in text.splitlines():
        if line.startswith("POLYGON "):
            name = line.split(None, 1)[1].strip()
        elif line.startswith("RING") and name is not None:
            vals = [float(t) for t in line[4:].split()]
            snapped = [round(v * scale) / scale for v in vals]
            # A snapped ring must stay a valid polygon of the same kind; checked on the base.
            for off in offsets:
                moved = [v + off for v in snapped]
                for v, m in zip(snapped, moved):
                    if Fraction(m) != Fraction(v) + Fraction(off):
                        raise ValueError(f"{name}: translation by {off!r} is not exact")
                tag = "o0" if off == 0 else "o" + f"{off:.0e}".replace("+0", "").replace("+", "")
                out.append(f"POLYGON {name}-{tag}")
                out.append("RING " + " ".join(repr(m) for m in moved))
            name = None
    return "\n".join(out) + ("\n" if out else "")


def cmd_translate(args):
    sys.stdout.write(translated_rings(open(args.rings, encoding="utf-8").read(), args.offsets, args.grid_bits))
    return 0


def cmd_run(args):
    # Absolute paths: on Windows, CreateProcess does not resolve a relative path with "/".
    cmd = [os.path.abspath(args.binary), os.path.abspath(args.rings), str(args.repeats)]
    if args.threads is not None:
        cmd.append(str(args.threads))
    return subprocess.run(cmd, stdout=sys.stdout).returncode


def read_results(path):
    return list(csv.DictReader(open(path)))


def cmd_summary(args):
    rows = read_results(args.results)
    errors = [r for r in rows if r["part"] == "error"]
    for r in errors:
        print(f"{r['case']}: error {r['area']}")
    # Group by family and n (case names "<family>-n<n>-s<seed>"; other names: one group each).
    groups = {}
    for r in rows:
        if r["part"] == "error":
            continue
        name = r["case"]
        key = name.rsplit("-s", 1)[0] if "-n" in name else name
        groups.setdefault((key, int(r["n"])), {}).setdefault(r["part"], []).append(float(r["seconds"]))
    parts = sorted({p for g in groups.values() for p in g if p not in ("total", "setup")})
    print("group,n,polygons,total_median_s," + ",".join(f"{p}_median_s" for p in ["setup"] + parts))
    for (key, n), g in sorted(groups.items(), key=lambda kv: (kv[0][0].rsplit("-n", 1)[0], kv[0][1])):
        med = lambda p: f"{statistics.median(g[p]):.4f}" if p in g else ""
        print(f"{key},{n},{max(len(v) for v in g.values())},{med('total')}," + ",".join(med(p) for p in ["setup"] + parts))
    return 1 if errors else 0


def cmd_projectmir(args):
    rows = read_results(args.results)
    ours = {r["case"]: r for r in rows if r["part"] in ("total", "largest")}
    # A solver error is a failed case, not a missing one (review 5).
    errors = {r["case"]: r for r in rows if r["part"] == "error"}
    recorded = {}
    for line in open(args.combined):
        r = json.loads(line)
        if r["method"] == "E" and r["status"] == "solved":
            recorded.setdefault(r["case"], []).append(r)
    print("case,n,choi_s,projectmir_s,ratio,choi_area,projectmir_area,area_match,choi_type,projectmir_type")
    bad = 0
    for case, e in sorted(errors.items()):
        if case in recorded:
            print(f"{case},{e['n']},,,,error,,NO,,")
            bad += 1
    for case, o in sorted(ours.items()):
        if case not in recorded or case in errors:
            continue
        pm = min(recorded[case], key=lambda r: r["seconds"])
        a, b = float(o["area"]), float(pm["area"])
        # Relative agreement of two finite areas (review 5: inf matched, and below area 1 the
        # old bound was absolute).
        match = math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0)
        bad += not match
        s, t = float(o["seconds"]), float(pm["seconds"])
        print(f"{case},{o['n']},{s:.4f},{t:.4f},{s / t if t else float('nan'):.3f},{a:.15g},{b:.15g},"
              f"{'yes' if match else 'NO'},{o['type']},{pm['rectangle_type']}")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rings")
    r.add_argument("--family", choices=sorted(FAMILIES) + ["notched"], default="star")
    r.add_argument("--sizes", type=int, nargs="+", default=[8, 16, 32])
    r.add_argument("--notches", type=int, nargs="+", default=[0, 1, 2, 4, 8],
                   help="notched: numbers of reflex vertices k (cases with n - 2k < 3 skipped)")
    r.add_argument("--depths", nargs="+", choices=sorted(NOTCH_DEPTHS), default=sorted(NOTCH_DEPTHS),
                   help="notched: notch depths, in hundredths of the diameter")
    r.add_argument("--seeds", type=int, default=3)
    r.add_argument("--corpus")
    t = sub.add_parser("translate", help="translate a rings file's polygons by offsets, exactly (#156)")
    t.add_argument("rings")
    t.add_argument("--offsets", type=float, nargs="+", default=[0.0, 1e3, 1e6, 1e7])
    t.add_argument("--grid-bits", type=int, default=20, help="snap coordinates to multiples of 2^-bits first")
    x = sub.add_parser("run")
    x.add_argument("binary")
    x.add_argument("rings")
    x.add_argument("--repeats", type=int, default=1)
    x.add_argument("--threads", type=int, help="time only the pruned largest(), on this many threads")
    s = sub.add_parser("summary")
    s.add_argument("results")
    p = sub.add_parser("projectmir")
    p.add_argument("results")
    p.add_argument("combined")
    args = ap.parse_args()
    return {"rings": cmd_rings, "translate": cmd_translate, "run": cmd_run, "summary": cmd_summary, "projectmir": cmd_projectmir}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
