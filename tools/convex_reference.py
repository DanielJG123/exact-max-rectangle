"""An independent numerical reference for the largest rectangle in a convex polygon.

    python tools/convex_reference.py generate > rings.txt
    python tools/convex_reference.py reference rings.txt reference.csv
    build/choi_benchmark rings.txt 1 1 > solver.csv
    python tools/convex_reference.py compare reference.csv solver.csv

This check does not use Choi, Lee and Ahn's algorithm, its contact types or any code of
this repository, so it can find a candidate that the solver never generates, which
agreement between the solver's own modes cannot.

`generate` draws seeded random convex polygons with integer coordinates: the convex hull
of POINTS random lattice points in [-RANGE, RANGE]^2, kept when it has at least six
vertices and no three collinear vertices. The defaults (seed 1, 300 polygons, range 20,
14 points) produce tests/corpus/convex_reference/rings.txt.

`reference` computes each polygon's largest rectangle numerically. At a fixed angle the
largest rectangle in a convex polygon solves a concave program: maximize
log(width) + log(height) subject to its four corners lying in every edge's half-plane
(linear constraints). It is solved with SciPy's SLSQP at 720 angles over a quarter turn
(enough, since a rectangle turned by 90 degrees is a rectangle), then refined around the
best angle by golden-section search. The result is a floating-point lower bound on the
optimum, up to the optimizer's tolerance.

`compare` reads choi_benchmark's CSV (`part == largest`) and reports, for every case, the
relative difference (reference - solver) / solver. A reference area above the solver's by
more than --tolerance would be a feasible rectangle larger than the solver's answer, and
the command exits with status 1.

Requires NumPy and SciPy for `reference` only.
"""
import argparse
import csv
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor


# -- generate -------------------------------------------------------------------------

def convex_hull(points):
    """Andrew's monotone chain; counterclockwise, no collinear vertices kept."""
    pts = sorted(set(points))

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def no_three_collinear(ring):
    n = len(ring)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                a, b, c = ring[i], ring[j], ring[k]
                if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) == 0:
                    return False
    return True


def generate(seed, count, coord_range, points, out):
    rng = random.Random(seed)
    rings = []
    while len(rings) < count:
        hull = convex_hull([(rng.randint(-coord_range, coord_range), rng.randint(-coord_range, coord_range))
                            for _ in range(points)])
        if len(hull) < 6 or not no_three_collinear(hull):
            continue
        rings.append(hull)
    for i, ring in enumerate(rings):
        out.write(f"POLYGON c{i}\n")
        out.write("RING " + " ".join(f"{x} {y}" for x, y in ring) + "\n")


def load_rings(path):
    rings = {}
    with open(path) as f:
        lines = [line.rstrip("\n") for line in f]
    for i in range(0, len(lines) - 1):
        if lines[i].startswith("POLYGON") and lines[i + 1].startswith("RING"):
            v = list(map(float, lines[i + 1].split()[1:]))
            rings[lines[i].split()[1]] = list(zip(v[::2], v[1::2]))
    return rings


# -- reference ------------------------------------------------------------------------

def best_at(P, th):
    """Largest axis-parallel rectangle inside convex P turned by -th (a concave program)."""
    from scipy.optimize import minimize

    c, s = math.cos(th), math.sin(th)
    Q = [(x * c + y * s, -x * s + y * c) for x, y in P]  # the rectangle's sides are now axis-parallel
    n = len(Q)
    A, b = [], []
    for i in range(n):  # inside (counterclockwise): a1*x + a2*y >= b for every edge
        (ax, ay), (bx, by) = Q[i], Q[(i + 1) % n]
        A.append((-(by - ay), bx - ax))
        b.append(-(by - ay) * ax + (bx - ax) * ay)
    xs, ys = [q[0] for q in Q], [q[1] for q in Q]
    cx, cy = sum(xs) / n, sum(ys) / n
    corners = ((0, 1), (2, 1), (0, 3), (2, 3))  # v = (x0, y0, x1, y1)
    cons = [{"type": "ineq", "fun": (lambda v, a1=a1, a2=a2, bb=bb, X=X, Y=Y: a1 * v[X] + a2 * v[Y] - bb)}
            for (a1, a2), bb in zip(A, b) for X, Y in corners]
    cons.append({"type": "ineq", "fun": lambda v: v[2] - v[0] - 1e-9})
    cons.append({"type": "ineq", "fun": lambda v: v[3] - v[1] - 1e-9})
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    v0 = [cx - span * 1e-3, cy - span * 1e-3, cx + span * 1e-3, cy + span * 1e-3]
    r = minimize(lambda v: -math.log(max(v[2] - v[0], 1e-300)) - math.log(max(v[3] - v[1], 1e-300)), v0,
                 constraints=cons, method="SLSQP", options={"ftol": 1e-14, "maxiter": 500})
    v = r.x
    violation = min(a1 * v[X] + a2 * v[Y] - bb for (a1, a2), bb in zip(A, b) for X, Y in corners)
    return (v[2] - v[0]) * (v[3] - v[1]) if violation > -1e-7 * span else 0.0


def solve(P, angles=720, refinements=60):
    step = math.pi / 2 / angles
    values = [best_at(P, k * step) for k in range(angles)]
    best = max(values)
    k = values.index(best)
    lo, hi = (k - 1) * step, (k + 1) * step
    g = (math.sqrt(5) - 1) / 2
    for _ in range(refinements):  # golden-section search around the best grid angle
        a, c = hi - g * (hi - lo), lo + g * (hi - lo)
        if best_at(P, a) > best_at(P, c):
            hi = c
        else:
            lo = a
    return max(best, best_at(P, (lo + hi) / 2))


def reference(rings_path, out_path, workers):
    rings = load_rings(rings_path)
    names = list(rings)
    with ProcessPoolExecutor(workers) as ex:
        areas = list(ex.map(solve, [rings[k] for k in names]))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "reference_area"])
        for name, area in zip(names, areas):
            w.writerow([name, repr(float(area))])


# -- compare --------------------------------------------------------------------------

def compare(reference_path, solver_path, tolerance):
    with open(reference_path, newline="") as f:
        ref = {r["case"]: float(r["reference_area"]) for r in csv.DictReader(f)}
    solver = {}
    with open(solver_path, newline="") as f:
        for r in csv.DictReader(f):
            if r["part"] == "largest":
                solver[r["case"]] = float(r["area"]) if r["area"].strip() else 0.0
    missing = sorted(set(ref) - set(solver))
    diffs = {c: (ref[c] - solver[c]) / solver[c] for c in ref if c in solver and solver[c] > 0}
    above = sorted((d, c) for c, d in diffs.items() if d > tolerance)
    worst_above = max(diffs.values()) if diffs else float("nan")
    worst_abs = max(abs(d) for d in diffs.values()) if diffs else float("nan")
    print(f"cases: {len(ref)} reference, {len(diffs)} compared, {len(missing)} missing from the solver output")
    print(f"largest relative difference (reference - solver) / solver: {worst_above:.3e}")
    print(f"largest absolute relative difference: {worst_abs:.3e}")
    print(f"reference above the solver by more than {tolerance:g}: {len(above)}")
    for d, c in above[:20]:
        print(f"  {c}: reference {ref[c]!r}, solver {solver[c]!r}, relative {d:.3e}")
    return 1 if above or missing else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("generate", help="write seeded random convex polygons (POLYGON/RING lines)")
    g.add_argument("--seed", type=int, default=1)
    g.add_argument("--count", type=int, default=300)
    g.add_argument("--range", type=int, default=20, dest="coord_range")
    g.add_argument("--points", type=int, default=14)
    r = sub.add_parser("reference", help="compute the numerical reference areas")
    r.add_argument("rings")
    r.add_argument("output")
    r.add_argument("--workers", type=int, default=None)
    c = sub.add_parser("compare", help="compare choi_benchmark output with the reference")
    c.add_argument("reference")
    c.add_argument("solver")
    c.add_argument("--tolerance", type=float, default=1e-6)
    a = ap.parse_args()
    if a.cmd == "generate":
        sys.stdout.reconfigure(newline="\n")  # LF on every platform, so the file is byte-identical
        generate(a.seed, a.count, a.coord_range, a.points, sys.stdout)
        return 0
    if a.cmd == "reference":
        reference(a.rings, a.output, a.workers)
        return 0
    return compare(a.reference, a.solver, a.tolerance)


if __name__ == "__main__":
    sys.exit(main())
