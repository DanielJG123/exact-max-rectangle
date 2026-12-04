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
best angle by golden-section search. The search uses floating-point feasibility tolerances
and samples the angle, so its areas are numerical estimates.

`compare` reads choi_benchmark's CSV (`part == largest`) and reports the relative difference
(reference - solver) / solver. It exits with status 1 for missing or invalid data, or if a
reference area exceeds the solver area by more than --tolerance. Such an overage warrants
checking an independently verified feasible rectangle before concluding the solver missed one.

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
    if count < 1:
        raise ValueError("--count must be positive")
    if points < 6:
        raise ValueError("--points must be at least 6")
    if coord_range < 1:
        raise ValueError("--range must be positive")

    rng = random.Random(seed)
    rings = []
    max_attempts = max(1000, 100 * count)
    for _ in range(max_attempts):
        hull = convex_hull([(rng.randint(-coord_range, coord_range), rng.randint(-coord_range, coord_range))
                            for _ in range(points)])
        if len(hull) < 6 or not no_three_collinear(hull):
            continue
        rings.append(hull)
        if len(rings) == count:
            break
    if len(rings) != count:
        raise ValueError(f"generated only {len(rings)} of {count} polygons in {max_attempts} attempts")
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
    import numpy as np
    from scipy.optimize import LinearConstraint, minimize

    c, s = math.cos(th), math.sin(th)
    Q = [(x * c + y * s, -x * s + y * c) for x, y in P]  # the rectangle's sides are now axis-parallel
    n = len(Q)
    corners = ((0, 1), (2, 1), (0, 3), (2, 3))  # v = (x0, y0, x1, y1)
    A = np.zeros((4 * n + 2, 4))
    b = np.empty(4 * n + 2)
    for i, ((ax, ay), (bx, by)) in enumerate(zip(Q, Q[1:] + Q[:1])):
        # For a counterclockwise polygon, each corner is inside the edge half-plane a1*x+a2*y >= b.
        a1, a2 = ay - by, bx - ax
        for j, (x, y) in enumerate(corners, start=4 * i):
            A[j, x], A[j, y] = a1, a2
            b[j] = a1 * ax + a2 * ay
    A[-2], A[-1] = (-1, 0, 1, 0), (0, -1, 0, 1)
    b[-2:] = 1e-9  # positive width and height

    xs, ys = zip(*Q)
    cx, cy = sum(xs) / n, sum(ys) / n
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    v0 = [cx - span * 1e-3, cy - span * 1e-3, cx + span * 1e-3, cy + span * 1e-3]

    def objective(v):
        w, h = v[2] - v[0], v[3] - v[1]
        # A line search can probe an infeasible size. Clamp there to keep the log defined.
        min_size = 1e-300
        dw = 1 / w if w > min_size else 0
        dh = 1 / h if h > min_size else 0
        return -math.log(max(w, min_size)) - math.log(max(h, min_size)), (dw, dh, -dw, -dh)

    r = minimize(objective, v0, jac=True, constraints=LinearConstraint(A, b, np.inf),
                 method="SLSQP", options={"ftol": 1e-14, "maxiter": 500})
    v = r.x
    w, h = v[2] - v[0], v[3] - v[1]
    area = w * h
    violation = np.min(A[:-2] @ v - b[:-2])
    if w > 0 and h > 0 and math.isfinite(area) and violation > -1e-7 * span:
        return float(area)
    return 0.0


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
    if not names:
        raise ValueError(f"{rings_path}: no polygons")
    with ProcessPoolExecutor(workers) as ex:
        areas = list(ex.map(solve, [rings[k] for k in names]))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "reference_area"])
        for name, area in zip(names, areas):
            w.writerow([name, repr(float(area))])


# -- compare --------------------------------------------------------------------------

def read_areas(path, column, *, largest_only=False):
    areas = {}
    with open(path, newline="") as f:
        rows = csv.DictReader(f)
        required = {"case", column}
        if largest_only:
            required.add("part")
        if not required.issubset(rows.fieldnames or ()):
            raise ValueError(f"{path}: expected CSV columns {', '.join(sorted(required))}")
        for row in rows:
            if largest_only and row["part"] != "largest":
                continue
            case = row["case"]
            if not case or case in areas:
                raise ValueError(f"{path}:{rows.line_num}: missing or duplicate case ID {case!r}")
            raw = row[column]
            try:
                area = float(raw)
            except (TypeError, ValueError):
                raise ValueError(f"{path}:{rows.line_num}: {case}: invalid {column} {raw!r}") from None
            if not math.isfinite(area) or area <= 0:
                raise ValueError(f"{path}:{rows.line_num}: {case}: {column} must be finite and positive, got {raw!r}")
            areas[case] = area
    return areas


def compare(reference_path, solver_path, tolerance):
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("--tolerance must be finite and nonnegative")
    ref = read_areas(reference_path, "reference_area")
    if not ref:
        raise ValueError(f"{reference_path}: no reference cases")
    solver = read_areas(solver_path, "area", largest_only=True)
    missing = sorted(set(ref) - set(solver))
    diffs = {c: (ref[c] - solver[c]) / solver[c] for c in ref if c in solver}
    above = sorted((d, c) for c, d in diffs.items() if d > tolerance)
    worst_above = max(diffs.values()) if diffs else float("nan")
    worst_abs = max(abs(d) for d in diffs.values()) if diffs else float("nan")
    print(f"cases: {len(ref)} reference, {len(diffs)} compared, {len(missing)} missing from the solver output")
    print(f"largest relative difference (reference - solver) / solver: {worst_above:.3e}")
    print(f"largest absolute relative difference: {worst_abs:.3e}")
    print(f"reference above the solver by more than {tolerance:g}: {len(above)}")
    for d, c in above[:20]:
        print(f"  {c}: reference {ref[c]!r}, solver {solver[c]!r}, relative {d:.3e}")
    for case in missing[:20]:
        print(f"  {case}: missing solver area")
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
    try:
        if a.cmd == "generate":
            sys.stdout.reconfigure(newline="\n")  # LF on every platform, so the file is byte-identical
            generate(a.seed, a.count, a.coord_range, a.points, sys.stdout)
            return 0
        if a.cmd == "reference":
            reference(a.rings, a.output, a.workers)
            return 0
        return compare(a.reference, a.solver, a.tolerance)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
