"""Compare this library's largest areas per type with ProjectMIR's.

Usage:
    experiment_largest [N] > ours.txt
    PYTHONPATH=<a ProjectMIR package directory> python tools/compare_projectmir.py ours.txt

ProjectMIR reports the exact optimum rounded to double. A rectangle that satisfies two
types (a breaking configuration) may be filed under different types by the two programs,
so per-type differences are listed for inspection; the check that must hold is the largest
area over types A to F together (both sides include F).
"""

import math
import sys

import projectmir

TOL = 1e-12


def close(a, b):
    """Relative agreement of two finite areas."""
    return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=TOL, abs_tol=0.0)


def main(path):
    polys = []
    cur = None
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            if parts[0] == "POLYGON":
                cur = {"name": " ".join(parts[1:]), "ring": None, "best": {}, "error": None}
                polys.append(cur)
            elif parts[0] == "RING":
                v = [float(x) for x in parts[1:]]
                cur["ring"] = list(zip(v[0::2], v[1::2]))
            elif parts[0] == "BEST":
                cur["best"][parts[1]] = float(parts[2])
            elif parts[0] == "ERROR":
                cur["error"] = " ".join(parts[1:])
    bad = 0
    for p in polys:
        if p["error"]:
            print(f"{p['name']}: error: {p['error']}")
            bad += 1
            continue
        pm = {}
        for t in "ABCDEF":
            r = getattr(projectmir, f"largest_type_{t.lower()}")(p["ring"])
            pm[t] = r.area if r is not None else None
        ours = dict(p["best"])
        ours_by_letter = {}
        for k, a in ours.items():
            ours_by_letter[k[0]] = max(a, ours_by_letter.get(k[0], 0.0))
        ours_all = max(ours_by_letter.values(), default=0.0)
        pm_all = max((a for a in pm.values() if a is not None), default=0.0)
        ok = close(ours_all, pm_all)
        bad += not ok
        print(f"{p['name']}: largest A-F ours {ours_all:.15g} ProjectMIR {pm_all:.15g} {'OK' if ok else 'DIFFERS'}")
        for t in "ABCDEF":
            a, b = ours_by_letter.get(t), pm[t]
            if (a is None) != (b is None) or (a is not None and not close(a, b)):
                print(f"    type {t}: ours {a} ProjectMIR {b}")
    print(f"compare_projectmir: {len(polys)} polygons, {bad} differing")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
