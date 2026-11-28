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


def star_ring(n, rmin, rng):
    # One angle in each of n equal sectors (away from the sector ends): consecutive angles
    # differ by less than 4 pi / n <= pi (n >= 4), so the origin sees every edge and the
    # polygon is simple.
    angles = [(i + rng.uniform(0.1, 0.9)) * 2 * math.pi / n for i in range(n)]
    return [(round(r * math.cos(a), 9), round(r * math.sin(a), 9))
            for a, r in ((a, rng.uniform(rmin, 1.0)) for a in angles)]


def cmd_rings(args):
    if args.corpus:
        for case in json.load(open(args.corpus))["cases"]:
            if case["properties"]["collinear_triples"]:
                continue
            print(f"POLYGON {case['id']}")
            print("RING " + " ".join(f"{x!r} {y!r}" for x, y in case["vertices"]))
        return 0
    rmin = FAMILIES[args.family]
    for n in args.sizes:
        for seed in range(args.seeds):
            rng = random.Random(f"{args.family}-{n}-{seed}")
            ring = star_ring(n, rmin, rng)
            print(f"POLYGON {args.family}-n{n}-s{seed}")
            print("RING " + " ".join(f"{x!r} {y!r}" for x, y in ring))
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
    r.add_argument("--family", choices=sorted(FAMILIES), default="star")
    r.add_argument("--sizes", type=int, nargs="+", default=[8, 16, 32])
    r.add_argument("--seeds", type=int, default=3)
    r.add_argument("--corpus")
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
    return {"rings": cmd_rings, "run": cmd_run, "summary": cmd_summary, "projectmir": cmd_projectmir}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
