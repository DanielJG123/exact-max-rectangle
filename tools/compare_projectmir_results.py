"""Compare ChoiExact with ProjectMIR's recorded exact results on ProjectMIR's corpus.

ProjectMIR's dissertation runs recorded, for each corpus case, the exact solver's largest
rectangle (method "E": its area rounded to double, and its type). This uses those records
instead of running ProjectMIR again.

    python tools/compare_projectmir_results.py rings <corpus.json> > rings.txt
    experiment_largest rings.txt > ours.txt
    python tools/compare_projectmir_results.py compare ours.txt <corpus.json> <combined.jsonl>

Only cases without collinear vertex triples are in ChoiExact's scope. The largest area
over types A to F must agree with ProjectMIR's recorded area within TOL. When ProjectMIR
reports type F, ChoiExact's type F area must also agree.
"""

import json
import sys

TOL = 1e-12


def close(a, b):
    return abs(a - b) <= TOL * max(1.0, abs(a), abs(b))


def rings(corpus_path):
    for case in json.load(open(corpus_path))["cases"]:
        if case["properties"]["collinear_triples"]:
            continue
        print(f"POLYGON {case['id']}")
        print("RING " + " ".join(f"{x!r} {y!r}" for x, y in case["vertices"]))


def compare(ours_path, corpus_path, results_path):
    ours, cur = {}, None
    for line in open(ours_path):
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "POLYGON":
            cur = parts[1]
            ours[cur] = {"best": {}, "error": None}
        elif parts[0] == "BEST":
            ours[cur]["best"][parts[1]] = float(parts[2])
        elif parts[0] == "ERROR":
            ours[cur]["error"] = " ".join(parts[1:])
    recorded = {}
    for line in open(results_path):
        r = json.loads(line)
        if r["method"] == "E" and r["status"] == "solved":
            recorded.setdefault(r["case"], set()).add((r["area"], r["rectangle_type"]))
    bad = compared = 0
    for case in json.load(open(corpus_path))["cases"]:
        cid = case["id"]
        if cid not in ours:
            continue
        if cid not in recorded:
            print(f"{cid}: no recorded exact result")
            continue
        (pm_area, pm_type), *rest = sorted(recorded[cid])
        if rest:
            print(f"{cid}: recorded results disagree among themselves: {sorted(recorded[cid])}")
        o = ours[cid]
        if o["error"]:
            print(f"{cid}: ChoiExact error: {o['error']}")
            bad += 1
            continue
        area = max(o["best"].values(), default=0.0)
        best_type = max(o["best"], key=o["best"].get) if o["best"] else "-"
        compared += 1
        ok = close(area, pm_area)
        if pm_type == "F":
            ok = ok and "F" in o["best"] and close(o["best"]["F"], pm_area)
        verdict = "OK" if ok else "DIFFERS"
        bad += not ok
        print(f"{cid}: ProjectMIR {pm_area:.15g} type {pm_type}; ours {area:.15g} type {best_type}: {verdict}")
    print(f"compare_projectmir_results: {compared} cases compared, {bad} failing")
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1] == "rings":
        rings(sys.argv[2])
    else:
        sys.exit(compare(sys.argv[2], sys.argv[3], sys.argv[4]))
