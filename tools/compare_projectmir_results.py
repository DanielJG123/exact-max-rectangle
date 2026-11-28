"""Compare this library with ProjectMIR's recorded exact results on ProjectMIR's corpus.

ProjectMIR's recorded runs give, for each corpus case, the exact solver's largest
rectangle (method "E": its area rounded to double, and its type). This uses those records
instead of running ProjectMIR again.

    python tools/compare_projectmir_results.py rings <corpus.json> > rings.txt
    experiment_largest rings.txt > ours.txt
    python tools/compare_projectmir_results.py compare ours.txt <corpus.json> <combined.jsonl>

Only cases without collinear vertex triples are in this library's scope. The largest area
over types A to F must agree with ProjectMIR's recorded area to a relative tolerance TOL
(both finite). When ProjectMIR reports type F, this library's type F area must also agree.
The exit code is nonzero if any case differs or errors (a case with more than one section in
ours.txt counts as an error), if an in-scope case with a recorded
result is missing from ours.txt, or if the recorded results for a case disagree among
themselves.
"""

import json
import math
import sys

TOL = 1e-12


def close(a, b):
    """Relative agreement of two finite areas (the areas are positive)."""
    return math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=TOL, abs_tol=0.0)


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
            if cur in ours:
                # A repeated section (logs of a run and a retry, concatenated) must not erase an
                # error or mix results: the case fails (review 5 follow-up).
                ours[cur]["error"] = ours[cur]["error"] or "the output has more than one section for this case"
                ours[cur]["best"] = {}
                cur = None
                continue
            ours[cur] = {"best": {}, "error": None}
        elif cur is None:
            continue  # inside a rejected repeated section
        elif parts[0] == "BEST":
            ours[cur]["best"][parts[1]] = float(parts[2])
        elif parts[0] == "ERROR":
            ours[cur]["error"] = " ".join(parts[1:])
    recorded = {}
    for line in open(results_path):
        r = json.loads(line)
        if r["method"] == "E" and r["status"] == "solved":
            recorded.setdefault(r["case"], set()).add((r["area"], r["rectangle_type"]))
    bad = compared = missing = 0
    for case in json.load(open(corpus_path))["cases"]:
        cid = case["id"]
        if case["properties"]["collinear_triples"]:
            continue  # out of scope
        if cid not in recorded:
            print(f"{cid}: no recorded exact result")
            continue
        if cid not in ours:
            print(f"{cid}: MISSING from {ours_path}")
            missing += 1
            continue
        (pm_area, pm_type), *rest = sorted(recorded[cid])
        if any(not close(a, pm_area) or t != pm_type for a, t in rest):
            print(f"{cid}: recorded results disagree among themselves: {sorted(recorded[cid])}")
            bad += 1
            continue
        o = ours[cid]
        if o["error"]:
            print(f"{cid}: error: {o['error']}")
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
    print(f"compare_projectmir_results: {compared} cases compared, {bad} failing, {missing} missing")
    return 1 if bad or missing else 0


if __name__ == "__main__":
    if sys.argv[1] == "rings":
        rings(sys.argv[2])
    else:
        sys.exit(compare(sys.argv[2], sys.argv[3], sys.argv[4]))
