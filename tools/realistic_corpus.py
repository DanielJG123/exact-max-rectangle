"""Assemble and validate issue #11's realistic polygon corpus.

Three sources, one of which is required:

- --committed: the assembled corpus committed in tests/corpus/realistic (all 59 cases and
  the recorded ProjectMIR reference areas). Selects a profile from it without any external
  checkout; this is what CI and the profile workflow use.
- --projectmir: read the frozen dissertation inputs and recorded reference results from
  Git objects of a ProjectMIR checkout that contains the manifest's revision. That revision
  has since been squashed out of the public ProjectMIR history; the committed corpus records
  the SHA-256 of every file it read (tests/corpus/realistic/README.md).
- --new-only: the fixtures stored in this repository's manifest alone.
"""
import argparse
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
import subprocess


MANIFEST = Path(__file__).resolve().parents[1] / "tests/corpus/realistic_manifest.json"
COMMITTED = Path(__file__).resolve().parents[1] / "tests/corpus/realistic"
ID = re.compile(r"[A-Za-z0-9_.-]+")


def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def segments_meet(a, b, c, d):
    if any(max(min(a[k], b[k]), min(c[k], d[k])) > min(max(a[k], b[k]), max(c[k], d[k]))
           for k in (0, 1)):
        return False
    return orient(a, b, c) * orient(a, b, d) <= 0 and orient(c, d, a) * orient(c, d, b) <= 0


def properties(vertices):
    # prs::exact converts doubles to their exact dyadics. Clear the common denominator
    # to make the validation predicates exact for the input the solver actually sees.
    if len(vertices) < 3 or any(len(vertex) != 2 for vertex in vertices):
        raise ValueError("expected at least three coordinate pairs")
    values = [float(v) for vertex in vertices for v in vertex]
    if not all(map(math.isfinite, values)):
        raise ValueError("non-finite coordinate")
    ratios = [v.as_integer_ratio() for v in values]
    denominator = max(d for _, d in ratios)
    xy = [p * (denominator // q) for p, q in ratios]
    points = list(zip(xy[::2], xy[1::2]))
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
            "straight_vertices": turns.count(0), "in_scope_expected": triples == 0}


def read_projectmir(repo, manifest):
    revision = manifest["projectmir_revision"]
    digests = {}

    def read(path):
        proc = subprocess.run(["git", "-C", str(repo), "show", f"{revision}:{path}"],
                              capture_output=True, check=False)
        if proc.returncode:
            raise ValueError(f"cannot read ProjectMIR {revision}:{path}: "
                             f"{proc.stderr.decode(errors='replace').strip()}")
        digests[path] = hashlib.sha256(proc.stdout).hexdigest()
        return proc.stdout

    cases, references = [], []
    for source in manifest["imports"]:
        rings = json.loads(read(source["rings"]))["cases"]
        selected = source.get("ids")
        if selected is not None:
            rings = [case for case in rings if case["id"] in selected]
            if {case["id"] for case in rings} != set(selected):
                raise ValueError(f"missing case IDs in ProjectMIR {source['rings']}")

        results = {}
        for line in read(source["results"]).splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            if row["method"] == "E":
                results.setdefault(row["case"], []).append(row)
        for case in rings:
            cid = case["id"]
            rows = results.get(cid, [])
            for result in rows:
                if result["status"] == "solved":
                    area = result["area"]
                    if not math.isfinite(area) or area <= 0:
                        raise ValueError(f"{cid}: invalid recorded ProjectMIR area {area!r}")
                    references.append({key: result[key] for key in ("case", "method", "status", "area", "rectangle_type")})
            cases.append({
                "id": cid, "group": case["group"],
                "cohort": source.get("cohort", "control" if case["group"] == "G2" else "office"),
                "tier": "core", "description": case["description"],
                "provenance": {"repository": "ProjectMIR", "commit": revision, "rings": source["rings"],
                               "results": source["results"], "case": cid},
                "projectmir_status": sorted({row["status"] for row in rows}),
                "vertices": case["vertices"],
            })
    return cases, references, digests


def read_committed(directory):
    """Cases, references, revision and source digests of a committed full corpus."""
    corpus = json.loads((directory / "corpus.json").read_text(encoding="utf-8"))
    if corpus.get("schema") != "realistic-corpus-v1":
        raise ValueError(f"{directory / 'corpus.json'}: expected schema realistic-corpus-v1")
    cases = corpus["cases"]
    for case in cases:
        case.pop("properties", None)  # recomputed by validate_cases, in the same key order
    references = []
    for line in (directory / "projectmir_reference.jsonl").read_text(encoding="utf-8").splitlines():
        if line.strip():
            references.append(json.loads(line))
    return cases, references, corpus["projectmir_revision"], corpus["projectmir_file_sha256"]


def validate_cases(cases):
    known = set()
    for case in cases:
        cid = case["id"]
        if not ID.fullmatch(cid) or cid in known:
            raise ValueError(f"invalid or repeated case ID {cid!r}")
        known.add(cid)
        try:
            case["properties"] = properties(case["vertices"])
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"{cid}: {exc}") from exc
    for case in cases:
        if "related_case" in case and case["related_case"] not in known:
            raise ValueError(f"{case['id']}: missing related case {case['related_case']}")
    return known


def write_outputs(output, cases, references, revision, digests):
    output.mkdir(parents=True, exist_ok=True)
    corpus = {"schema": "realistic-corpus-v1", "projectmir_revision": revision,
              "projectmir_file_sha256": digests, "cases": cases}
    with (output / "corpus.json").open("w", encoding="utf-8", newline="\n") as file:
        json.dump(corpus, file, indent=2, allow_nan=False)
        file.write("\n")

    with (output / "rings.txt").open("w", encoding="ascii", newline="\n") as all_rings, (
        output / "rings_in_scope.txt"
    ).open("w", encoding="ascii", newline="\n") as in_scope:
        for case in cases:
            coordinates = " ".join(repr(float(v)) for vertex in case["vertices"] for v in vertex)
            text = f"POLYGON {case['id']}\nRING {coordinates}\n"
            all_rings.write(text)
            if case["properties"]["in_scope_expected"]:
                in_scope.write(text)

    with (output / "projectmir_reference.jsonl").open("w", encoding="utf-8", newline="\n") as file:
        for row in references:
            file.write(json.dumps(row, allow_nan=False) + "\n")

    referenced = {row["case"] for row in references}
    with (output / "inventory.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["case", "cohort", "tier", "vertices", "reflex", "collinear_triples",
                         "straight_vertices", "general_position", "recorded_projectmir_area"])
        for case in cases:
            prop = case["properties"]
            writer.writerow([case["id"], case["cohort"], case["tier"], prop["n"], prop["reflex"],
                             prop["collinear_triples"], prop["straight_vertices"], prop["in_scope_expected"],
                             case["id"] in referenced])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--projectmir", type=Path, help="ProjectMIR Git checkout with the recorded revision")
    source.add_argument("--new-only", action="store_true", help="assemble only this repository's fixtures")
    source.add_argument("--committed", nargs="?", type=Path, const=COMMITTED, default=None, metavar="DIR",
                        help="select from the committed full corpus (default: tests/corpus/realistic)")
    parser.add_argument("--profile", choices=("smoke", "core", "all"), default="core")
    parser.add_argument("--case", action="append", help="select a case ID in place of --profile, repeatable")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    try:
        manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
        revision = None
        if args.committed:
            cases, references, revision, digests = read_committed(args.committed)
        elif args.projectmir:
            imported, references, digests = read_projectmir(args.projectmir, manifest)
            cases = imported + manifest["cases"]
            revision = manifest["projectmir_revision"]
        else:
            references, digests = [], {}
            cases = list(manifest["cases"])
        known = validate_cases(cases)
        if args.case:
            selected = set(args.case)
        elif args.profile == "smoke":
            selected = set(manifest["smoke"])
            if args.new_only:
                selected &= known
        elif args.profile == "core":
            selected = {case["id"] for case in cases if case["tier"] == "core"}
        else:
            selected = known
        if unknown := selected - known:
            raise ValueError(f"unknown case IDs: {', '.join(sorted(unknown))}")
        cases = [case for case in cases if case["id"] in selected]
        if not cases:
            raise ValueError("the selected profile has no cases")
        references = [row for row in references if row["case"] in selected]
        write_outputs(args.output, cases, references, revision, digests)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"realistic_corpus: {exc}\n")

    sizes = [case["properties"]["n"] for case in cases]
    in_scope = {case["id"] for case in cases if case["properties"]["in_scope_expected"]}
    compared = len({row["case"] for row in references} & in_scope)
    print(f"{len(cases)} simple rings, {min(sizes)} to {max(sizes)} vertices, "
          f"{len(in_scope)} in general position, {compared} with a ProjectMIR area in scope")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
