"""Compare choi_benchmark results of a PR's base and head (issue #54).

    python tools/compare_pr_benchmark.py <results dir>

The directory holds, for each revision (base, head) and run k, `<revision>-full-<k>.csv` (the
full per-type solver, choi_benchmark <rings> 1) and `<revision>-pruned-<k>.csv` (the pruned
largest(), choi_benchmark <rings> 1 1: one thread), plus `environment.txt` with the SHAs. The
runs were interleaved (base, head, base, head, ...) on one runner.

It writes a Markdown summary to $GITHUB_STEP_SUMMARY (or stdout): per fixture, the median
seconds of the full solve and of the pruned solve, base against head, and the change. Before
the timings it checks the answers: per fixture and part, the area and type of every run of
both revisions must agree. A difference is reported first, in bold, since then the timings
compare different work. A mode with no results for either revision was not run (the
workflow's `modes` input) and is left out. The comparison is informational: the exit code is
0 unless the results are missing or malformed.
"""

import csv
import os
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    d = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
    env = (d / "environment.txt").read_text().splitlines() if (d / "environment.txt").exists() else []
    shas = dict(line.split(" ", 1) for line in env if line.startswith(("base ", "head ")))
    # times[(mode, revision)][(case, part)] -> list of seconds; answers likewise -> set of (area, type)
    times = defaultdict(lambda: defaultdict(list))
    answers = defaultdict(lambda: defaultdict(set))
    errors = []
    modes = [m for m in ("full", "pruned") if any(d.glob(f"*-{m}-*.csv"))]
    if not modes:
        errors.append("no results")
    for mode in modes:
        for rev in ("base", "head"):
            files = sorted(d.glob(f"{rev}-{mode}-*.csv"))
            if not files:
                errors.append(f"no {mode} results for {rev}")
            for p in files:
                for r in load(p):
                    key = (r["case"], r["part"])
                    if r["part"] == "error":
                        answers[(mode, rev)][key].add(("error", r.get("area", "")))
                        continue
                    times[(mode, rev)][key].append(float(r["seconds"]))
                    answers[(mode, rev)][key].add((r["area"], r["type"]))
    out = []
    out.append("## PR performance (choi_benchmark)")
    out.append(f"Base `{shas.get('base', '?')}` and head `{shas.get('head', '?')}`; "
               "median of interleaved runs on one runner. Informational.")
    if errors:
        out.append("\n**Missing results:** " + "; ".join(errors))
    # Answers first.
    diffs = []
    for mode in modes:
        keys = set(answers[(mode, "base")]) | set(answers[(mode, "head")])
        for key in sorted(keys):
            a, b = answers[(mode, "base")].get(key), answers[(mode, "head")].get(key)
            if a != b or (a and len(a) > 1) or (b and len(b) > 1):
                diffs.append(f"{mode} {key[0]} {key[1]}: base {sorted(a or [])}, head {sorted(b or [])}")
    if diffs:
        out.append("\n**Results differ between base and head** (the timings below compare different work):")
        out.extend(f"- {x}" for x in diffs[:40])
    else:
        out.append("\nResults: every fixture's area and type agree between base and head, in every run.")
    for mode, part, title in (("full", "total", "Full per-type solver (largest_rectangles_by_type)"),
                              ("pruned", "largest", "Pruned solver, one thread (largest)")):
        if mode not in modes:
            continue
        out.append(f"\n### {title}\n")
        out.append("| Fixture | Base (s) | Head (s) | Change |")
        out.append("|---|---:|---:|---:|")
        cases = sorted({c for (c, p) in times[(mode, "base")] if p == part} |
                       {c for (c, p) in times[(mode, "head")] if p == part})
        tb = th = 0.0
        for c in cases:
            xs, ys = times[(mode, "base")].get((c, part)), times[(mode, "head")].get((c, part))
            if not xs or not ys:
                out.append(f"| {c} | {statistics.median(xs) if xs else '-'} | {statistics.median(ys) if ys else '-'} | missing |")
                continue
            mb, mh = statistics.median(xs), statistics.median(ys)
            tb += mb
            th += mh
            out.append(f"| {c} | {mb:.3f} | {mh:.3f} | {100 * (mh / mb - 1):+.1f}% |")
        if tb > 0:
            out.append(f"| **all** | **{tb:.3f}** | **{th:.3f}** | **{100 * (th / tb - 1):+.1f}%** |")
    # Per-type medians of the full solver, summed over fixtures.
    if "full" in modes:
        out.append("\n### Full solver by part, summed over fixtures\n")
        out.append("| Part | Base (s) | Head (s) | Change |")
        out.append("|---|---:|---:|---:|")
    parts = sorted({p for (c, p) in times[("full", "base")]} | {p for (c, p) in times[("full", "head")]})
    for part in parts:
        if part == "total":
            continue
        sb = sum(statistics.median(v) for (c, p), v in times[("full", "base")].items() if p == part)
        sh = sum(statistics.median(v) for (c, p), v in times[("full", "head")].items() if p == part)
        change = f"{100 * (sh / sb - 1):+.1f}%" if sb > 0 else "-"
        out.append(f"| {part} | {sb:.3f} | {sh:.3f} | {change} |")
    text = "\n".join(out) + "\n"
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write(text)
    print(text)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
