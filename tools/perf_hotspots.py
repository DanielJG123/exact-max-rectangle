#!/usr/bin/env python3
"""Function-level hot spots of one benchmark case with Linux perf (#121).

Runs ``choi_benchmark <case> 1 <threads>`` (the pruned ``largest()``) under ``perf record``
and writes, into OUT:

  case.txt           the single-case ring file that was timed
  perf-self.txt      perf report --no-children (self samples per symbol)
  perf-children.txt  perf report --children (inclusive samples per symbol)
  perf-dso.txt       samples per shared object (solver vs GMP / FLINT / MPFR / libc)
  hotspots.md        top-N tables, the exact commands, and the run's identity
  run.json           identity fields (workload_name, solver_rev, hashes) so the bundle can be
                     archived with tools/profile_archive.py (#116)

perf.data itself is left in OUT for the workflow artifact; it is not meant to be committed.

    python3 tools/perf_hotspots.py build/choi_benchmark build/general-stress/general_manifest.json \\
        --case g2-convex-n128-s0 --threads 1 --out build/perf-convex128 --solver-rev "$(git rev-parse HEAD)"
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import platform
import re
import shlex
import subprocess
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from profile_runner import load_cases, ring_text  # noqa: E402

# A perf report --stdio data row: "  12.34%  0.56%  choi_benchmark  [.] symbol" (children) or
# "  12.34%  choi_benchmark  [.] symbol" (no children).
ROW_RE = re.compile(r"^\s+(\d+\.\d+)%\s+(?:(\d+\.\d+)%\s+)?(\S+)\s+\[([.k])\]\s+(.*\S)\s*$")
DSO_ROW_RE = re.compile(r"^\s+(\d+\.\d+)%\s+(\S.*\S)\s*$")


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd: list[str], out: pathlib.Path | None = None) -> str:
    res = subprocess.run(cmd, check=True, capture_output=True, text=True, errors="replace")
    if out is not None:
        out.write_text(res.stdout, encoding="utf-8")
    return res.stdout


def parse_rows(text: str) -> list[dict]:
    rows = []
    for line in text.splitlines():
        m = ROW_RE.match(line)
        if m:
            first, second, dso, kind, sym = m.groups()
            rows.append({"pct": float(first), "self_pct": float(second) if second else None,
                         "dso": dso, "kernel": kind == "k", "symbol": sym})
    return rows


def short_symbol(sym: str, width: int = 140) -> str:
    """Drop template argument lists and parameter lists so a row fits a table, keeping the name."""
    out, depth = [], 0
    for ch in sym:
        if ch == "<":
            depth += 1
            if depth == 1:
                out.append("<…>")
            continue
        if ch == ">" and depth:
            depth -= 1
            continue
        if depth == 0:
            out.append(ch)
    s = re.sub(r"\((?!anonymous namespace\)).*\)(\s*const)?$", "()", "".join(out))
    s = s.replace("|", "\\|")
    return s if len(s) <= width else s[: width - 1] + "…"


def table(rows: list[dict], top: int, children: bool) -> str:
    head = "| # | Children | Self | Object | Function |\n| ---: | ---: | ---: | --- | --- |" if children \
        else "| # | Self | Object | Function |\n| ---: | ---: | --- | --- |"
    lines = [head]
    for i, r in enumerate(rows[:top], 1):
        if children:
            lines.append(f"| {i} | {r['pct']:.2f}% | {r['self_pct']:.2f}% | `{r['dso']}` | `{short_symbol(r['symbol'])}` |")
        else:
            lines.append(f"| {i} | {r['pct']:.2f}% | `{r['dso']}` | `{short_symbol(r['symbol'])}` |")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("binary", help="choi_benchmark built in Release with -fno-omit-frame-pointer")
    ap.add_argument("input", help="rings .txt or general manifest .json holding the case")
    ap.add_argument("--case", required=True, help="case ID, e.g. star-n32-s1 or g2-convex-n128-s0")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", required=True)
    ap.add_argument("--freq", type=int, default=999, help="perf sampling frequency (Hz)")
    ap.add_argument("--call-graph", default="fp", help="perf --call-graph mode (fp needs frame pointers)")
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument("--solver-rev", default="")
    ap.add_argument("--build", default="", help="build description for the report")
    ap.add_argument("--perf", default="perf")
    args = ap.parse_args(argv)

    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cases, _, _ = load_cases(pathlib.Path(args.input), include_rejected=False)
    match = [c for c in cases if c["id"] == args.case]
    if len(match) != 1:
        raise SystemExit(f"error: case {args.case!r} not found in {args.input}")
    case_file = out / "case.txt"
    case_file.write_text(ring_text(match[0]), encoding="utf-8")

    binary = pathlib.Path(args.binary).resolve()
    bench_cmd = [str(binary), str(case_file), "1", str(args.threads)]
    record_cmd = [args.perf, "record", "-F", str(args.freq), "--call-graph", args.call_graph,
                  "-o", str(out / "perf.data"), "--"] + bench_cmd
    t0 = time.monotonic()
    rec = subprocess.run(record_cmd, capture_output=True, text=True, errors="replace")
    wall = time.monotonic() - t0
    (out / "benchmark-output.txt").write_text(rec.stdout + "\n--- stderr ---\n" + rec.stderr, encoding="utf-8")
    if rec.returncode != 0:
        print(rec.stderr, file=sys.stderr)
        raise SystemExit(f"error: perf record exited {rec.returncode}")

    report = [args.perf, "report", "-i", str(out / "perf.data"), "--stdio", "--no-header", "--percent-limit", "0.3"]
    self_txt = run(report + ["--no-children", "--sort", "dso,symbol"], out / "perf-self.txt")
    child_txt = run(report + ["--children", "--sort", "dso,symbol", "-g", "none"], out / "perf-children.txt")
    dso_txt = run([args.perf, "report", "-i", str(out / "perf.data"), "--stdio", "--no-header", "--no-children",
                   "--sort", "dso"], out / "perf-dso.txt")
    samples = run([args.perf, "report", "-i", str(out / "perf.data"), "--stdio", "--header-only"])
    m = re.search(r"# Samples: (\S+)", self_txt + samples) or re.search(r"sample[s]?\s*:\s*(\S+)", samples)
    perf_version = run([args.perf, "--version"]).strip()

    self_rows = parse_rows(self_txt)
    child_rows = [r for r in parse_rows(child_txt) if r["self_pct"] is not None]
    dso_rows = [(float(a), b) for a, b in (DSO_ROW_RE.match(l).groups() for l in dso_txt.splitlines() if DSO_ROW_RE.match(l))]

    workload = f"perf-{args.case}-t{args.threads}"
    meta = {
        "workload_name": workload,
        "kind": "perf-hotspots",
        "case": args.case,
        "threads": args.threads,
        "solver_rev": args.solver_rev,
        "build": args.build,
        "binary_sha256": sha256_file(binary),
        "case_sha256": sha256_file(case_file),
        "input": os.path.basename(args.input),
        "input_sha256": sha256_file(pathlib.Path(args.input)),
        "perf_version": perf_version,
        "freq_hz": args.freq,
        "call_graph": args.call_graph,
        "wall_s_under_perf": round(wall, 3),
        "machine": platform.platform(),
        "record_command": shlex.join(["perf"] + record_cmd[1:]).replace(str(out), "<out>").replace(str(binary.parent), "<build>"),
    }
    (out / "run.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    md = [f"# Hot spots: `{args.case}`, {args.threads} thread(s)", ""]
    md += [f"- Solver: `{args.solver_rev or 'unknown'}`; build: {args.build or 'unknown'}",
           f"- {perf_version}, `-F {args.freq} --call-graph {args.call_graph}`; wall time under perf "
           f"{wall:.1f} s; samples: {m.group(1) if m else 'see perf-self.txt'}",
           f"- Record: `{meta['record_command']}`",
           f"- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and "
           f"`--children ... -g none` (inclusive)", ""]
    md += ["## Samples per object", "", "| Share | Object |", "| ---: | --- |"]
    md += [f"| {p:.2f}% | `{d}` |" for p, d in dso_rows[:12]]
    md += ["", f"## Top {args.top} functions by self samples", "", table(self_rows, args.top, False), ""]
    md += [f"## Top {args.top} functions by inclusive samples (children)", "", table(child_rows, args.top, True), ""]
    (out / "hotspots.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md[:12]))
    print(f"wrote {out}/hotspots.md ({len(self_rows)} self rows, {len(child_rows)} inclusive rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
