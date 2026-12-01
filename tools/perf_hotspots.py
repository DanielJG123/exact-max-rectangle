#!/usr/bin/env python3
"""Function-level hot spots of one benchmark case with Linux perf (#121).

Runs ``choi_benchmark <case> 1 <threads>`` (the pruned ``largest()``) under ``perf record``
and writes, into OUT:

  case.txt               the single-case ring file that was timed
  benchmark-output.txt   the benchmark's own row (time, area, type) and perf's summary
  perf-self.txt          perf report --no-children (self samples per symbol)
  perf-children.txt      perf report --children (inclusive samples per symbol)
  perf-dso.txt           samples per shared object (solver vs GMP / FLINT / MPFR / libc)
  hotspots.md            the tables below, the exact commands, and the run's identity
  run.json               identity fields (workload_name, solver_rev, hashes) so the bundle can
                         be archived with tools/profile_archive.py (#116)

perf.data stays in OUT for the workflow artifact; it is not meant to be committed.

    python3 tools/perf_hotspots.py build/choi_benchmark build/general-stress/general_manifest.json \\
        --case g2-convex-n128-s0 --threads 1 --out build/perf-convex128 --solver-rev "$(git rev-parse HEAD)"
    python3 tools/perf_hotspots.py --render-only build/perf-convex128   # re-render hotspots.md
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

# A perf report --stdio row: "  12.34%  0.56%  choi_benchmark  [.] symbol   <padding/IPC>" with
# children, or without the second percentage. perf pads the symbol column, so the symbol ends
# at the first run of two spaces (demangled C++ names contain single spaces only).
ROW_RE = re.compile(r"^\s+(\d+\.\d+)%\s+(?:(\d+\.\d+)%\s+)?(\S+)\s+\[([.k])\]\s+(.*?)(?:\s{2,}.*)?$")
DSO_ROW_RE = re.compile(r"^\s+(\d+\.\d+)%\s+(\S+)")
SOLVER_DSO = "choi_benchmark"
# Inclusive rows that are only the program's entry points, not solver work.
ENTRY_POINTS = ("_start", "main", "__libc_start_main", "__libc_start_call_main")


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


def tidy(path: pathlib.Path, min_pct: float = 0.0, width: int = 500) -> None:
    """Keep a report committable: comment headers and percentage rows only (no call-graph
    trees), rows below min_pct dropped, trailing padding stripped, lines capped at width."""
    out = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#"):
            out.append(line[:160].rstrip())
            continue
        m = re.match(r"^\s+(\d+\.\d+)%", line)
        if m and float(m.group(1)) >= min_pct:
            out.append(line.rstrip()[:width])
    path.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def tidy_reports(out: pathlib.Path) -> None:
    tidy(out / "perf-self.txt")
    tidy(out / "perf-children.txt", min_pct=1.0)  # inclusive rows pile up below 1%
    tidy(out / "perf-dso.txt")


def parse_rows(text: str) -> list[dict]:
    rows = []
    for line in text.splitlines():
        m = ROW_RE.match(line)
        if m:
            first, second, dso, kind, sym = m.groups()
            rows.append({"pct": float(first), "self_pct": float(second) if second else None,
                         "dso": dso, "kernel": kind == "k", "symbol": sym.strip()})
    return rows


def _collapse(s: str, open_ch: str, close_ch: str, keep: str, skip_prefix: str = "") -> str:
    """Replace each outermost open_ch ... close_ch group by keep (except '(anonymous namespace)')."""
    out, depth, i = [], 0, 0
    while i < len(s):
        ch = s[i]
        if ch == open_ch and depth == 0 and skip_prefix and s.startswith(skip_prefix, i):
            out.append(skip_prefix)
            i += len(skip_prefix)
            continue
        if ch == open_ch:
            if depth == 0:
                out.append(keep)
            depth += 1
        elif ch == close_ch and depth:
            depth -= 1
        elif depth == 0:
            out.append(ch)
        i += 1
    return "".join(out)


def short_symbol(sym: str, width: int = 120) -> str:
    """Collapse template arguments to <...> and parameter lists to (), keeping lambda numbering."""
    s = _collapse(sym, "<", ">", "<...>")
    s = _collapse(s, "(", ")", "()", skip_prefix="(anonymous namespace)")
    s = s.replace(" [clone .isra.0]", "").replace(" [clone .constprop.0]", "")
    s = s.replace("|", "\\|")
    return s if len(s) <= width else s[: width - 3] + "..."


def table(rows: list[dict], top: int, children: bool) -> str:
    if children:
        lines = ["| # | Inclusive | Self | Object | Function |", "| ---: | ---: | ---: | --- | --- |"]
        for i, r in enumerate(rows[:top], 1):
            lines.append(f"| {i} | {r['pct']:.2f}% | {r['self_pct']:.2f}% | `{r['dso']}` | `{short_symbol(r['symbol'])}` |")
    else:
        lines = ["| # | Self | Object | Function |", "| ---: | ---: | --- | --- |"]
        for i, r in enumerate(rows[:top], 1):
            lines.append(f"| {i} | {r['pct']:.2f}% | `{r['dso']}` | `{short_symbol(r['symbol'])}` |")
    return "\n".join(lines)


def benchmark_row(out: pathlib.Path) -> dict:
    """The benchmark's CSV row: case, n, ..., 'largest', seconds, area, corners..., type."""
    path = out / "benchmark-output.txt"
    if not path.is_file():
        return {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        f = line.split(",")
        if len(f) >= 6 and "largest" in f:
            k = f.index("largest")
            return {"seconds": float(f[k + 1]), "area": f[k + 2], "type": f[-1]}
    return {}


def render(out: pathlib.Path, top: int) -> str:
    meta = json.loads((out / "run.json").read_text(encoding="utf-8"))
    self_txt = (out / "perf-self.txt").read_text(encoding="utf-8", errors="replace")
    child_txt = (out / "perf-children.txt").read_text(encoding="utf-8", errors="replace")
    dso_txt = (out / "perf-dso.txt").read_text(encoding="utf-8", errors="replace")
    samples = re.search(r"# Samples: (\S+) of event '([^']+)'", self_txt)
    self_rows = parse_rows(self_txt)
    child_rows = [r for r in parse_rows(child_txt) if r["self_pct"] is not None]
    solver_rows = [r for r in child_rows if r["dso"] == SOLVER_DSO and r["symbol"] not in ENTRY_POINTS]
    library_rows = [r for r in child_rows if r["dso"] != SOLVER_DSO and not r["kernel"]
                    and r["symbol"] not in ENTRY_POINTS and not r["symbol"].startswith("0x")]
    dso_rows = [(float(m.group(1)), m.group(2)) for m in map(DSO_ROW_RE.match, dso_txt.splitlines()) if m]
    bench = benchmark_row(out)

    md = [f"# Hot spots: `{meta['case']}`, {meta['threads']} thread(s), solver `{meta['solver_rev'][:7]}`", ""]
    md += [f"- Solver `{meta['solver_rev']}`; build: {meta.get('build') or 'unknown'}"]
    if bench:
        md += [f"- `largest()` time reported by the benchmark under perf: **{bench['seconds']:.2f} s** "
               f"(area {float(bench['area']):.6f}, type {bench['type']}); wall time of the whole process "
               f"under perf {meta['wall_s_under_perf']:.1f} s"]
    md += [f"- {meta['perf_version']}, `-F {meta['freq_hz']} --call-graph {meta['call_graph']}`"
           + (f"; {samples.group(1)} samples of `{samples.group(2)}`" if samples else ""),
           f"- Record: `{meta['record_command']}`",
           "- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and "
           "`perf report --stdio --children --sort dso,symbol -g none` (inclusive), `--percent-limit 0.3`",
           f"- Case file SHA-256 `{meta['case_sha256']}`; binary SHA-256 `{meta['binary_sha256']}`", ""]
    md += ["## Samples per object", "", "| Share | Object |", "| ---: | --- |"]
    md += [f"| {p:.2f}% | `{d}` |" for p, d in dso_rows[:10]]
    md += ["", f"## Solver functions by inclusive samples (top {top})", "",
           "Time spent in the function and everything it calls, including GMP/FLINT. Entry points "
           "(`main`, `_start`) are omitted.", "", table(solver_rows, top, True), ""]
    md += [f"## Library functions by inclusive samples (top {min(top, 15)})", "",
           "The GMP / FLINT / libc entry points the solver spends its time in.", "",
           table(library_rows, min(top, 15), True), ""]
    md += [f"## All functions by self samples (top {top})", "",
           "Where the samples land. Almost all of it is arbitrary-precision arithmetic and allocation "
           "called from the solver functions above.", "", table(self_rows, top, False), ""]
    text = "\n".join(md)
    (out / "hotspots.md").write_text(text, encoding="utf-8")
    return text


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("binary", nargs="?", help="choi_benchmark built in Release with -fno-omit-frame-pointer")
    ap.add_argument("input", nargs="?", help="rings .txt or general manifest .json holding the case")
    ap.add_argument("--case", help="case ID, e.g. star-n32-s1 or g2-convex-n128-s0")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", help="output directory")
    ap.add_argument("--freq", type=int, default=999, help="perf sampling frequency (Hz)")
    ap.add_argument("--call-graph", default="fp", help="perf --call-graph mode (fp needs frame pointers)")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--solver-rev", default="")
    ap.add_argument("--build", default="", help="build description for the report")
    ap.add_argument("--perf", default="perf")
    ap.add_argument("--render-only", metavar="DIR", help="only re-render DIR/hotspots.md from its reports")
    args = ap.parse_args(argv)

    if args.render_only:
        tidy_reports(pathlib.Path(args.render_only))
        print(render(pathlib.Path(args.render_only), args.top))
        return 0
    if not (args.binary and args.input and args.case and args.out):
        ap.error("binary, input, --case and --out are required unless --render-only is given")

    from profile_runner import load_cases, ring_text  # noqa: E402  (only needed when recording)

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

    report = [args.perf, "report", "-i", str(out / "perf.data"), "--stdio", "--percent-limit", "0.3"]
    run(report + ["--no-children", "--sort", "dso,symbol", "-g", "none"], out / "perf-self.txt")
    run(report + ["--children", "--sort", "dso,symbol", "-g", "none"], out / "perf-children.txt")
    run([args.perf, "report", "-i", str(out / "perf.data"), "--stdio", "--no-children", "--sort", "dso"],
        out / "perf-dso.txt")

    meta = {
        "workload_name": f"perf-{args.case}-t{args.threads}",
        "kind": "perf-hotspots",
        "case": args.case,
        "threads": args.threads,
        "solver_rev": args.solver_rev,
        "build": args.build,
        "binary_sha256": sha256_file(binary),
        "case_sha256": sha256_file(case_file),
        "input": os.path.basename(args.input),
        "input_sha256": sha256_file(pathlib.Path(args.input)),
        "perf_version": run([args.perf, "--version"]).strip(),
        "freq_hz": args.freq,
        "call_graph": args.call_graph,
        "wall_s_under_perf": round(wall, 3),
        "machine": platform.platform(),
        "record_command": shlex.join(["perf"] + record_cmd[1:]).replace(str(out), "<out>").replace(str(binary.parent), "<build>"),
    }
    (out / "run.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    tidy_reports(out)
    text = render(out, args.top)
    print("\n".join(text.splitlines()[:20]))
    print(f"wrote {out}/hotspots.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
