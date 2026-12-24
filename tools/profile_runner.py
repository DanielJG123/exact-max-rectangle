#!/usr/bin/env python3
"""Repeatable profiling runner for exact-max-rectangle (issue #10).

Runs independent, interleaved `choi_benchmark` invocations from either:
- a `general_manifest.json` assembled by `tools/general_corpus.py rings`,
- a dissertation `corpus.json` assembled by `tools/realistic_corpus.py`, or
- a plain `POLYGON` / `RING` text file produced by `tools/benchmark.py rings`.

Features:
- One benchmark process per (case, repeat, mode) with interleaved mode order.
- Real-time progress bar with elapsed time, moving-average ETA, outcome counters,
  and periodic heartbeats during slow invocations (newline-flushed in CI, in-place
  on interactive TTYs).
- Incremental flushing of `repeats.jsonl`, `summary.csv`, and `progress.json` so
  partial results are preserved if a job times out or fails.
- Captures `LargestStats` stages and F pruning counters via `choi_benchmark --stats`,
  per-type times from `full` mode, cohort/family breakdowns, power-law scaling fits,
  optional `experiment_assembly` operation counters, and a Markdown summary report.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import platform
import re
import shlex
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any

STAGE_PARTS = ("stage_setup", "stage_a_to_e", "stage_f_generate", "stage_f_evaluate")
COUNTER_PARTS = ("counter_f_evaluated", "counter_f_pruned", "counter_invalid_candidates")
FULL_TYPE_PARTS = ("setup", "A", "B1", "B2", "B3", "C", "D", "E", "F", "total")
# <family>-n<n>-s<seed>, or for the notched family (#156) notched-n<n>-k<k>-d<depth>-s<seed>,
# optionally translated (benchmark.py translate) with the suffix -o<offset>.
SCALING_CASE_RE = re.compile(r"^([A-Za-z0-9_]+)-n(\d+)(?:-k(\d+)-d(\d+))?-s(\d+)(?:-o([0-9e]+))?$")


def digest_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def format_duration(seconds: float) -> str:
    if not math.isfinite(seconds) or seconds < 0:
        return "--:--"
    total = int(round(seconds))
    h, rem = divmod(total, 3600)
    m, s = divmod(rem, 60)
    if h > 0:
        return f"{h:d}h{m:02d}m{s:02d}s"
    return f"{m:02d}m{s:02d}s"


def supports_unicode(stream: Any) -> bool:
    enc = getattr(stream, "encoding", None) or ""
    return "utf" in enc.lower()


def render_bar(completed: int, total: int, width: int = 24, unicode_chars: bool = True) -> str:
    if total <= 0:
        frac = 1.0
    else:
        frac = max(0.0, min(1.0, completed / total))
    filled = int(round(frac * width))
    fill_ch = "\u2588" if unicode_chars else "#"
    empty_ch = "\u2591" if unicode_chars else "-"
    return f"[{fill_ch * filled}{empty_ch * (width - filled)}] {frac * 100:5.1f}%"


def ring_text(case: dict[str, Any]) -> str:
    coords = " ".join(repr(float(x)) for pt in case["vertices"] for x in pt)
    return f"POLYGON {case['id']}\nRING {coords}\n"


# Which inputs the solver under test is expected to accept (#128).
# - "current": since #98 the public entry points accept every polygon prs::SimplePolygon
#   accepts, including non-consecutive collinear vertices. Only genuine input rejections are
#   out of scope: straight-angle vertices (three consecutive collinear vertices, rejected
#   by the polygon class), manifest cases marked scope == "rejected", and cases with an
#   expected diagnostic.
# - "general-position": the rule before #98 (v0.1.0): any collinear triple is rejected with
#   GeneralPositionError. Manifests recorded under it (in_scope_expected / in_scope) and the
#   archived #11 counts in spec/09 §9.7 reproduce with this policy.
SCOPE_POLICIES = ("current", "general-position")


def expected_in_scope(case: dict[str, Any], policy: str) -> bool:
    if policy not in SCOPE_POLICIES:
        raise ValueError(f"unknown scope policy {policy!r} (expected one of {SCOPE_POLICIES})")
    props = case.get("properties") or {}
    if case.get("scope") == "rejected" or case.get("expected_diagnostic"):
        return False
    if int(props.get("straight_vertices", 0) or 0) > 0:
        return False
    if policy == "general-position":
        if int(props.get("collinear_triples", 0) or 0) > 0:
            return False
        return bool(props.get("in_scope_expected", props.get("in_scope", True)))
    return True


def is_expected_rejection(case: dict[str, Any], message: str) -> bool:
    """Whether a solver error for this case is the input rejection its scope predicts.

    An in-scope case that errors is never an expected rejection: under the current policy a
    GeneralPositionError for a valid polygon with non-consecutive collinear vertices is a
    regression. Out-of-scope cases must fail with a matching message.
    """
    if not message:
        return False
    msg = message.lower()
    expected_diag = (case.get("expected_diagnostic") or "").lower()
    if expected_diag:
        return expected_diag in msg
    if case.get("in_scope", True):
        return False
    if case.get("scope_policy") == "general-position":
        props = case.get("properties") or {}
        if props.get("collinear_triples", 0) > 0 or int(props.get("straight_vertices", 0) or 0) > 0:
            return "collinear" in msg or "straight" in msg
    return any(word in msg for word in ("collinear", "straight", "degenerate", "simple"))


EXPECTED_DISSERTATION_COUNTS = {
    "smoke": 12,
    "core": 55,
    "stress": 4,
    "all": 59,
}


def load_cases(
    input_path: Path, tier: str | None = None, include_rejected: bool = False, scope_policy: str = "current"
) -> tuple[list[dict[str, Any]], str, dict[str, Any]]:
    """Load cases from a JSON manifest/corpus or plain POLYGON/RING text file.

    Each case gets "in_scope" (whether the solver should accept it under scope_policy) and
    "scope_policy"; the corpus metadata counts in-scope cases under the same policy.
    """
    if scope_policy not in SCOPE_POLICIES:
        raise ValueError(f"unknown scope policy {scope_policy!r} (expected one of {SCOPE_POLICIES})")
    cases, source_kind, corpus_meta = _load_cases(input_path, tier, include_rejected)
    for c in cases:
        c["scope_policy"] = scope_policy
        c["in_scope"] = expected_in_scope(c, scope_policy)
    corpus_meta["in_scope_cases"] = sum(c["in_scope"] for c in cases)
    corpus_meta["scope_policy"] = scope_policy
    return cases, source_kind, corpus_meta


def _load_cases(
    input_path: Path, tier: str | None, include_rejected: bool
) -> tuple[list[dict[str, Any]], str, dict[str, Any]]:
    text = input_path.read_text(encoding="utf-8")
    if input_path.suffix.lower() == ".json":
        payload = json.loads(text)
        raw_cases = payload["cases"]
        is_general = any("scope" in c for c in raw_cases)
        source_kind = "general_manifest" if is_general else "corpus_json"
        corpus_meta: dict[str, Any] = {
            "schema": payload.get("schema") or "",
            "profile": payload.get("profile") or "",
            "projectmir_revision": payload.get("projectmir_revision"),
            "raw_case_count": len(raw_cases),
        }
        cases: list[dict[str, Any]] = []
        for c in raw_cases:
            if tier and tier != "all" and c.get("tier") and c.get("tier") != tier:
                continue
            if is_general and not include_rejected and c.get("scope") == "rejected":
                continue
            cohort = c.get("cohort") or c.get("family") or "default"
            cases.append(
                {
                    "id": str(c["id"]),
                    "cohort": str(cohort),
                    "family": str(c.get("family") or cohort),
                    "tier": str(c.get("tier") or tier or ""),
                    "scope": str(c.get("scope") or "accepted"),
                    "vertices": [[float(pt[0]), float(pt[1])] for pt in c["vertices"]],
                    "properties": dict(c.get("properties") or {}),
                    "expected_diagnostic": c.get("expected_diagnostic") or c.get("expected_error") or "",
                }
            )
        return cases, source_kind, corpus_meta

    # Plain POLYGON / RING file
    cases = []
    name = ""
    for line in text.splitlines():
        if line.startswith("POLYGON "):
            name = line[len("POLYGON "):].strip()
        elif line.startswith("RING"):
            tokens = line[4:].split()
            if len(tokens) % 2 != 0 or len(tokens) < 6:
                raise ValueError(f"invalid RING line for case {name!r}")
            verts = [[float(tokens[i]), float(tokens[i + 1])] for i in range(0, len(tokens), 2)]
            m = SCALING_CASE_RE.match(name)
            family = m.group(1) if m else "rings"
            properties: dict[str, Any] = {"n": len(verts), "collinear_triples": 0}
            if m and m.group(3) is not None:  # notched: k reflex vertices, depth in hundredths
                properties["notches"] = int(m.group(3))
                properties["notch_depth"] = int(m.group(4)) / 100
            if m and m.group(6) is not None:  # translated by (o, o)
                properties["offset"] = float(m.group(6))
            cases.append(
                {
                    "id": name,
                    "cohort": family,
                    "family": family,
                    "tier": tier or "",
                    "scope": "accepted",
                    "vertices": verts,
                    "properties": properties,
                    "expected_diagnostic": "",
                }
            )
    corpus_meta = {
        "schema": "rings_txt",
        "profile": tier or "",
        "projectmir_revision": None,
        "raw_case_count": len(cases),
    }
    return cases, "rings_txt", corpus_meta


def load_projectmir_references(ref_path: Path | None) -> dict[str, dict[str, Any]]:
    """Load recorded ProjectMIR exact areas (method E, status solved) from JSONL."""
    if ref_path is None or not ref_path.is_file():
        return {}
    refs: dict[str, dict[str, Any]] = {}
    for line_no, line in enumerate(ref_path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        row = json.loads(line)
        if row.get("method") != "E" or row.get("status") != "solved":
            continue
        cid = str(row["case"])
        area = float(row["area"])
        if not math.isfinite(area) or area <= 0:
            raise ValueError(f"{ref_path}:{line_no}: invalid reference area for {cid!r}: {area!r}")
        if cid in refs and not math.isclose(refs[cid]["area"], area, rel_tol=1e-12, abs_tol=0.0):
            raise ValueError(f"{ref_path}:{line_no}: conflicting reference areas for {cid!r}")
        refs[cid] = {
            "area": area,
            "rectangle_type": str(row.get("rectangle_type") or ""),
        }
    return refs


def validate_corpus_profile(
    cases: list[dict[str, Any]],
    corpus_meta: dict[str, Any],
    references: dict[str, dict[str, Any]],
    expect_profile: str | None,
    require_projectmir: bool,
) -> dict[str, Any]:
    """Validate corpus profile, size, and ProjectMIR reference coverage."""
    case_ids = {c["id"] for c in cases}
    ref_covered = sorted(case_ids & set(references))
    in_scope_ids = {c["id"] for c in cases if c.get("in_scope", expected_in_scope(c, "current"))}
    ref_in_scope = sorted(in_scope_ids & set(references))

    if require_projectmir:
        if corpus_meta.get("schema") != "realistic-corpus-v1":
            raise ValueError(
                f"expected realistic-corpus-v1 schema for preassembled dissertation corpus, got {corpus_meta.get('schema')!r}"
            )
        if not corpus_meta.get("projectmir_revision"):
            raise ValueError(
                "dissertation corpus has projectmir_revision=null (looks like a --new-only subset, not the full dissertation corpus)"
            )
        if not references:
            raise ValueError(
                "dissertation corpus has no recorded ProjectMIR references (missing or empty projectmir_reference.jsonl)"
            )
        # The four #11 stress cases are new fixtures with no ProjectMIR reference areas;
        # validate provenance independently and only require case intersection on non-stress tiers.
        if expect_profile != "stress" and not ref_covered:
            raise ValueError(
                f"dissertation profile {expect_profile or 'default'!r} has 0 cases covered by projectmir_reference.jsonl"
            )

    if expect_profile:
        recorded_profile = corpus_meta.get("profile") or ""
        if recorded_profile and recorded_profile != expect_profile:
            raise ValueError(f"corpus profile mismatch: file declares {recorded_profile!r}, expected {expect_profile!r}")
        if expect_profile == "core" and any(c.get("tier") and c["tier"] != "core" for c in cases):
            raise ValueError("core profile contains non-core cases")
        if expect_profile == "stress" and any(c.get("tier") and c["tier"] != "stress" for c in cases):
            raise ValueError("stress profile contains non-stress cases")
        if require_projectmir and expect_profile in EXPECTED_DISSERTATION_COUNTS:
            want = EXPECTED_DISSERTATION_COUNTS[expect_profile]
            if len(cases) != want:
                raise ValueError(
                    f"dissertation profile {expect_profile!r} expected {want} cases, found {len(cases)}"
                )

    return {
        "schema": corpus_meta.get("schema") or "",
        "profile": expect_profile or corpus_meta.get("profile") or "",
        "projectmir_revision": corpus_meta.get("projectmir_revision"),
        "case_count": len(cases),
        "in_scope_cases": len(in_scope_ids),
        "reference_cases": len(ref_covered),
        "reference_in_scope_cases": len(ref_in_scope),
        "reference_file_cases": len(references),
    }


def run_check_only(
    binary: Path,
    cases: list[dict[str, Any]],
    references: dict[str, dict[str, Any]],
    output_csv: Path,
    timeout: float,
    progress_mode: str,
    heartbeat_seconds: float,
) -> int:
    """Run native `choi_benchmark --check` per case with timeout and ProjectMIR reference checks."""
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    failures = 0
    total = len(cases)
    started_all = time.perf_counter()
    unicode_chars = supports_unicode(sys.stdout)
    with output_csv.open("w", newline="", encoding="utf-8") as fh, tempfile.TemporaryDirectory() as scratch:
        fields = [
            "case", "cohort", "vertices", "status", "opt_count", "area", "type",
            "exact_agree", "exact_valid", "ref_area", "ref_match", "seconds", "diagnostic",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        fh.flush()
        case_file = Path(scratch) / "case.txt"
        for idx, case in enumerate(cases, start=1):
            case_file.write_text(ring_text(case), encoding="ascii")
            timed_out, rc, elapsed, stdout, stderr = run_process_with_heartbeat(
                [str(binary), "--check", str(case_file)],
                timeout=timeout,
                heartbeat_seconds=heartbeat_seconds,
            )
            ref = references.get(case["id"])
            ref_area_s = f"{ref['area']:.15g}" if ref else ""
            row: dict[str, Any] = {
                "case": case["id"],
                "cohort": case["cohort"],
                "vertices": len(case["vertices"]),
                "status": "error",
                "opt_count": "",
                "area": "",
                "type": "",
                "exact_agree": "",
                "exact_valid": "",
                "ref_area": ref_area_s,
                "ref_match": "",
                "seconds": f"{elapsed:.3f}",
                "diagnostic": "",
            }
            if timed_out:
                row["status"] = "timeout"
                row["diagnostic"] = f"timed out after {timeout:.0f}s"
                failures += 1
            elif rc != 0:
                # Honor child exit status before classifying CSV rows: a non-zero exit
                # is always an error, never an expected scope rejection.
                row["status"] = "error"
                row["diagnostic"] = (stderr.strip() or f"child exited with code {rc}")[:200]
                failures += 1
            else:
                parsed = list(csv.DictReader(io.StringIO(stdout)))
                # Native choi_benchmark --check schema uses part=check / part=error,
                # exact_agree=true/false, exact_valid=true/false, and message for errors.
                err_rows = [r for r in parsed if r.get("part") == "error"]
                check_rows = [r for r in parsed if r.get("part") == "check"]
                if not parsed or any(r.get("case") != case["id"] for r in parsed):
                    row["status"] = "error"
                    row["diagnostic"] = (stderr.strip() or f"malformed check output (exit={rc})")[:200]
                    failures += 1
                elif err_rows and not check_rows:
                    msgs = [(r.get("message") or "").strip() for r in err_rows]
                    msg = msgs[0] if len(err_rows) == 1 and len(parsed) == 1 else ""
                    is_scope = is_expected_rejection(case, msg)
                    row["status"] = "scope_rejection" if is_scope else "error"
                    row["diagnostic"] = "; ".join(m for m in msgs if m) or "empty error diagnostic"
                    if not is_scope:
                        failures += 1
                elif check_rows and not err_rows:
                    first = check_rows[0]
                    try:
                        area = float(first["area"])
                        opt_count = int(first["opt_count"])
                    except (KeyError, TypeError, ValueError):
                        area = float("nan")
                        opt_count = 0
                    agree = all(r.get("exact_agree") == "true" for r in check_rows)
                    valid = all(r.get("exact_valid") == "true" for r in check_rows)
                    oracle_ok = all(r.get("exact_oracle") in ("n/a", "ok", "") for r in check_rows)
                    count_ok = opt_count >= 1 and len(check_rows) == opt_count
                    area_ok = math.isfinite(area) and area > 0
                    row["opt_count"] = str(opt_count) if opt_count > 0 else ""
                    row["area"] = f"{area:.15g}" if area_ok else ""
                    row["type"] = first.get("type") or ""
                    row["exact_agree"] = "true" if agree else "false"
                    row["exact_valid"] = "true" if valid else "false"
                    ref_ok = True
                    if ref:
                        ref_ok = area_ok and math.isclose(area, ref["area"], rel_tol=1e-12, abs_tol=0.0)
                        row["ref_match"] = "yes" if ref_ok else "NO"
                    if not case.get("in_scope", True):
                        row["status"] = "mismatch"
                        row["diagnostic"] = (
                            f"unexpected acceptance: out of scope under "
                            f"{case.get('scope_policy', 'current')!r} policy"
                        )
                        failures += 1
                    elif agree and valid and oracle_ok and count_ok and area_ok and ref_ok:
                        row["status"] = "ok"
                    else:
                        row["status"] = "mismatch"
                        row["diagnostic"] = (
                            f"agree={agree} valid={valid} oracle_ok={oracle_ok} "
                            f"count_ok={count_ok} area_ok={area_ok} ref_ok={ref_ok}"
                        )
                        failures += 1
                else:
                    row["status"] = "error"
                    row["diagnostic"] = (stderr.strip() or f"unexpected check rows (exit={rc})")[:200]
                    failures += 1
            writer.writerow(row)
            fh.flush()
            if progress_mode != "none":
                bar = render_bar(idx, total, unicode_chars=unicode_chars)
                print(
                    f"[check] {bar} ({idx}/{total}) | elapsed {format_duration(time.perf_counter() - started_all)} | "
                    f"{case['id']} -> {row['status']}" + (f" (ref={row['ref_match']})" if row["ref_match"] else ""),
                    flush=True,
                )
    return 1 if failures else 0


def interleaved_order(modes: list[str], rep_index: int) -> list[str]:
    shift = rep_index % len(modes)
    return modes[shift:] + modes[:shift]


class ProgressReporter:
    """Streams a live progress bar to stdout/stderr and maintains progress.json."""

    def __init__(
        self,
        total: int,
        output_dir: Path,
        mode: str = "auto",
        stream: Any = None,
    ) -> None:
        self.total = total
        self.output_dir = output_dir
        self.stream = stream if stream is not None else sys.stdout
        self.start_time = time.perf_counter()
        self.completed = 0
        self.counts = {"solved": 0, "scope_rejection": 0, "timeout": 0, "error": 0}
        self.recent_durations: list[float] = []
        if mode == "auto":
            is_ci = os.environ.get("CI", "").lower() in ("1", "true", "yes") or os.environ.get("GITHUB_ACTIONS") == "true"
            self.mode = "line" if (is_ci or not getattr(self.stream, "isatty", lambda: False)()) else "tty"
        else:
            self.mode = mode
        self.unicode_chars = supports_unicode(self.stream)
        self._last_tty_len = 0

    def eta_seconds(self) -> float:
        remaining = max(0, self.total - self.completed)
        if remaining == 0:
            return 0.0
        if self.completed == 0:
            return float("nan")
        elapsed = time.perf_counter() - self.start_time
        avg = elapsed / self.completed
        return avg * remaining

    def _write_progress_json(self, last_case: str, last_mode: str, last_status: str, running: bool) -> None:
        elapsed = time.perf_counter() - self.start_time
        eta = self.eta_seconds()
        payload = {
            "completed": self.completed,
            "total": self.total,
            "percent": round((100.0 * self.completed / self.total) if self.total else 100.0, 2),
            "elapsed_s": round(elapsed, 3),
            "eta_s": round(eta, 3) if math.isfinite(eta) else None,
            "counts": dict(self.counts),
            "last_case": last_case,
            "last_mode": last_mode,
            "last_status": last_status,
            "running": running,
        }
        tmp = self.output_dir / "progress.json.tmp"
        tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        tmp.replace(self.output_dir / "progress.json")

    def heartbeat(self, case_id: str, mode_label: str, rep: int, repeats: int, call_elapsed: float, timeout: float) -> None:
        if self.mode == "none":
            return
        elapsed = time.perf_counter() - self.start_time
        bar = render_bar(self.completed, self.total, unicode_chars=self.unicode_chars)
        w = len(str(max(1, self.total)))
        line = (
            f"{bar} ({self.completed:>{w}d}/{self.total}) | "
            f"elapsed {format_duration(elapsed)} | "
            f"running {case_id} [mode={mode_label} rep={rep}/{repeats}] "
            f"{call_elapsed:.0f}s/{timeout:.0f}s..."
        )
        if self.mode == "tty":
            pad = max(0, self._last_tty_len - len(line))
            self.stream.write("\r" + line + (" " * pad))
            self._last_tty_len = len(line)
        else:
            self.stream.write(line + "\n")
        self.stream.flush()

    def update(
        self,
        case_id: str,
        mode_label: str,
        rep: int,
        repeats: int,
        record: dict[str, Any],
    ) -> None:
        self.completed += 1
        status = record.get("status", "error")
        if status in self.counts:
            self.counts[status] += 1
        else:
            self.counts["error"] += 1
        self.recent_durations.append(float(record.get("process_seconds", 0.0)))
        self._write_progress_json(case_id, mode_label, status, running=(self.completed < self.total))

        if self.mode == "none":
            return

        elapsed = time.perf_counter() - self.start_time
        eta = self.eta_seconds()
        bar = render_bar(self.completed, self.total, unicode_chars=self.unicode_chars)
        w = len(str(max(1, self.total)))
        detail = status
        if status == "solved":
            secs = record["seconds"]
            detail = f"solved {secs:.3f}s (type={record['type']}, area={record['area']:.6g}"
            counters = record.get("counters") or {}
            if "f_evaluated" in counters and "f_pruned" in counters:
                ev = int(counters["f_evaluated"])
                pr = int(counters["f_pruned"])
                tot_f = ev + pr
                pct = (100.0 * pr / tot_f) if tot_f > 0 else 0.0
                detail += f", F={ev}/{tot_f} {pct:.0f}% pruned"
            if counters.get("invalid_candidates"):
                detail += f", {counters['invalid_candidates']} REJECTED BY THE FINAL GATE"
            detail += ")"
        elif status == "timeout":
            detail = f"TIMEOUT ({record['process_seconds']:.1f}s)"
        elif status == "scope_rejection":
            detail = "scope_rejection"
        else:
            diags = record.get("diagnostics") or []
            if diags:
                detail = f"ERROR ({diags[0]})"
            else:
                detail = f"ERROR (exit={record.get('exit_code')})"

        counts_str = (
            f"ok={self.counts['solved']} rej={self.counts['scope_rejection']} "
            f"to={self.counts['timeout']} err={self.counts['error']}"
        )
        line = (
            f"{bar} ({self.completed:>{w}d}/{self.total}) | "
            f"elapsed {format_duration(elapsed)} | ETA {format_duration(eta)} | "
            f"{counts_str} | {case_id} [mode={mode_label} rep={rep}/{repeats}] -> {detail}"
        )
        if self.mode == "tty":
            pad = max(0, self._last_tty_len - len(line))
            self.stream.write("\r" + line + (" " * pad) + "\n")
            self._last_tty_len = 0
        else:
            self.stream.write(line + "\n")
        self.stream.flush()


def _drain_stream(stream: Any, chunks: list[bytes]) -> None:
    try:
        while True:
            data = stream.read(65536)
            if not data:
                break
            chunks.append(data)
    finally:
        try:
            stream.close()
        except OSError:
            pass


def run_process_with_heartbeat(
    command: list[str],
    timeout: float,
    heartbeat_seconds: float,
    on_heartbeat: Any = None,
) -> tuple[bool, int | None, float, str, str]:
    """Run subprocess capturing stdout/stderr, invoking on_heartbeat periodically."""
    started = time.perf_counter()
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out_chunks: list[bytes] = []
    err_chunks: list[bytes] = []
    t_out = threading.Thread(target=_drain_stream, args=(proc.stdout, out_chunks), daemon=True)
    t_err = threading.Thread(target=_drain_stream, args=(proc.stderr, err_chunks), daemon=True)
    t_out.start()
    t_err.start()

    timed_out = False
    next_hb = started + heartbeat_seconds if heartbeat_seconds > 0 else float("inf")
    deadline = started + timeout

    while True:
        rc = proc.poll()
        if rc is not None:
            break
        now = time.perf_counter()
        if now >= deadline:
            timed_out = True
            proc.kill()
            break
        if now >= next_hb:
            if on_heartbeat is not None:
                on_heartbeat(now - started)
            next_hb = now + heartbeat_seconds
        wait_for = min(0.25, max(0.01, deadline - now), max(0.01, next_hb - now))
        try:
            proc.wait(timeout=wait_for)
        except subprocess.TimeoutExpired:
            pass

    proc.wait()
    t_out.join(timeout=5.0)
    t_err.join(timeout=5.0)
    elapsed = time.perf_counter() - started
    stdout = b"".join(out_chunks).decode("utf-8", errors="replace")
    stderr = b"".join(err_chunks).decode("utf-8", errors="replace")
    return timed_out, (None if timed_out else proc.returncode), elapsed, stdout, stderr


def run_one(
    binary: Path,
    rings_path: Path,
    case: dict[str, Any],
    mode: str,
    timeout: float,
    use_stats: bool,
    heartbeat_seconds: float,
    on_heartbeat: Any = None,
) -> dict[str, Any]:
    if mode == "full":
        command = [str(binary), str(rings_path), "1"]
    else:
        command = [str(binary)]
        if use_stats:
            command.append("--stats")
        command.extend([str(rings_path), "1", mode])

    timed_out, rc, elapsed, stdout, stderr = run_process_with_heartbeat(
        command,
        timeout=timeout,
        heartbeat_seconds=heartbeat_seconds,
        on_heartbeat=on_heartbeat,
    )
    if timed_out:
        return {
            "status": "timeout",
            "process_seconds": elapsed,
            "stdout": stdout,
            "stderr": stderr,
        }

    record: dict[str, Any] = {
        "process_seconds": elapsed,
        "exit_code": rc,
        "stdout": stdout,
        "stderr": stderr,
    }
    rows = list(csv.DictReader(io.StringIO(stdout)))
    if rc or not rows or any(row.get("case") != case["id"] for row in rows):
        return dict(record, status="error")

    errors = [(row.get("area", "") or "").strip() for row in rows if row.get("part") == "error"]
    if errors:
        msg = errors[0] if len(errors) == 1 and len(rows) == 1 else ""
        is_scope = is_expected_rejection(case, msg)
        return dict(record, status=("scope_rejection" if is_scope else "error"), diagnostics=errors)

    target_part = "total" if mode == "full" else "largest"
    totals = [row for row in rows if row.get("part") == target_part]
    if len(totals) != 1:
        return dict(record, status="error")

    total = totals[0]
    try:
        seconds = float(total["seconds"])
        area = float(total["area"])
        corners = [float(total[f"{axis}{i}"]) for i in range(4) for axis in ("x", "y")]
        rect_type = total.get("type") or ""
        n_verts = int(total["n"])
        reflex = int(total["reflex"])
    except (KeyError, TypeError, ValueError):
        return dict(record, status="error")

    if not (all(map(math.isfinite, [seconds, area] + corners)) and seconds >= 0 and area > 0 and rect_type):
        return dict(record, status="error")

    if not case.get("in_scope", True):
        policy = case.get("scope_policy", "current")
        return dict(
            record,
            status="error",
            n=n_verts,
            reflex=reflex,
            seconds=seconds,
            area=area,
            type=rect_type,
            corners=corners,
            diagnostics=[f"unexpected acceptance: out of scope under {policy!r} policy"],
        )

    stages: dict[str, float] = {}
    counters: dict[str, int] = {}
    per_type: dict[str, float] = {}
    for row in rows:
        part = row.get("part", "")
        if part in STAGE_PARTS:
            stages[part[len("stage_"):]] = float(row["seconds"])
        elif part in COUNTER_PARTS:
            counters[part[len("counter_"):]] = int(round(float(row["seconds"])))
        elif mode == "full" and part in FULL_TYPE_PARTS:
            per_type[part] = float(row["seconds"])

    return dict(
        record,
        status="solved",
        n=n_verts,
        reflex=reflex,
        seconds=seconds,
        area=area,
        type=rect_type,
        corners=corners,
        stages=stages,
        counters=counters,
        per_type=per_type,
    )


def fit_power_law_exponent(points: list[tuple[int, float]]) -> float | None:
    """Fit alpha in log(t) = alpha * log(n) + b via ordinary least squares."""
    valid = [(math.log(n), math.log(t)) for n, t in points if n > 0 and t > 0]
    if len(valid) < 2:
        return None
    xs = [p[0] for p in valid]
    ys = [p[1] for p in valid]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    denom = sum((x - mx) ** 2 for x in xs)
    if denom <= 0:
        return None
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom


def fmt_opt(val: float | None, digits: int = 6) -> str:
    if val is None or not math.isfinite(val):
        return ""
    return f"{val:.{digits}f}"


def summarize_check_csv(check_csv: Path | None) -> dict[str, Any]:
    """Read general_corpus.py check or profile_runner --check-only CSV to surface failures."""
    if check_csv is None or not check_csv.is_file():
        return {"present": False, "rows": 0, "unexpected": []}
    with check_csv.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    unexpected: list[dict[str, str]] = []
    for r in rows:
        status = (r.get("status") or "").strip().lower()
        ok_statuses = {"ok", "rejected", "rejected_ok", "scope_rejection"}
        if status not in ok_statuses:
            unexpected.append(
                {
                    "case": r.get("case") or r.get("id") or "",
                    "status": r.get("status") or "unknown",
                    "detail": (r.get("diagnostic") or r.get("error") or r.get("message") or "")[:160],
                }
            )
    return {"present": True, "rows": len(rows), "unexpected": unexpected}


def write_summary_artifacts(
    output_dir: Path,
    metadata: dict[str, Any],
    cases: list[dict[str, Any]],
    modes: list[str],
    all_records: list[dict[str, Any]],
    progress: ProgressReporter,
    references: dict[str, dict[str, Any]] | None = None,
    check_info: dict[str, Any] | None = None,
    assembly_text: str = "",
) -> dict[str, Any]:
    """Compute and write summary.csv, per_type_summary.csv, cohort_summary.csv, scaling_summary.csv, projectmir_comparison.csv, report.md."""
    references = references or {}
    check_info = check_info or {}
    by_case_mode: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for rec in all_records:
        by_case_mode.setdefault((rec["case"], rec["mode"]), []).append(rec)

    # Precompute 1-thread medians for speedup column
    med_1t: dict[str, float] = {}
    for c in cases:
        rows = by_case_mode.get((c["id"], "1"), [])
        times = [r["seconds"] for r in rows if r["status"] == "solved"]
        if times:
            med_1t[c["id"]] = statistics.median(times)

    summary_rows: list[dict[str, Any]] = []
    with (output_dir / "summary.csv").open("w", newline="", encoding="utf-8") as fh:
        fieldnames = [
            "case", "cohort", "family", "vertices", "mode",
            "solved", "scope_rejection", "error", "timeout",
            "median_s", "min_s", "max_s", "spread_s",
            "setup_median_s", "a_to_e_median_s", "f_gen_median_s", "f_eval_median_s",
            "f_evaluated", "f_pruned", "f_pruned_pct", "speedup_vs_1t",
            "area", "type", "ref_area", "ref_match",
        ]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for c in cases:
            cid = c["id"]
            ref = references.get(cid)
            for mode in modes:
                rows = by_case_mode.get((cid, mode), [])
                solved_rows = [r for r in rows if r["status"] == "solved"]
                times = [r["seconds"] for r in solved_rows]
                med_s = statistics.median(times) if times else None
                min_s = min(times) if times else None
                max_s = max(times) if times else None
                spread_s = (max_s - min_s) if (min_s is not None and max_s is not None) else None

                def stage_med(key: str) -> float | None:
                    vals = [r["stages"][key] for r in solved_rows if key in (r.get("stages") or {})]
                    return statistics.median(vals) if vals else None

                f_ev_vals = [r["counters"]["f_evaluated"] for r in solved_rows if "f_evaluated" in (r.get("counters") or {})]
                f_pr_vals = [r["counters"]["f_pruned"] for r in solved_rows if "f_pruned" in (r.get("counters") or {})]
                f_ev = int(round(statistics.median(f_ev_vals))) if f_ev_vals else None
                f_pr = int(round(statistics.median(f_pr_vals))) if f_pr_vals else None
                f_pct = (100.0 * f_pr / (f_ev + f_pr)) if (f_ev is not None and f_pr is not None and (f_ev + f_pr) > 0) else None

                speedup = None
                if med_s and med_s > 0 and cid in med_1t and mode != "full":
                    speedup = med_1t[cid] / med_s

                ref_area_s = f"{ref['area']:.15g}" if ref else ""
                ref_match_s = ""
                if ref and solved_rows:
                    all_ok = all(
                        math.isfinite(r["area"]) and math.isclose(r["area"], ref["area"], rel_tol=1e-12, abs_tol=0.0)
                        for r in solved_rows
                    )
                    ref_match_s = "yes" if all_ok else "NO"

                row_obj = {
                    "case": cid,
                    "cohort": c["cohort"],
                    "family": c["family"],
                    "vertices": len(c["vertices"]),
                    "mode": mode,
                    "solved": sum(r["status"] == "solved" for r in rows),
                    "scope_rejection": sum(r["status"] == "scope_rejection" for r in rows),
                    "error": sum(r["status"] == "error" for r in rows),
                    "timeout": sum(r["status"] == "timeout" for r in rows),
                    "median_s": fmt_opt(med_s),
                    "min_s": fmt_opt(min_s),
                    "max_s": fmt_opt(max_s),
                    "spread_s": fmt_opt(spread_s),
                    "setup_median_s": fmt_opt(stage_med("setup")),
                    "a_to_e_median_s": fmt_opt(stage_med("a_to_e")),
                    "f_gen_median_s": fmt_opt(stage_med("f_generate")),
                    "f_eval_median_s": fmt_opt(stage_med("f_evaluate")),
                    "f_evaluated": "" if f_ev is None else str(f_ev),
                    "f_pruned": "" if f_pr is None else str(f_pr),
                    "f_pruned_pct": fmt_opt(f_pct, 2),
                    "speedup_vs_1t": fmt_opt(speedup, 3),
                    "area": f"{solved_rows[0]['area']:.15g}" if solved_rows else "",
                    "type": solved_rows[0]["type"] if solved_rows else "",
                    "ref_area": ref_area_s,
                    "ref_match": ref_match_s,
                }
                writer.writerow(row_obj)
                summary_rows.append(
                    {
                        **row_obj,
                        "_med_s": med_s,
                        "_spread_s": spread_s,
                        "_f_pct": f_pct,
                        "_speedup": speedup,
                        "_setup_s": stage_med("setup"),
                        "_a_to_e_s": stage_med("a_to_e"),
                        "_f_gen_s": stage_med("f_generate"),
                        "_f_eval_s": stage_med("f_evaluate"),
                    }
                )

    # projectmir_comparison.csv (when ProjectMIR reference areas are available)
    ref_rows: list[dict[str, Any]] = []
    if references:
        ref_mode = "1" if "1" in modes else modes[0]
        with (output_dir / "projectmir_comparison.csv").open("w", newline="", encoding="utf-8") as fh:
            fields = ["case", "cohort", "vertices", "mode", "status", "choi_area", "projectmir_area", "area_match", "choi_type", "projectmir_type"]
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            for c in cases:
                cid = c["id"]
                if cid not in references:
                    continue
                ref = references[cid]
                sub = [r for r in summary_rows if r["case"] == cid and r["mode"] == ref_mode]
                srow = sub[0] if sub else None
                status = "missing"
                if srow:
                    if srow["solved"] > 0:
                        status = "solved"
                    elif srow["scope_rejection"] > 0:
                        status = "scope_rejection"
                    elif srow["timeout"] > 0:
                        status = "timeout"
                    elif srow["error"] > 0:
                        status = "error"
                crow = {
                    "case": cid,
                    "cohort": c["cohort"],
                    "vertices": len(c["vertices"]),
                    "mode": ref_mode,
                    "status": status,
                    "choi_area": srow["area"] if srow else "",
                    "projectmir_area": f"{ref['area']:.15g}",
                    "area_match": srow["ref_match"] if srow else "",
                    "choi_type": srow["type"] if srow else "",
                    "projectmir_type": ref.get("rectangle_type", ""),
                }
                writer.writerow(crow)
                ref_rows.append(crow)

    # per_type_summary.csv (when full mode is present)
    has_full = "full" in modes
    per_type_rows: list[dict[str, Any]] = []
    if has_full:
        with (output_dir / "per_type_summary.csv").open("w", newline="", encoding="utf-8") as fh:
            fields = ["case", "cohort", "vertices"] + [f"{p}_median_s" for p in FULL_TYPE_PARTS]
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            for c in cases:
                rows = [r for r in by_case_mode.get((c["id"], "full"), []) if r["status"] == "solved"]
                if not rows:
                    continue
                item: dict[str, Any] = {"case": c["id"], "cohort": c["cohort"], "vertices": len(c["vertices"])}
                for p in FULL_TYPE_PARTS:
                    vals = [r["per_type"][p] for r in rows if p in (r.get("per_type") or {})]
                    item[f"{p}_median_s"] = fmt_opt(statistics.median(vals)) if vals else ""
                writer.writerow(item)
                per_type_rows.append(item)

    # cohort_summary.csv (separating office vs non-office / general-purpose families)
    cohorts = sorted({c["cohort"] for c in cases})
    cohort_rows: list[dict[str, Any]] = []
    with (output_dir / "cohort_summary.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = [
            "cohort", "mode", "cases", "solved_cases", "scope_rejection_cases", "error_cases", "timeout_cases",
            "total_median_s", "median_case_s", "max_case_s", "mean_f_pruned_pct", "median_speedup_vs_1t",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for cohort in cohorts:
            for mode in modes:
                sub = [r for r in summary_rows if r["cohort"] == cohort and r["mode"] == mode]
                meds = [r["_med_s"] for r in sub if r["_med_s"] is not None]
                fpcts = [r["_f_pct"] for r in sub if r["_f_pct"] is not None]
                spds = [r["_speedup"] for r in sub if r["_speedup"] is not None]
                crow = {
                    "cohort": cohort,
                    "mode": mode,
                    "cases": len(sub),
                    "solved_cases": sum(1 for r in sub if r["solved"] > 0 and r["error"] == 0 and r["timeout"] == 0),
                    "scope_rejection_cases": sum(1 for r in sub if r["scope_rejection"] > 0 and r["solved"] == 0),
                    "error_cases": sum(1 for r in sub if r["error"] > 0),
                    "timeout_cases": sum(1 for r in sub if r["timeout"] > 0),
                    "total_median_s": fmt_opt(sum(meds), 4) if meds else "",
                    "median_case_s": fmt_opt(statistics.median(meds), 4) if meds else "",
                    "max_case_s": fmt_opt(max(meds), 4) if meds else "",
                    "mean_f_pruned_pct": fmt_opt(statistics.mean(fpcts), 2) if fpcts else "",
                    "median_speedup_vs_1t": fmt_opt(statistics.median(spds), 3) if spds else "",
                }
                writer.writerow(crow)
                cohort_rows.append(crow)

    # scaling_summary.csv (per family x mode x n + fitted power-law exponent)
    scaling_groups: dict[tuple[str, str, int], list[float]] = {}
    for r in summary_rows:
        if r["_med_s"] is None:
            continue
        scaling_groups.setdefault((r["family"], r["mode"], int(r["vertices"])), []).append(r["_med_s"])

    scaling_rows: list[dict[str, Any]] = []
    family_exponents: list[dict[str, Any]] = []
    families_with_multi_n = {
        (fam, mode)
        for fam in {k[0] for k in scaling_groups}
        for mode in modes
        if len({k[2] for k in scaling_groups if k[0] == fam and k[1] == mode}) >= 2
    }
    if families_with_multi_n:
        with (output_dir / "scaling_summary.csv").open("w", newline="", encoding="utf-8") as fh:
            fields = ["family", "mode", "n", "cases", "median_s", "min_s", "max_s", "fitted_exponent"]
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            for fam, mode in sorted(families_with_multi_n):
                ns = sorted({k[2] for k in scaling_groups if k[0] == fam and k[1] == mode})
                pts = [(n, statistics.median(scaling_groups[(fam, mode, n)])) for n in ns]
                alpha = fit_power_law_exponent(pts)
                family_exponents.append({"family": fam, "mode": mode, "sizes": ns, "alpha": alpha})
                for n in ns:
                    vals = scaling_groups[(fam, mode, n)]
                    srow = {
                        "family": fam,
                        "mode": mode,
                        "n": n,
                        "cases": len(vals),
                        "median_s": fmt_opt(statistics.median(vals), 4),
                        "min_s": fmt_opt(min(vals), 4),
                        "max_s": fmt_opt(max(vals), 4),
                        "fitted_exponent": fmt_opt(alpha, 3),
                    }
                    writer.writerow(srow)
                    scaling_rows.append(srow)

    # Render Markdown report
    elapsed_total = time.perf_counter() - progress.start_time
    bar_md = render_bar(progress.completed, progress.total, width=28, unicode_chars=True)
    lines: list[str] = [
        f"# Profiling Report: `{metadata.get('workload_name', 'custom')}`",
        "",
        f"**Progress:** `{bar_md}` ({progress.completed}/{progress.total} invocations in {format_duration(elapsed_total)})  ",
        f"**Outcomes:** solved `{progress.counts['solved']}` · scope rejections `{progress.counts['scope_rejection']}` · timeouts `{progress.counts['timeout']}` · errors `{progress.counts['error']}`",
        "",
        "## Environment & Provenance",
        "",
        "| Field | Value |",
        "| --- | --- |",
        f"| Solver SHA | `{metadata.get('solver_rev', '')}` |",
        f"| Ray-shooting SHA | `{metadata.get('ray_rev', '')}` |",
        f"| Build | {metadata.get('build', '')} |",
        f"| Runner image | `{metadata.get('runner_image', 'local')}` |",
        f"| Machine / CPU | `{metadata.get('machine', '')}` / `{metadata.get('cpu', '')}` |",
        f"| Logical CPUs | `{metadata.get('logical_cpus', '')}` |",
        f"| Modes (interleaved) | `{', '.join(modes)}` × `{metadata.get('repeats', '')}` repeats (timeout `{metadata.get('timeout', '')}s`) |",
        f"| Corpus profile / size | `{metadata.get('corpus_profile', '') or metadata.get('tier', 'all')}` ({metadata.get('case_count', 0)} cases, {metadata.get('in_scope_cases', 0)} in scope under the `{metadata.get('scope_policy', 'current')}` input policy, {metadata.get('reference_cases', 0)} with ProjectMIR reference areas) |",
        f"| ProjectMIR revision | `{metadata.get('projectmir_revision') or 'none'}` |",
        f"| Input SHA-256 | `{metadata.get('corpus_sha256', '')}` |",
        f"| Binary SHA-256 | `{metadata.get('binary_sha256', '')}` |",
        "",
    ]

    # Exact verification status (never silently dropped if a check case timed out or failed)
    check_rc = check_info.get("exit_code")
    if check_rc is not None:
        check_summary = check_info.get("summary") or {}
        unexpected_checks = check_summary.get("unexpected") or []
        if check_rc == 0:
            lines.extend([
                f"> [!NOTE]\n> **Exact verification (`--check`):** PASSED (`{check_summary.get('rows', 0)}` checked cases, 0 unexpected outcomes).",
                "",
            ])
        else:
            lines.extend([
                f"> [!CAUTION]\n> **Exact verification (`--check`):** FAILED / INCOMPLETE (exit `{check_rc}`, `{len(unexpected_checks)}` unexpected/timed-out case(s) out of `{check_summary.get('rows', 0)}`). Independent timing results were still collected below.",
                "",
            ])
            if unexpected_checks:
                lines.extend([
                    "| Check Case | Status | Detail |",
                    "| --- | --- | --- |",
                ])
                for item in unexpected_checks:
                    lines.append(f"| `{item['case']}` | `{item['status']}` | {item['detail']} |")
                lines.append("")

    # Candidates rejected by the final exact containment gate (issue #155): each is a
    # generator bug, discarded without changing the answer, and must not pass unnoticed.
    gate = [(r["case"], r["mode"], r["counters"]["invalid_candidates"]) for r in all_records
            if (r.get("counters") or {}).get("invalid_candidates")]
    if gate:
        lines.extend([
            f"> [!CAUTION]\n> **Final containment gate:** `{len(gate)}` run(s) rejected candidates (a generator bug; the answers are unaffected). Cases: "
            + ", ".join(f"`{c}` ({m}: {n})" for c, m, n in gate[:20]) + (" …" if len(gate) > 20 else ""),
            "",
        ])

    if ref_rows:
        matched = sum(1 for r in ref_rows if r["area_match"] == "yes")
        mismatched = sum(1 for r in ref_rows if r["area_match"] == "NO")
        checked_n = matched + mismatched
        lines.extend([
            "## ProjectMIR Reference Area Comparison",
            "",
            f"Compared `{checked_n}` solved cases against recorded ProjectMIR exact areas (`rel_tol = 1e-12`): **{matched} matched**, **{mismatched} mismatched** (out of `{len(ref_rows)}` reference cases in this corpus; full table in `projectmir_comparison.csv`).",
            "",
        ])
        if mismatched:
            lines.extend([
                "| Case | Mode | Solver Area | ProjectMIR Area | Match |",
                "| --- | --- | ---: | ---: | --- |",
            ])
            for r in ref_rows:
                if r["area_match"] == "NO":
                    lines.append(f"| `{r['case']}` | `{r['mode']}` | `{r['choi_area']}` | `{r['projectmir_area']}` | **NO** |")
            lines.append("")
    elif metadata.get("reference_file_cases", 0) > 0:
        lines.extend([
            "## ProjectMIR Reference Area Comparison",
            "",
            f"0 cases in the selected profile (`{metadata.get('corpus_profile') or metadata.get('tier', 'all')}`) have recorded ProjectMIR reference areas (expected for the `#11` stress tier; the accompanying `projectmir_reference.jsonl` covers `{metadata.get('reference_file_cases')}` core cases).",
            "",
        ])

    max_threads = max((int(m) for m in modes if m.isdigit()), default=1)
    avail_cpus = metadata.get("logical_cpus") or 1
    if avail_cpus < max_threads:
        lines.extend([
            f"> [!WARNING]\n> Requested up to `{max_threads}` threads, but this runner reported only `{avail_cpus}` logical CPUs. Relative thread scaling above `{avail_cpus}` threads is hardware-limited.",
            "",
        ])

    lines.extend([
        "## Cohort / Family Summary",
        "",
        "| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for r in cohort_rows:
        lines.append(
            f"| {r['cohort']} | `{r['mode']}` | {r['cases']} | {r['solved_cases']} | {r['scope_rejection_cases']} | "
            f"{r['timeout_cases']} | {r['error_cases']} | {r['total_median_s']} | {r['median_case_s']} | "
            f"{r['max_case_s']} | {r['mean_f_pruned_pct']} | {r['median_speedup_vs_1t']} |"
        )
    lines.append("")

    # Stage breakdown for pruned modes
    pruned_modes = [m for m in modes if m != "full"]
    if pruned_modes:
        lines.extend([
            "## Stage Breakdown (`largest()`)",
            "",
            "| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        for m in pruned_modes:
            sub = [r for r in summary_rows if r["mode"] == m and r["_med_s"] is not None]
            if not sub:
                continue
            tot_w = sum(r["_med_s"] for r in sub)
            tot_s = sum(r["_setup_s"] for r in sub if r["_setup_s"] is not None)
            tot_ae = sum(r["_a_to_e_s"] for r in sub if r["_a_to_e_s"] is not None)
            tot_fg = sum(r["_f_gen_s"] for r in sub if r["_f_gen_s"] is not None)
            tot_fe = sum(r["_f_eval_s"] for r in sub if r["_f_eval_s"] is not None)
            ev_sum = sum(int(r["f_evaluated"]) for r in sub if r["f_evaluated"])
            pr_sum = sum(int(r["f_pruned"]) for r in sub if r["f_pruned"])
            pct = (100.0 * pr_sum / (ev_sum + pr_sum)) if (ev_sum + pr_sum) > 0 else 0.0
            lines.append(
                f"| `{m}` | {len(sub)} | {tot_w:.4f} | {tot_s:.4f} | {tot_ae:.4f} | {tot_fg:.4f} | {tot_fe:.4f} | "
                f"{ev_sum} | {pr_sum} | {pct:.1f}% |"
            )
        lines.append("")

    # Per-type totals when full mode was run
    if has_full and per_type_rows:
        lines.extend([
            "## Per-Type Totals (`largest_rectangles_by_type`, full solver)",
            "",
            "| Part | Sum of Case Medians (s) | Share of Total (%) |",
            "| --- | ---: | ---: |",
        ])
        total_sum = sum(float(r["total_median_s"]) for r in per_type_rows if r["total_median_s"])
        for p in FULL_TYPE_PARTS:
            col = f"{p}_median_s"
            s = sum(float(r[col]) for r in per_type_rows if r[col])
            share = (100.0 * s / total_sum) if total_sum > 0 else 0.0
            lines.append(f"| `{p}` | {s:.4f} | {share:.1f}% |")
        lines.append("")

    # Scaling exponents
    if family_exponents:
        lines.extend([
            "## Scaling with `n` (`t ~ n^alpha`)",
            "",
            "| Family | Mode | Sizes | Fitted Exponent `alpha` |",
            "| --- | --- | --- | ---: |",
        ])
        for item in family_exponents:
            sizes_s = ", ".join(str(x) for x in item["sizes"])
            lines.append(f"| {item['family']} | `{item['mode']}` | {sizes_s} | {fmt_opt(item['alpha'], 3)} |")
        lines.append("")

    # Slowest cases (by 1t if available, else first mode)
    ref_mode = "1" if "1" in modes else modes[0]
    slowest = sorted(
        [r for r in summary_rows if r["mode"] == ref_mode and r["_med_s"] is not None],
        key=lambda r: r["_med_s"],
        reverse=True,
    )[:10]
    if slowest:
        lines.extend([
            f"## Slowest Cases (mode `{ref_mode}`)",
            "",
            "| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |",
        ])
        for r in slowest:
            lines.append(
                f"| `{r['case']}` | {r['cohort']} | {r['vertices']} | {r['median_s']} | {r['min_s']} | "
                f"{r['max_s']} | {r['spread_s']} | `{r['type']}` | `{r['area']}` |"
            )
        lines.append("")

    # Non-solved anomalies
    issues = [r for r in summary_rows if r["error"] > 0 or r["timeout"] > 0 or r["scope_rejection"] > 0]
    if issues:
        lines.extend([
            "## Non-Solved Outcomes",
            "",
            "| Case | Mode | Solved | Scope Rejection | Timeout | Error |",
            "| --- | --- | ---: | ---: | ---: | ---: |",
        ])
        for r in issues:
            lines.append(
                f"| `{r['case']}` | `{r['mode']}` | {r['solved']} | {r['scope_rejection']} | {r['timeout']} | {r['error']} |"
            )
        lines.append("")

    if assembly_text.strip():
        lines.extend([
            "## Assembly Operation Counters (`experiment_assembly`)",
            "",
            "```text",
            assembly_text.strip(),
            "```",
            "",
        ])

    if metadata.get("command_line"):
        lines.extend([
            "## Reproduction Command",
            "",
            "```sh",
            metadata["command_line"],
            "```",
            "",
        ])

    report_md = "\n".join(lines)
    (output_dir / "report.md").write_text(report_md, encoding="utf-8")
    return {
        "summary_rows": len(summary_rows),
        "cohort_rows": len(cohort_rows),
        "scaling_rows": len(scaling_rows),
        "report_md": report_md,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("binary", type=Path, help="path to Release choi_benchmark executable")
    parser.add_argument("input", type=Path, help="general_manifest.json, corpus.json, or POLYGON/RING .txt file")
    parser.add_argument("output", type=Path, help="output directory for run artifacts")
    parser.add_argument("--solver-rev", required=True, help="resolved exact-max-rectangle commit SHA")
    parser.add_argument("--ray-rev", required=True, help="resolved pedestrian-ray-shooting commit SHA")
    parser.add_argument("--build", required=True, help="build type, compiler and dependency versions")
    parser.add_argument("--workload-name", default="custom", help="label shown in report.md")
    parser.add_argument("--runner-image", default=os.environ.get("ImageOS", "local"), help="runner image label/version")
    parser.add_argument("--tier", default=None, help="optional manifest tier filter (smoke, stress, all)")
    parser.add_argument("--include-rejected", action="store_true", help="include scope=='rejected' manifest cases")
    parser.add_argument("--scope-policy", choices=SCOPE_POLICIES, default="current",
                        help="inputs the solver is expected to accept: 'current' (collinear vertices supported "
                             "since #98) or 'general-position' (the pre-#98 rule, to reproduce archived runs)")
    parser.add_argument("--modes", nargs="+", default=["full", "1", "4"], help="modes to interleave ('full' or thread count)")
    parser.add_argument("--repeats", type=int, default=3, help="interleaved repeats per case/mode (default: 3)")
    parser.add_argument("--timeout", type=float, default=120.0, help="timeout in seconds per invocation")
    parser.add_argument("--allow-timeouts", action="store_true", help="keep timing runs successful with timeouts")
    parser.add_argument("--case", action="append", help="restrict to specific case ID(s)")
    parser.add_argument("--no-stats", action="store_true", help="do not pass --stats to choi_benchmark in pruned modes")
    parser.add_argument("--progress", choices=("auto", "line", "tty", "none"), default="auto")
    parser.add_argument("--heartbeat", type=float, default=15.0, help="seconds between live heartbeat updates (0 disables)")
    parser.add_argument("--assembly-binary", type=Path, default=None, help="optional experiment_assembly executable")
    parser.add_argument("--assembly-timeout", type=float, default=600.0, help="timeout in seconds for experiment_assembly")
    parser.add_argument("--reference-jsonl", type=Path, default=None, help="ProjectMIR reference JSONL (auto-detected next to corpus.json if present)")
    parser.add_argument("--no-auto-reference", action="store_true", help="do not auto-load sibling projectmir_reference.jsonl")
    parser.add_argument("--expect-profile", choices=("smoke", "core", "stress", "all"), default=None, help="validate corpus profile/tier composition before running")
    parser.add_argument("--require-projectmir", action="store_true", help="require full ProjectMIR-backed realistic-corpus-v1 (rejects --new-only)")
    parser.add_argument("--check-only", action="store_true", help="run choi_benchmark --check per case and write check-results.csv instead of timing")
    parser.add_argument("--check-output", type=Path, default=None, help="CSV output path for --check-only (defaults to <output>/check-results.csv)")
    parser.add_argument("--check-exit-code", type=int, default=None, help="exit code of a prior exact verification step to record in report.md")
    parser.add_argument("--check-results-csv", type=Path, default=None, help="CSV from a prior exact verification step to summarize in report.md")
    parser.add_argument("--summary-file", type=Path, default=None, help="append Markdown report here (e.g. $GITHUB_STEP_SUMMARY)")
    parser.add_argument("--overwrite", action="store_true", help="allow writing into an existing output directory")
    args = parser.parse_args(argv)

    if args.repeats < 1 or not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("--repeats and --timeout must be positive")
    for m in args.modes:
        if m != "full" and (not m.isdigit() or int(m) < 1):
            parser.error(f"invalid mode {m!r}: expected 'full' or positive integer thread count")
    if len(set(args.modes)) != len(args.modes):
        parser.error("--modes must be distinct")

    binary = args.binary.resolve(strict=True)
    input_path = args.input.resolve(strict=True)
    cases, source_kind, corpus_meta = load_cases(input_path, tier=args.tier, include_rejected=args.include_rejected,
                                                 scope_policy=args.scope_policy)

    known = {c["id"] for c in cases}
    if len(known) != len(cases):
        parser.error("duplicate case IDs in input")
    if args.case:
        missing = sorted(set(args.case) - known)
        if missing:
            parser.error(f"unknown requested case ID(s): {', '.join(missing)}")
        selected = set(args.case)
        cases = [c for c in cases if c["id"] in selected]
    if not cases:
        parser.error("no cases selected")

    ref_path: Path | None = args.reference_jsonl
    if ref_path is None and not args.no_auto_reference and input_path.suffix.lower() == ".json":
        sibling = input_path.parent / "projectmir_reference.jsonl"
        if sibling.is_file():
            ref_path = sibling
    try:
        references = load_projectmir_references(ref_path)
        profile_summary = validate_corpus_profile(
            cases=cases,
            corpus_meta=corpus_meta,
            references=references,
            expect_profile=args.expect_profile,
            require_projectmir=args.require_projectmir,
        )
    except ValueError as exc:
        parser.error(str(exc))

    if args.check_only:
        out_csv = args.check_output or (args.output / "check-results.csv")
        return run_check_only(
            binary=binary,
            cases=cases,
            references=references,
            output_csv=out_csv,
            timeout=args.timeout,
            progress_mode=args.progress,
            heartbeat_seconds=args.heartbeat,
        )

    if args.output.exists() and not args.overwrite:
        parser.error(f"output directory already exists: {args.output} (pass --overwrite to reuse)")
    args.output.mkdir(parents=True, exist_ok=True)

    check_info: dict[str, Any] = {}
    if args.check_exit_code is not None or args.check_results_csv is not None:
        check_info = {
            "exit_code": args.check_exit_code if args.check_exit_code is not None else 0,
            "csv": str(args.check_results_csv) if args.check_results_csv else "",
            "summary": summarize_check_csv(args.check_results_csv),
        }

    metadata = {
        "workload_name": args.workload_name,
        "source_kind": source_kind,
        "tier": args.tier or "all",
        "corpus_schema": profile_summary["schema"],
        "corpus_profile": profile_summary["profile"],
        "projectmir_revision": profile_summary["projectmir_revision"],
        "scope_policy": args.scope_policy,
        "in_scope_cases": profile_summary["in_scope_cases"],
        "reference_cases": profile_summary["reference_cases"],
        "reference_in_scope_cases": profile_summary["reference_in_scope_cases"],
        "reference_file_cases": profile_summary["reference_file_cases"],
        "reference_jsonl": str(ref_path.resolve()) if (ref_path and ref_path.is_file()) else "",
        "verification": check_info,
        "solver_rev": args.solver_rev,
        "ray_rev": args.ray_rev,
        "build": args.build,
        "runner_image": args.runner_image,
        "binary": str(binary),
        "binary_sha256": digest_file(binary),
        "corpus": str(input_path),
        "corpus_sha256": digest_file(input_path),
        "machine": platform.platform(),
        "cpu": os.environ.get("PROCESSOR_IDENTIFIER") or platform.processor() or "unknown",
        "logical_cpus": os.cpu_count(),
        "modes": args.modes,
        "repeats": args.repeats,
        "timeout": args.timeout,
        "use_stats": not args.no_stats,
        "case_count": len(cases),
        "cases": [c["id"] for c in cases],
        "command_line": shlex.join([sys.executable, *sys.argv]),
    }
    (args.output / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")

    total_invocations = len(cases) * args.repeats * len(args.modes)
    progress = ProgressReporter(total_invocations, args.output, mode=args.progress)
    progress._write_progress_json("", "", "starting", running=True)

    max_threads = max((int(m) for m in args.modes if m.isdigit()), default=1)
    avail_cpus = os.cpu_count() or 1
    if args.progress != "none":
        print(
            f"Profiling {args.workload_name}: {len(cases)} cases x {args.repeats} repeats x "
            f"{len(args.modes)} modes ({', '.join(args.modes)}) = {total_invocations} invocations "
            f"(timeout={args.timeout:.0f}s, CPUs={avail_cpus})",
            flush=True,
        )
        if avail_cpus < max_threads:
            print(
                f"WARNING: requested up to {max_threads} threads but only {avail_cpus} logical CPUs are available.",
                flush=True,
            )

    all_records: list[dict[str, Any]] = []
    failures = False
    with (args.output / "repeats.jsonl").open("w", encoding="utf-8") as raw_fh, tempfile.TemporaryDirectory() as scratch:
        rings_file = Path(scratch) / "case.txt"
        for case in cases:
            rings_file.write_text(ring_text(case), encoding="ascii")
            for rep in range(args.repeats):
                for mode in interleaved_order(args.modes, rep):
                    def hb(call_elapsed: float, _cid: str = case["id"], _m: str = mode, _r: int = rep + 1) -> None:
                        progress.heartbeat(_cid, _m, _r, args.repeats, call_elapsed, args.timeout)

                    rec = run_one(
                        binary=binary,
                        rings_path=rings_file,
                        case=case,
                        mode=mode,
                        timeout=args.timeout,
                        use_stats=(not args.no_stats),
                        heartbeat_seconds=args.heartbeat,
                        on_heartbeat=hb,
                    )
                    ref = references.get(case["id"])
                    ref_match = ""
                    if ref and rec["status"] == "solved":
                        ok_ref = math.isfinite(rec["area"]) and math.isclose(
                            rec["area"], ref["area"], rel_tol=1e-12, abs_tol=0.0
                        )
                        ref_match = "yes" if ok_ref else "NO"
                        if not ok_ref:
                            failures = True
                    full_rec = dict(
                        rec,
                        case=case["id"],
                        cohort=case["cohort"],
                        mode=mode,
                        repeat=rep + 1,
                        ref_area=(ref["area"] if ref else None),
                        ref_match=ref_match,
                    )
                    all_records.append(full_rec)
                    raw_fh.write(json.dumps(full_rec, allow_nan=False) + "\n")
                    raw_fh.flush()
                    if rec["status"] == "error" or (rec["status"] == "timeout" and not args.allow_timeouts):
                        failures = True
                    progress.update(case["id"], mode, rep + 1, args.repeats, full_rec)
            # Flush partial summaries after every case so timeouts/cancellations keep complete tables.
            write_summary_artifacts(
                args.output,
                metadata,
                cases,
                args.modes,
                all_records,
                progress,
                references=references,
                check_info=check_info,
            )

    assembly_text = ""
    if args.assembly_binary:
        asm_bin = args.assembly_binary.resolve(strict=True)
        with tempfile.TemporaryDirectory() as scratch:
            all_rings = Path(scratch) / "all_cases.txt"
            all_rings.write_text("".join(ring_text(c) for c in cases), encoding="ascii")
            if args.progress != "none":
                print(f"Running experiment_assembly on {len(cases)} cases (timeout={args.assembly_timeout:.0f}s)...", flush=True)
            timed_out, rc, asm_elapsed, asm_out, asm_err = run_process_with_heartbeat(
                [str(asm_bin), str(all_rings), "incremental"],
                timeout=args.assembly_timeout,
                heartbeat_seconds=args.heartbeat,
                on_heartbeat=(
                    (lambda s: print(f"  experiment_assembly still running ({s:.0f}s/{args.assembly_timeout:.0f}s)...", flush=True))
                    if args.progress != "none"
                    else None
                ),
            )
            assembly_text = asm_out + (f"\n[stderr]\n{asm_err}" if asm_err.strip() else "")
            if timed_out:
                assembly_text += f"\n[experiment_assembly timed out after {asm_elapsed:.1f}s]\n"
            elif rc:
                assembly_text += f"\n[experiment_assembly exited with code {rc}]\n"
            (args.output / "assembly_counters.txt").write_text(assembly_text, encoding="utf-8")

    summary_info = write_summary_artifacts(
        args.output,
        metadata,
        cases,
        args.modes,
        all_records,
        progress,
        references=references,
        check_info=check_info,
        assembly_text=assembly_text,
    )
    if args.summary_file:
        with args.summary_file.open("a", encoding="utf-8") as sfh:
            sfh.write(summary_info["report_md"] + "\n")

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
