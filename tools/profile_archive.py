#!/usr/bin/env python3
"""Archive profiling runs in the repository and check that cited runs are archived (#116).

GitHub Actions artifacts expire after 90 days, so a profiling run cited by a document in
``spec/`` must be committed under ``spec/profile/runs/<solver-short>/<workload>-run<id>/``
(the rule is in ``spec/profile/README.md``).

Subcommands:

  archive RUN_ID      Download a profile.yml run's artifacts with ``gh run download``, verify
                      the packed bundle against its ``.sha256`` (runs made before #116 have no
                      bundle; their raw artifact directory is used), and write it under
                      ``spec/profile/runs/<solver-short>/<workload>-run<RUN_ID>/``.
  archive --from-dir DIR --name NAME
                      Archive a local ``profile_runner.py`` output directory instead, under
                      ``spec/profile/runs/<solver-short>/<NAME>/``.
  check               Fail when a document in spec/ cites a GitHub Actions run ID that has no
                      complete archived bundle (and is not listed in spec/profile/unarchived_runs.txt),
                      or links an archived bundle under spec/profile/runs/ that is missing or incomplete.

Paths under a user's home directory (``C:\\Users\\<name>``, ``/home/<name>``, ``/Users/<name>``)
are replaced by ``<home>`` in archived text files, since the repository is public; hosted
runner paths (``/home/runner``) are kept. A Windows profile name is redacted up to the next
path separator, so names with spaces are removed whole.

A bundle counts as archived only when all of ``EXPECTED_FILES`` are present and nonempty: ``run.json`` alone
is written before the first repeat, so an interrupted run or copy is not evidence.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import posixpath
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
RUNS_DIR = pathlib.Path("spec/profile/runs")
ALLOWLIST = pathlib.Path("spec/profile/unarchived_runs.txt")
TEXT_SUFFIXES = {".json", ".jsonl", ".md", ".txt", ".log", ".csv"}
EXPECTED_FILES = ("run.json", "repeats.jsonl", "summary.csv", "report.md")
# Evidence by run.json "kind": perf_hotspots.py (#121) writes perf reports, not repeats.
EVIDENCE_BY_KIND = {
    "perf-hotspots": ("run.json", "perf-self.txt", "perf-children.txt", "perf-dso.txt", "hotspots.md"),
}
# Raw recordings stay in the Actions artifact: perf.data is binary, 3-25 MB, and readable
# only with the exact binary that was profiled.
EXCLUDED_FILES = {"perf.data", "perf.data.old"}

# A GitHub Actions run ID cited in prose: a 10-12 digit number on a line that mentions a run,
# or any actions/runs/<id> URL. Hex digests are excluded by the surrounding-character guards.
RUN_LINE_RE = re.compile(r"\bruns?\b", re.IGNORECASE)
RUN_ID_RE = re.compile(r"(?<![0-9A-Za-z.])(\d{10,12})(?![0-9A-Za-z])")
RUN_URL_RE = re.compile(r"actions/runs/(\d{6,})")
MD_LINK_RE = re.compile(r"\[[^\]]*\]\(\s*<?([^)\s>]+)>?(?:\s+[^)]*)?\)")
MD_REF_DEF_RE = re.compile(r"^\s{0,3}\[([^\]]+)\]:\s*<?([^\s>]+)>?(?:\s+.*)?$")
MD_REF_LINK_RE = re.compile(r"\[([^\]]+)\]\[([^\]]*)\]")
MD_SHORTCUT_REF_RE = re.compile(r"\[([^\]]+)\](?![(\[:])")
MD_FENCE_RE = re.compile(r"^\s{0,3}(`{3,}|~{3,})")
RUNS_PATH_RE = re.compile(
    r"\bspec/profile/runs/([0-9a-f]{7,40})/([A-Za-z0-9][A-Za-z0-9._-]{0,127})(?:/([^\s`'\"\)\],;<>]*))?"
)
ARCHIVED_DIR_RE = re.compile(r"-run(\d{6,})$")
# One portable directory name: no separators, no leading dot or dash.
BUNDLE_NAME_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
# Windows profile names may contain spaces, so that component runs to the next separator (or
# the end of a quoted string, code span or line). Match the Windows Users segment
# case-insensitively (e.g. C:\users\...), while keeping Unix /home and /Users case-sensitive.
HOME_RE = re.compile(
    r"[A-Za-z]:(?:\\\\|\\|/)+(?i:Users)(?:\\\\|\\|/)+[^\\/'\"`\r\n]+"
    r"|/(?:home|Users)/(?!runner(?:[/\s'\"]|$))[^/\s'\"]+"
)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sha256(tarball: pathlib.Path) -> str:
    """Check tarball against <tarball>.sha256 ("<hex>  <name>"); return the digest."""
    sidecar = tarball.with_name(tarball.name + ".sha256")
    if not sidecar.is_file():
        raise SystemExit(f"error: {tarball.name} has no {sidecar.name}")
    fields = sidecar.read_text(encoding="utf-8").split()
    if not fields or not re.fullmatch(r"[0-9a-f]{64}", fields[0]):
        raise SystemExit(f"error: {sidecar.name} does not hold a SHA-256 digest")
    actual = sha256_file(tarball)
    if actual != fields[0]:
        raise SystemExit(f"error: checksum mismatch for {tarball.name}: expected {fields[0]}, got {actual}")
    return actual


def safe_extract(tarball: pathlib.Path, dest: pathlib.Path) -> pathlib.Path:
    """Extract a bundle (one top-level directory) without following links or escaping dest."""
    with tarfile.open(tarball, "r:gz") as tf:
        tops = set()
        for m in tf.getmembers():
            p = pathlib.PurePosixPath(m.name)
            if p.is_absolute() or ".." in p.parts:
                raise SystemExit(f"error: unsafe member {m.name!r} in {tarball.name}")
            if not (m.isfile() or m.isdir()):
                raise SystemExit(f"error: {tarball.name} contains a non-regular member {m.name!r}")
            tops.add(p.parts[0])
        if len(tops) != 1:
            raise SystemExit(f"error: {tarball.name} must hold exactly one top-level directory")
        if hasattr(tarfile, "data_filter"):
            tf.extractall(dest, filter="data")
        else:  # Python < 3.12: members were checked above
            tf.extractall(dest)
    return dest / tops.pop()


def redact_home(text: str) -> str:
    return HOME_RE.sub("<home>", text)


def check_bundle_name(name: str) -> str:
    if not BUNDLE_NAME_RE.fullmatch(name):
        raise SystemExit(f"error: bundle name {name!r} must be one directory name of letters, digits, '.', '_' or '-'")
    return name


def _is_link_or_junction(path: pathlib.Path) -> bool:
    if path.is_symlink():
        return True
    is_junction = getattr(path, "is_junction", None)
    return bool(is_junction and is_junction())


def bundle_dest(root: pathlib.Path, solver: str, name: str) -> pathlib.Path:
    """spec/profile/runs/<solver7>/<name>, refusing symlinks/junctions or escapes from root."""
    check_bundle_name(name)
    resolved_root = root.resolve()
    runs = resolved_root / RUNS_DIR
    dest = runs / solver[:7] / name
    # Check every ancestor from resolved_root through dest before creating or replacing anything,
    # so a symlink or Windows junction at spec/, spec/profile/, or spec/profile/runs/ cannot
    # redirect writes outside the checkout.
    cur = resolved_root
    for part in (*RUNS_DIR.parts, solver[:7], name):
        cur = cur / part
        if _is_link_or_junction(cur):
            raise SystemExit(f"error: {cur} is a symbolic link or junction; refusing to write through it")
        if cur.exists() and cur.resolve() != cur:
            raise SystemExit(f"error: {cur} resolves outside {resolved_root}")
    if dest.resolve() != dest or dest.resolve().parent.parent != runs:
        raise SystemExit(f"error: {dest} resolves outside {runs}")
    return dest


def evidence_files(d: pathlib.Path) -> tuple[str, ...]:
    try:
        kind = json.loads((d / "run.json").read_text(encoding="utf-8")).get("kind")
    except (OSError, ValueError, AttributeError):
        kind = None
    return EVIDENCE_BY_KIND.get(kind, EXPECTED_FILES)


def missing_evidence(d: pathlib.Path) -> list[str]:
    missing = []
    for name in evidence_files(d):
        path = d / name
        if not path.is_file() or path.stat().st_size == 0:
            missing.append(name)
    return missing


def load_run_json(src: pathlib.Path) -> dict:
    run_json = src / "run.json"
    if not run_json.is_file():
        raise SystemExit(f"error: {src} has no run.json; is it a profile_runner.py output directory?")
    return json.loads(run_json.read_text(encoding="utf-8"))


def copy_bundle(src: pathlib.Path, dest: pathlib.Path, redact: bool) -> list[str]:
    copied = []
    for f in sorted(src.rglob("*")):
        if not f.is_file() or f.name in EXCLUDED_FILES:
            continue
        rel = f.relative_to(src)
        out = dest / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        if redact and f.suffix in TEXT_SUFFIXES:
            out.write_text(redact_home(f.read_text(encoding="utf-8", errors="replace")), encoding="utf-8", newline="\n")
        else:
            shutil.copyfile(f, out)
        copied.append(rel.as_posix())
    return copied


def find_bundle(download_dir: pathlib.Path, run_id: str) -> tuple[pathlib.Path | None, list[pathlib.Path]]:
    """Return (bundle tarball, raw output directories) from a `gh run download` tree.

    A profile.yml run since #116 has one packed bundle and an older one a single raw
    directory; a matrix run (perf-hotspots.yml, #121) has one raw directory per artifact.
    """
    tarballs = sorted(download_dir.rglob(f"profile-*-run{run_id}.tar.gz"))
    if len(tarballs) > 1:
        raise SystemExit(f"error: several bundles for run {run_id}: {[t.name for t in tarballs]}")
    raw = sorted(p.parent for p in download_dir.rglob("run.json"))
    return (tarballs[0] if tarballs else None), raw


def archive_raw_dirs(raw: list[pathlib.Path], root: pathlib.Path, run_id: str, redact: bool, force: bool) -> list[pathlib.Path]:
    """Archive each raw output directory of a run, after checking all of them first, so a
    problem with one artifact leaves nothing half-archived."""
    root = root.resolve()  # bundle_dest() paths are resolved (macOS: /var -> /private/var)
    plan = []
    for src in raw:
        meta = load_run_json(src)
        name = f"{meta.get('workload_name') or 'profile'}-run{run_id}"
        solver = str(meta.get("solver_rev") or "")
        if not re.fullmatch(r"[0-9a-f]{7,40}", solver):
            raise SystemExit(f"error: {src}/run.json solver_rev {solver!r} is not a commit SHA")
        missing = missing_evidence(src)
        if missing:
            raise SystemExit(f"error: {src} lacks {', '.join(missing)}; an incomplete run is not archived")
        dest = bundle_dest(root, solver, name)
        if dest.exists() and not force:
            raise SystemExit(f"error: {dest.relative_to(root)} already exists (use --force to replace it)")
        plan.append((src, name, dest))
    dests = [d for _, _, d in plan]
    if len(set(dests)) != len(dests):
        raise SystemExit(f"error: two artifacts of run {run_id} map to the same directory: {sorted(map(str, dests))}")
    return [archive_dir(src, root, name, None, redact, force) for src, name, _ in plan]


def archive_dir(src: pathlib.Path, root: pathlib.Path, name: str, bundle: tuple[str, str] | None,
                redact: bool, force: bool) -> pathlib.Path:
    """Copy src to spec/profile/runs/<solver7>/<name>; bundle is (sha256, original tarball name)."""
    # bundle_dest() returns a resolved path; resolve root too, so relative_to() works where the
    # temp or checkout path runs through a symlink (macOS: /var -> /private/var).
    root = root.resolve()
    meta = load_run_json(src)
    solver = str(meta.get("solver_rev") or "")
    if not re.fullmatch(r"[0-9a-f]{7,40}", solver):
        raise SystemExit(f"error: run.json solver_rev {solver!r} is not a commit SHA")
    missing = missing_evidence(src)
    if missing:
        raise SystemExit(f"error: {src} lacks {', '.join(missing)}; an incomplete run is not archived")
    dest = bundle_dest(root, solver, name)
    if dest.exists() and not force:
        raise SystemExit(f"error: {dest.relative_to(root)} already exists (use --force to replace it)")
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Stage and validate the new copy in a sibling directory first, so a failed copy or
    # validation never deletes or corrupts an existing archive.
    stage = pathlib.Path(tempfile.mkdtemp(prefix=f".{name}.stage-", dir=dest.parent))
    try:
        copied = copy_bundle(src, stage, redact)
        if bundle:
            # The original artifact's name, so that `sha256sum -c bundle.sha256` checks that file.
            digest, tarball_name = bundle
            (stage / "bundle.sha256").write_text(f"{digest}  {tarball_name}\n", encoding="utf-8", newline="\n")
        staged_missing = missing_evidence(stage)
        if staged_missing:
            raise SystemExit(f"error: staged archive lacks {', '.join(staged_missing)}")
        load_run_json(stage)  # verify redacted run.json remains valid JSON
        if not dest.exists():
            stage.rename(dest)
        else:
            suffix = stage.name.rsplit("-", 1)[-1]
            backup = dest.parent / f".{name}.backup-{suffix}"
            dest.rename(backup)
            try:
                stage.rename(dest)
            except BaseException:
                backup.rename(dest)
                raise
            shutil.rmtree(backup)
    except BaseException:
        if stage.exists():
            shutil.rmtree(stage, ignore_errors=True)
        raise
    print(f"archived {len(copied)} files to {dest.relative_to(root).as_posix()}")
    return dest


def cmd_archive(args: argparse.Namespace) -> int:
    root = pathlib.Path(args.root).resolve()
    redact = not args.keep_paths
    if args.from_dir:
        if not args.name:
            raise SystemExit("error: --from-dir needs --name (e.g. thread-sweep-local-star24)")
        check_bundle_name(args.name)
        archive_dir(pathlib.Path(args.from_dir), root, args.name, None, redact, args.force)
        return 0
    if not args.run_id or not args.run_id.isdigit():
        raise SystemExit("error: give a numeric RUN_ID, or --from-dir DIR --name NAME")
    with tempfile.TemporaryDirectory() as tmp:
        tmpd = pathlib.Path(tmp)
        cmd = ["gh", "run", "download", args.run_id, "--dir", str(tmpd / "dl")]
        if args.repo:
            cmd += ["--repo", args.repo]
        subprocess.run(cmd, check=True)
        tarball, raw = find_bundle(tmpd / "dl", args.run_id)
        if tarball is not None:
            bundle = (verify_sha256(tarball), tarball.name)
            src = safe_extract(tarball, tmpd / "x")
            print(f"verified {tarball.name} ({bundle[0]})")
            workload = str(load_run_json(src).get("workload_name") or "profile")
            archive_dir(src, root, f"{workload}-run{args.run_id}", bundle, redact, args.force)
        elif raw:
            print(f"run {args.run_id} has no packed bundle; archiving its {len(raw)} raw output "
                  f"director{'y' if len(raw) == 1 else 'ies'} (without {', '.join(sorted(EXCLUDED_FILES))})")
            archive_raw_dirs(raw, root, args.run_id, redact, args.force)
        else:
            raise SystemExit(f"error: run {args.run_id} has no run.json output among its artifacts")
    return 0


def cited_runs(root: pathlib.Path) -> dict[str, list[str]]:
    """Map run ID -> ["path:line", ...] for every run cited by a Markdown file under spec/."""
    cites: dict[str, list[str]] = {}
    for md in sorted((root / "spec").rglob("*.md")):
        if RUNS_DIR.as_posix() in md.relative_to(root).as_posix():
            continue  # archived reports cite their own run
        for no, line in enumerate(md.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            ids = set(RUN_URL_RE.findall(line))
            if RUN_LINE_RE.search(line):
                ids.update(RUN_ID_RE.findall(line))
            for rid in ids:
                cites.setdefault(rid, []).append(f"{md.relative_to(root).as_posix()}:{no}")
    return cites


def _strip_fragment_and_query(target: str) -> str:
    return target.split("#", 1)[0].split("?", 1)[0]


def _norm_md_label(label: str) -> str:
    return re.sub(r"\s+", " ", label.strip()).casefold()


def cited_bundles(root: pathlib.Path) -> dict[tuple[pathlib.PurePosixPath, pathlib.PurePosixPath], list[str]]:
    """Map (bundle_rel, target_rel) -> ["path:line", ...] for archive paths linked under spec/."""
    runs_parts = RUNS_DIR.parts
    cites: dict[tuple[pathlib.PurePosixPath, pathlib.PurePosixPath], list[str]] = {}
    for md in sorted((root / "spec").rglob("*.md")):
        md_rel = md.relative_to(root)
        if RUNS_DIR.as_posix() in md_rel.as_posix():
            continue  # archived reports cite their own run
        md_dir = md_rel.parent.as_posix()
        lines = md.read_text(encoding="utf-8", errors="replace").splitlines()

        # Pass 1: collect CommonMark link reference definitions outside fenced code blocks.
        ref_defs: dict[str, str] = {}
        ref_def_lines: set[int] = set()
        fence: str | None = None
        for no, line in enumerate(lines, 1):
            fm = MD_FENCE_RE.match(line)
            if fm:
                marker = fm.group(1)
                if fence is None:
                    fence = marker[0] * len(marker)
                elif marker[0] == fence[0] and len(marker) >= len(fence) and not line[fm.end():].strip():
                    fence = None
                continue
            if fence is not None:
                continue
            dm = MD_REF_DEF_RE.match(line)
            if dm:
                ref_def_lines.add(no)
                ref_defs.setdefault(_norm_md_label(dm.group(1)), dm.group(2))

        # Pass 2: collect inline links, used reference links (full/collapsed/shortcut), and repo-relative paths.
        fence = None
        for no, line in enumerate(lines, 1):
            fm = MD_FENCE_RE.match(line)
            if fm:
                marker = fm.group(1)
                if fence is None:
                    fence = marker[0] * len(marker)
                elif marker[0] == fence[0] and len(marker) >= len(fence) and not line[fm.end():].strip():
                    fence = None
                continue
            loc = f"{md_rel.as_posix()}:{no}"
            candidates: list[tuple[str, bool]] = []
            if fence is None and no not in ref_def_lines:
                md_targets: list[str] = []
                # Mask inline and full/collapsed reference links so shortcut matching does not re-parse them.
                masked = line
                for m in MD_LINK_RE.finditer(line):
                    md_targets.append(m.group(1))
                masked = MD_LINK_RE.sub(lambda m: " " * len(m.group(0)), masked)
                for m in MD_REF_LINK_RE.finditer(masked):
                    label = _norm_md_label(m.group(2) if m.group(2).strip() else m.group(1))
                    if label in ref_defs:
                        md_targets.append(ref_defs[label])
                masked = MD_REF_LINK_RE.sub(lambda m: " " * len(m.group(0)), masked)
                for m in MD_SHORTCUT_REF_RE.finditer(masked):
                    label = _norm_md_label(m.group(1))
                    if label in ref_defs:
                        md_targets.append(ref_defs[label])
                for raw_target in md_targets:
                    target = _strip_fragment_and_query(raw_target)
                    if not target or "://" in target or target.startswith("/"):
                        continue
                    candidates.append((posixpath.normpath(posixpath.join(md_dir, target)), True))
            if no not in ref_def_lines:
                for m in RUNS_PATH_RE.finditer(line):
                    solver, bundle = m.group(1), m.group(2)
                    sub = _strip_fragment_and_query(m.group(3) or "").rstrip(".,;:")
                    path_str = f"{RUNS_DIR.as_posix()}/{solver}/{bundle}" + (f"/{sub}" if sub else "")
                    candidates.append((posixpath.normpath(path_str), False))
            seen_on_line: set[tuple[pathlib.PurePosixPath, pathlib.PurePosixPath]] = set()
            for norm, is_md_link in candidates:
                parts = pathlib.PurePosixPath(norm).parts
                if ".." in parts or len(parts) < len(runs_parts) + 2 or parts[:len(runs_parts)] != runs_parts:
                    continue
                if any("<" in p or ">" in p for p in parts):
                    continue
                solver, bundle = parts[len(runs_parts)], parts[len(runs_parts) + 1]
                if not is_md_link and not (re.fullmatch(r"[0-9a-f]{7,40}", solver) and BUNDLE_NAME_RE.fullmatch(bundle)):
                    continue
                key = (pathlib.PurePosixPath(*parts[:len(runs_parts) + 2]), pathlib.PurePosixPath(*parts))
                if key not in seen_on_line:
                    seen_on_line.add(key)
                    cites.setdefault(key, []).append(loc)
    return cites


def archived_runs(root: pathlib.Path) -> tuple[set[str], dict[str, dict[str, list[str]]]]:
    """(run IDs with >=1 complete bundle, {run ID: {rel_bundle: missing files}} for incomplete bundles)."""
    runs = root / RUNS_DIR
    found: set[str] = set()
    incomplete: dict[str, dict[str, list[str]]] = {}
    if runs.is_dir():
        for d in sorted(runs.glob("*/*")):
            m = ARCHIVED_DIR_RE.search(d.name)
            if not (d.is_dir() and m):
                continue
            missing = missing_evidence(d)
            if missing:
                incomplete.setdefault(m.group(1), {})[d.relative_to(root).as_posix()] = missing
            else:
                found.add(m.group(1))
    return found, incomplete


def allowlisted(root: pathlib.Path) -> set[str]:
    path = root / ALLOWLIST
    if not path.is_file():
        return set()
    out = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.add(line.split()[0])
    return out


def cmd_check(args: argparse.Namespace) -> int:
    root = pathlib.Path(args.root).resolve()
    cites = cited_runs(root)
    complete, incomplete = archived_runs(root)
    allow = allowlisted(root)
    have = complete | allow
    missing = {rid: where for rid, where in cites.items() if rid not in have}
    incomplete_cited = {rid: where for rid, where in cites.items() if rid not in allow and rid in incomplete}
    run_errors = 0
    reported_incomplete: set[str] = set()
    for rid in sorted(set(missing) | set(incomplete_cited)):
        where = cites[rid]
        if rid in incomplete:
            for rel, files in sorted(incomplete[rid].items()):
                reported_incomplete.add(rel)
                run_errors += 1
                print(f"error: run {rid} is cited at {', '.join(where)} but its bundle {rel} lacks "
                      f"{', '.join(files)} (re-archive it: python3 tools/profile_archive.py archive {rid} --force)")
        elif rid in missing:
            run_errors += 1
            print(f"error: run {rid} is cited at {', '.join(where)} but has no bundle under "
                  f"{RUNS_DIR.as_posix()}/<solver-short>/<workload>-run{rid}/ "
                  f"(archive it: python3 tools/profile_archive.py archive {rid})")

    linked = cited_bundles(root)
    bad_links = 0
    for (bundle_rel, target_rel), where in sorted(linked.items()):
        bundle_str = bundle_rel.as_posix()
        bundle_dir = root / bundle_rel
        if not bundle_dir.is_dir():
            bad_links += 1
            print(f"error: linked archive bundle {bundle_str} cited at {', '.join(where)} does not exist")
            continue
        lack = missing_evidence(bundle_dir)
        if lack:
            bad_links += 1
            if bundle_str not in reported_incomplete:
                print(f"error: linked archive bundle {bundle_str} cited at {', '.join(where)} lacks {', '.join(lack)}")
            continue
        if target_rel != bundle_rel and not (root / target_rel).exists():
            bad_links += 1
            print(f"error: linked archive target {target_rel.as_posix()} cited at {', '.join(where)} does not exist")

    bad_runs = len(set(missing) | set(incomplete_cited))
    summary = f"{len(cites)} cited run(s), {len(cites) - bad_runs} archived or allow-listed, {bad_runs} missing"
    if linked:
        summary += f"; {len(linked)} linked bundle(s), {len(linked) - bad_links} complete, {bad_links} broken"
    print(summary)
    return 1 if (run_errors or bad_links) else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=str(ROOT), help="repository root (default: this checkout)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_arc = sub.add_parser("archive", help="archive a run under spec/profile/runs/")
    p_arc.add_argument("run_id", nargs="?", help="GitHub Actions run ID of a profile.yml run")
    p_arc.add_argument("--repo", default="", help="OWNER/REPO for gh (default: this checkout's remote)")
    p_arc.add_argument("--from-dir", default="", help="archive a local profile_runner.py output directory")
    p_arc.add_argument("--name", default="", help="bundle directory name for --from-dir")
    p_arc.add_argument("--keep-paths", action="store_true", help="do not redact home-directory paths")
    p_arc.add_argument("--force", action="store_true", help="replace an existing archived bundle")
    p_arc.set_defaults(func=cmd_archive)
    p_chk = sub.add_parser("check", help="fail when a run cited in spec/ is not archived")
    p_chk.set_defaults(func=cmd_check)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
