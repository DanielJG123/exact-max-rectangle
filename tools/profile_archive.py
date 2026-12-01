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
                      archived bundle (and is not listed in spec/profile/unarchived_runs.txt).

Paths under a user's home directory (``C:\\Users\\<name>``, ``/home/<name>``, ``/Users/<name>``)
are replaced by ``<home>`` in archived text files, since the repository is public; hosted
runner paths (``/home/runner``) are kept.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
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

# A GitHub Actions run ID cited in prose: a 10-12 digit number on a line that mentions a run,
# or any actions/runs/<id> URL. Hex digests are excluded by the surrounding-character guards.
RUN_LINE_RE = re.compile(r"\bruns?\b", re.IGNORECASE)
RUN_ID_RE = re.compile(r"(?<![0-9A-Za-z.])(\d{10,12})(?![0-9A-Za-z])")
RUN_URL_RE = re.compile(r"actions/runs/(\d{6,})")
ARCHIVED_DIR_RE = re.compile(r"-run(\d{6,})$")
HOME_RE = re.compile(
    r"[A-Za-z]:(?:\\\\|\\|/)+Users(?:\\\\|\\|/)+[^\\/\s'\"]+"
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


def load_run_json(src: pathlib.Path) -> dict:
    run_json = src / "run.json"
    if not run_json.is_file():
        raise SystemExit(f"error: {src} has no run.json; is it a profile_runner.py output directory?")
    return json.loads(run_json.read_text(encoding="utf-8"))


def copy_bundle(src: pathlib.Path, dest: pathlib.Path, redact: bool) -> list[str]:
    copied = []
    for f in sorted(src.rglob("*")):
        if not f.is_file():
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


def find_bundle(download_dir: pathlib.Path, run_id: str) -> tuple[pathlib.Path | None, pathlib.Path | None]:
    """Return (bundle tarball, raw directory) from a `gh run download` tree."""
    tarballs = sorted(download_dir.rglob(f"profile-*-run{run_id}.tar.gz"))
    if len(tarballs) > 1:
        raise SystemExit(f"error: several bundles for run {run_id}: {[t.name for t in tarballs]}")
    raw = sorted(p.parent for p in download_dir.rglob("run.json"))
    return (tarballs[0] if tarballs else None), (raw[0] if len(raw) == 1 else None)


def archive_dir(src: pathlib.Path, root: pathlib.Path, name: str, bundle_sha: str | None, redact: bool, force: bool) -> pathlib.Path:
    meta = load_run_json(src)
    solver = str(meta.get("solver_rev") or "")
    if not re.fullmatch(r"[0-9a-f]{7,40}", solver):
        raise SystemExit(f"error: run.json solver_rev {solver!r} is not a commit SHA")
    dest = root / RUNS_DIR / solver[:7] / name
    if dest.exists():
        if not force:
            raise SystemExit(f"error: {dest.relative_to(root)} already exists (use --force to replace it)")
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    copied = copy_bundle(src, dest, redact)
    if bundle_sha:
        (dest / "bundle.sha256").write_text(f"{bundle_sha}  {name}.tar.gz\n", encoding="utf-8", newline="\n")
    missing = [f for f in EXPECTED_FILES if f not in copied]
    if missing:
        print(f"warning: {dest.relative_to(root)} lacks {', '.join(missing)}", file=sys.stderr)
    print(f"archived {len(copied)} files to {dest.relative_to(root).as_posix()}")
    return dest


def cmd_archive(args: argparse.Namespace) -> int:
    root = pathlib.Path(args.root).resolve()
    redact = not args.keep_paths
    if args.from_dir:
        if not args.name:
            raise SystemExit("error: --from-dir needs --name (e.g. thread-sweep-local-star24)")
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
        bundle_sha = None
        if tarball is not None:
            bundle_sha = verify_sha256(tarball)
            src = safe_extract(tarball, tmpd / "x")
            print(f"verified {tarball.name} ({bundle_sha})")
        elif raw is not None:
            print(f"run {args.run_id} has no packed bundle (made before #116); archiving its raw artifact")
            src = raw
        else:
            raise SystemExit(f"error: run {args.run_id} has no profile_runner.py output among its artifacts")
        workload = str(load_run_json(src).get("workload_name") or "profile")
        archive_dir(src, root, f"{workload}-run{args.run_id}", bundle_sha, redact, args.force)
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


def archived_runs(root: pathlib.Path) -> set[str]:
    runs = root / RUNS_DIR
    found = set()
    if runs.is_dir():
        for d in runs.glob("*/*"):
            m = ARCHIVED_DIR_RE.search(d.name)
            if d.is_dir() and m and (d / "run.json").is_file():
                found.add(m.group(1))
    return found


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
    have = archived_runs(root) | allowlisted(root)
    missing = {rid: where for rid, where in cites.items() if rid not in have}
    for rid, where in sorted(missing.items()):
        print(f"error: run {rid} is cited at {', '.join(where)} but has no bundle under "
              f"{RUNS_DIR.as_posix()}/<solver-short>/<workload>-run{rid}/ "
              f"(archive it: python3 tools/profile_archive.py archive {rid})")
    print(f"{len(cites)} cited run(s), {len(cites) - len(missing)} archived or allow-listed, {len(missing)} missing")
    return 1 if missing else 0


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
