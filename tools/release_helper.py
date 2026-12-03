#!/usr/bin/env python3
"""Release helper for exact-max-rectangle (issues #46 and #48).

Subcommands:
  check-metadata      Verify version consistency across git tag, CMakeLists.txt,
                      CITATION.cff, and optional pyproject.toml; emit workflow outputs.
  verify-cpp-archive  Inspect a built CPack .tar.gz archive for required files,
                      clean layout, and absence of leaked build paths or dependency headers.
  render-notes        Build Markdown release notes with C++ (and optional Python)
                      installation and checksum verification instructions.
  fetch-prs           Download the pinned pedestrian-ray-shooting release archive (the
                      version in CMakeLists.txt's GIT_TAG comment), verify its SHA-256
                      against tools/prs-release.sha256 and the upstream checksum files when
                      published, and extract it to a prefix (#117, #119).
"""
from __future__ import annotations

import argparse
import hashlib
import os
import pathlib
import re
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

PRS_REPO = "DanielJG123/pedestrian-ray-shooting"
PRS_BASE_URL = f"https://github.com/{PRS_REPO}/releases/download"
# Pinned digests of upstream release archives, one "<sha256>  <asset>" line per version. A
# pin moved in CMakeLists.txt to a release with no line here is verified against the
# upstream SHA256SUMS.txt / <asset>.sha256 alone; a release with neither is refused.
PRS_PIN_FILE = pathlib.Path("tools/prs-release.sha256")

SEMVER_TAG_RE = re.compile(r"^v(\d+\.\d+\.\d+)(?:-([0-9A-Za-z.-]+))?$")
CMAKE_VERSION_RE = re.compile(r"project\s*\(\s*choi_exact\s+VERSION\s+(\d+\.\d+\.\d+)\b")
# The minimum ray-shooting version, in full (0.2.1, not 0.2): with its SameMinorVersion
# compatibility that accepts 0.2.1 and later 0.2.x and rejects 0.2.0.
PRS_FIND_RE = re.compile(r"find_package\s*\(\s*pedestrian_ray_shooting\s+(\d+\.\d+(?:\.\d+)?)\b")
PRS_DEP_RE = re.compile(r"find_dependency\s*\(\s*pedestrian_ray_shooting\s+(\d+\.\d+(?:\.\d+)?)\b")
PACKAGE_CONFIG_IN = pathlib.PurePosixPath("cmake/choi_exactConfig.cmake.in")
PRS_TAG_RE = re.compile(r"GIT_TAG\s+([0-9a-f]{40})\s*\)\s*#\s*v(\d+\.\d+\.\d+)")
CITATION_VERSION_RE = re.compile(r"^version:\s*[\"']?(\d+\.\d+\.\d+)[\"']?\s*$", re.MULTILINE)
PYPROJECT_VERSION_RE = re.compile(
    r"(?ms)^\[project\]\s.*?^version\s*=\s*[\"'](\d+\.\d+\.\d+)(?:[^\"']*)[\"']"
)


PYPROJECT_STATIC_VERSION_RE = re.compile(
    r"(?ms)^\[project\]\s.*?^version\s*=\s*[\"']([^\"']+)[\"']"
)


def pep440_version(tag: str) -> str:
    """Map vX.Y.Z[-pre] to its normalized PEP 440 version (e.g. v1.0.0-rc.1 -> 1.0.0rc1)."""
    m = SEMVER_TAG_RE.match(tag)
    if not m:
        raise SystemExit(f"error: release tag '{tag}' must match vX.Y.Z or vX.Y.Z-prerelease")
    base, pre = m.group(1), m.group(2)
    if not pre:
        return base
    pm = re.fullmatch(r"(alpha|a|beta|b|rc|c|pre|preview)[.-]?(\d+)", pre)
    if not pm:
        raise SystemExit(
            f"error: prerelease '{pre}' has no PEP 440 equivalent (use a/b/rc, e.g. -rc.1)"
        )
    kind = {"alpha": "a", "a": "a", "beta": "b", "b": "b"}.get(pm.group(1), "rc")
    return f"{base}{kind}{int(pm.group(2))}"


def parse_cmake(root: pathlib.Path) -> tuple[str, str, str, str, str]:
    """(choi_exact version, ray-shooting major.minor, minimum version, pinned SHA, pinned version).

    The minimum must be stated the same way in CMakeLists.txt (find_package) and in the
    installed package's config (find_dependency), and must equal the pinned release, so the
    source build, the installed package and the release notes cannot disagree.
    """
    text = (root / "CMakeLists.txt").read_text(encoding="utf-8")
    m_ver = CMAKE_VERSION_RE.search(text)
    if not m_ver:
        raise SystemExit("error: could not parse choi_exact VERSION from CMakeLists.txt")
    m_prs_min = PRS_FIND_RE.search(text)
    if not m_prs_min:
        raise SystemExit("error: could not parse the pedestrian_ray_shooting version in CMakeLists.txt's find_package")
    m_prs_tag = PRS_TAG_RE.search(text)
    if not m_prs_tag:
        raise SystemExit("error: could not parse pinned pedestrian-ray-shooting GIT_TAG from CMakeLists.txt")
    prs_min, prs_version = m_prs_min.group(1), m_prs_tag.group(2)
    config_in = root / PACKAGE_CONFIG_IN
    m_dep = PRS_DEP_RE.search(config_in.read_text(encoding="utf-8")) if config_in.is_file() else None
    if not m_dep:
        raise SystemExit(f"error: could not parse the pedestrian_ray_shooting find_dependency in {PACKAGE_CONFIG_IN}")
    if m_dep.group(1) != prs_min:
        raise SystemExit(
            f"error: {PACKAGE_CONFIG_IN} requires pedestrian_ray_shooting {m_dep.group(1)} but "
            f"CMakeLists.txt's find_package requires {prs_min}; state the same minimum in both"
        )
    if prs_min != prs_version:
        raise SystemExit(
            f"error: the minimum pedestrian_ray_shooting version ({prs_min}) is not the pinned "
            f"release (v{prs_version}); require the full pinned version, e.g. {prs_version}"
        )
    prs_minor = ".".join(prs_min.split(".")[:2])
    return m_ver.group(1), prs_minor, prs_min, m_prs_tag.group(1), prs_version


def prs_asset_name(version: str) -> str:
    return f"pedestrian-ray-shooting-{version}.tar.gz"


def pinned_prs_sha256(root: pathlib.Path, version: str) -> str:
    """The digest pinned in tools/prs-release.sha256 for this version's archive, or ''."""
    path = root / PRS_PIN_FILE
    if not path.is_file():
        return ""
    asset = prs_asset_name(version)
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("#", 1)[0].split()
        if len(fields) == 2 and fields[1].lstrip("*") == asset:
            if not re.fullmatch(r"[0-9a-f]{64}", fields[0]):
                raise SystemExit(f"error: {PRS_PIN_FILE} has a malformed digest for {asset}")
            return fields[0]
    return ""


def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: pathlib.Path, optional: bool = False) -> bool:
    """Fetch url to dest (3 tries). A 404 returns False when optional; anything else raises."""
    if url.startswith("file:") and not pathlib.Path(urllib.request.url2pathname(urllib.parse.urlparse(url).path)).is_file():
        if optional:
            return False  # local mirrors (tests): a missing file is a 404
        raise SystemExit(f"error: {url} not found")
    err: Exception | None = None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp, dest.open("wb") as out:
                while chunk := resp.read(1 << 16):
                    out.write(chunk)
            return True
        except urllib.error.HTTPError as e:
            if e.code == 404:
                if optional:
                    return False
                raise SystemExit(f"error: {url} not found (404): is the release asset published?")
            err = e
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            err = e
        time.sleep(2 * (attempt + 1))
    raise SystemExit(f"error: could not download {url}: {err}")


def upstream_digests(text: str, asset: str) -> list[str]:
    """Digests for asset in a sha256sum-format file ("<hex>  <name>" or "<hex> *<name>")."""
    out = []
    for line in text.splitlines():
        fields = line.split()
        if len(fields) >= 2 and fields[-1].lstrip("*") == asset and re.fullmatch(r"[0-9a-f]{64}", fields[0]):
            out.append(fields[0])
        elif len(fields) == 1 and re.fullmatch(r"[0-9a-f]{64}", fields[0]):
            out.append(fields[0])  # a bare <asset>.sha256 holding only the digest
    return out


def cmd_fetch_prs(args: argparse.Namespace) -> int:
    root = pathlib.Path(args.root).resolve()
    _, _, _, _, version = parse_cmake(root)
    asset = prs_asset_name(version)
    base = f"{args.base_url.rstrip('/')}/v{version}"
    dest = pathlib.Path(args.dest).resolve()
    top = f"pedestrian-ray-shooting-{version}"
    prefix = dest / top
    # Never extract over an earlier prefix: a stale file there could satisfy the checks below
    # for an archive that lacks it.
    if prefix.exists():
        raise SystemExit(f"error: {prefix} already exists; fetch into an empty --dest")
    dest.mkdir(parents=True, exist_ok=True)
    work = pathlib.Path(tempfile.mkdtemp(prefix=".fetch-prs-", dir=dest))
    try:
        dl = work / "download"
        dl.mkdir()
        tarball = dl / asset
        download(f"{base}/{asset}", tarball)
        actual = sha256_of(tarball)

        # Every source must agree: --expect-sha256 (a digest an earlier job resolved, so all jobs
        # use one archive), the local pin, and each upstream checksum file. A file listing two
        # different digests for the asset is refused outright, whichever comes first.
        expected: list[tuple[str, str]] = []
        if args.expect_sha256:
            expected.append(("--expect-sha256", args.expect_sha256.lower()))
        pinned = pinned_prs_sha256(root, version)
        if pinned:
            expected.append((PRS_PIN_FILE.as_posix(), pinned))
        for name in ("SHA256SUMS.txt", f"{asset}.sha256"):
            if download(f"{base}/{name}", dl / name, optional=True):
                digests = upstream_digests((dl / name).read_text(encoding="utf-8", errors="replace"), asset)
                if not digests:
                    raise SystemExit(f"error: upstream {name} has no digest for {asset}")
                if len(set(digests)) > 1:
                    raise SystemExit(f"error: upstream {name} lists conflicting digests for {asset}: {sorted(set(digests))}")
                expected += [(f"upstream {name}", d) for d in digests]
        if not any(source != "--expect-sha256" for source, _ in expected):
            raise SystemExit(
                f"error: no checksum to verify {asset} against: v{version} publishes no SHA256SUMS.txt "
                f"or {asset}.sha256, and {PRS_PIN_FILE} has no line for it. Add "
                f"'<sha256>  {asset}' to {PRS_PIN_FILE} after checking the archive."
            )
        for source, digest in expected:
            if digest != actual:
                raise SystemExit(f"error: checksum mismatch for {asset}: {source} says {digest}, downloaded {actual}")
        print(f"verified {asset} sha256 {actual} against {', '.join(dict.fromkeys(s for s, _ in expected))}")

        # Extract into the fresh work directory, validate there, then move the prefix into place.
        staging = work / "x"
        with tarfile.open(tarball, "r:gz") as tf:
            for m in tf.getmembers():
                p = pathlib.PurePosixPath(m.name)
                if p.is_absolute() or ".." in p.parts or p.parts[0] != top or not (m.isfile() or m.isdir()):
                    raise SystemExit(f"error: unexpected member {m.name!r} in {asset}")
            if hasattr(tarfile, "data_filter"):
                tf.extractall(staging, filter="data")
            else:
                tf.extractall(staging)
        cfg_version = staging / top / "lib/cmake/pedestrian_ray_shooting/pedestrian_ray_shootingConfigVersion.cmake"
        if not cfg_version.is_file():
            raise SystemExit(f"error: {asset} has no CMake package ({cfg_version.relative_to(staging).as_posix()})")
        if f'set(PACKAGE_VERSION "{version}")' not in cfg_version.read_text(encoding="utf-8"):
            raise SystemExit(f"error: {asset}'s CMake package does not declare version {version}")
        if prefix.exists():
            raise SystemExit(f"error: {prefix} appeared during the fetch; refusing to replace it")
        os.replace(staging / top, prefix)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    outputs = {"prefix": prefix.as_posix(), "sha256": actual, "asset": asset, "version": version}
    for k, v in outputs.items():
        print(f"{k}={v}")
    if args.github_output:
        with open(args.github_output, "a", encoding="utf-8") as fh:
            for k, v in outputs.items():
                fh.write(f"{k}={v}\n")
    return 0


def parse_citation(root: pathlib.Path) -> str:
    text = (root / "CITATION.cff").read_text(encoding="utf-8")
    m = CITATION_VERSION_RE.search(text)
    if not m:
        raise SystemExit("error: could not parse version from CITATION.cff")
    return m.group(1)


def cmd_check_metadata(args: argparse.Namespace) -> int:
    root = pathlib.Path(args.root).resolve()
    cmake_version, prs_minor, prs_min_version, prs_git_tag, prs_version = parse_cmake(root)
    citation_version = parse_citation(root)

    if citation_version != cmake_version:
        raise SystemExit(
            f"error: CITATION.cff version ({citation_version}) does not match "
            f"CMakeLists.txt version ({cmake_version})"
        )

    pyproject = root / "pyproject.toml"
    has_python = pyproject.is_file()
    py_text = pyproject.read_text(encoding="utf-8") if has_python else ""

    tag = (args.tag or "").strip()
    if tag:
        m_tag = SEMVER_TAG_RE.match(tag)
        if not m_tag:
            raise SystemExit(f"error: release tag '{tag}' must match vX.Y.Z or vX.Y.Z-prerelease")
        tag_base = m_tag.group(1)
        is_prerelease = m_tag.group(2) is not None
        if tag_base != cmake_version:
            raise SystemExit(
                f"error: release tag '{tag}' (base {tag_base}) does not match "
                f"CMakeLists.txt version ({cmake_version})"
            )
    else:
        tag = f"v{cmake_version}"
        is_prerelease = False

    py_version = pep440_version(tag)
    if has_python:
        m_py = PYPROJECT_STATIC_VERSION_RE.search(py_text)
        if not m_py:
            raise SystemExit(
                "error: pyproject.toml must declare a static [project] version "
                "(dynamic versions are not accepted for releases)"
            )
        if m_py.group(1) != py_version:
            raise SystemExit(
                f"error: pyproject.toml version ({m_py.group(1)}) does not match the "
                f"PEP 440 version for tag '{tag}' ({py_version})"
            )

    outputs = {
        "version": cmake_version,
        "tag": tag,
        "is_prerelease": "true" if is_prerelease else "false",
        "py_version": py_version,
        "has_python": "true" if has_python else "false",
        "prs_minor": prs_minor,
        "prs_min_version": prs_min_version,
        "prs_version": prs_version,
        "prs_git_tag": prs_git_tag,
        "prs_tag": f"v{prs_version}",
        "prs_asset": prs_asset_name(prs_version),
        "prs_asset_url": f"{PRS_BASE_URL}/v{prs_version}/{prs_asset_name(prs_version)}",
        "prs_pinned_sha256": pinned_prs_sha256(root, prs_version),
    }
    for k, v in outputs.items():
        print(f"{k}={v}")
    if args.github_output:
        with open(args.github_output, "a", encoding="utf-8") as fh:
            for k, v in outputs.items():
                fh.write(f"{k}={v}\n")
    return 0


def cmd_verify_cpp_archive(args: argparse.Namespace) -> int:
    archive = pathlib.Path(args.archive).resolve()
    version = args.version
    prefix = f"exact-max-rectangle-{version}"
    if not archive.is_file():
        raise SystemExit(f"error: archive not found: {archive}")

    required = {
        f"{prefix}/include/choi/largest.hpp",
        f"{prefix}/lib/cmake/choi_exact/choi_exactConfig.cmake",
        f"{prefix}/lib/cmake/choi_exact/choi_exactConfigVersion.cmake",
        f"{prefix}/lib/cmake/choi_exact/ChoiExactTargets.cmake",
        f"{prefix}/lib/cmake/choi_exact/ChoiDependencies.cmake",
        f"{prefix}/share/doc/choi_exact/LICENSE",
    }
    forbidden_paths = ("/include/prs/", "/pedestrian_ray_shooting")
    forbidden_cmake_substrings = ("/home/runner", "/Users/runner", "/tmp/", "C:/", "C:\\")

    with tarfile.open(archive, "r:gz") as tf:
        members = tf.getmembers()
        names = {m.name.lstrip("./").rstrip("/") for m in members}
        missing = sorted(required - names)
        if missing:
            raise SystemExit(f"error: archive {archive.name} is missing required files: {missing}")

        for name in sorted(names):
            if name and name != prefix and not name.startswith(prefix + "/"):
                raise SystemExit(f"error: unexpected top-level entry in archive: {name}")
            for bad in forbidden_paths:
                if bad in name:
                    raise SystemExit(f"error: archive accidentally bundles dependency file: {name}")

        for m in members:
            if m.isfile() and m.name.endswith(".cmake"):
                content = tf.extractfile(m).read().decode("utf-8", errors="replace")
                for bad in forbidden_cmake_substrings:
                    if bad in content:
                        raise SystemExit(
                            f"error: installed CMake file {m.name} leaks build-host path '{bad}'"
                        )

    print(f"verified {archive.name}: {len(members)} entries, clean relocatable CMake package")
    return 0


def cmd_render_notes(args: argparse.Namespace) -> int:
    assets_dir = pathlib.Path(args.assets_dir).resolve()
    assets = sorted(p.name for p in assets_dir.iterdir() if p.is_file())
    cpp_tarball = f"exact-max-rectangle-{args.version}.tar.gz"
    has_python = args.has_python.lower() == "true"
    wheels = [a for a in assets if a.endswith(".whl")]
    sdists = [a for a in assets if a.endswith(".tar.gz") and a != cpp_tarball]

    sections: list[str] = []
    if args.changelog and pathlib.Path(args.changelog).is_file():
        changelog = pathlib.Path(args.changelog).read_text(encoding="utf-8").strip()
        if changelog:
            sections.append(changelog)

    cpp_major_minor = ".".join(args.version.split(".")[:2])
    prs_min = args.prs_min_version or args.prs_version
    prs_release = f"https://github.com/DanielJG123/pedestrian-ray-shooting/releases/tag/v{args.prs_version}"
    if prs_min.endswith(".0") or prs_min.count(".") < 2:
        prs_req = f"`{args.prs_minor}.x`; the pinned release is [`v{args.prs_version}`]({prs_release})"
    else:
        prs_req = (f"**at least `{prs_min}`**, or a later `{args.prs_minor}.x`. The installed package "
                   f"rejects older releases such as `{args.prs_minor}.0` at configure time. The pinned release "
                   f"is [`v{args.prs_version}`]({prs_release})")
    sections.append(
        f"""## C++ CMake package (#46)

Download and extract `{cpp_tarball}` (header-only C++17 library, arch-independent CMake package),
install FLINT 3, MPFR, and GMP/GMPXX for your compiler, and extract a
[pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting/releases)
CMake package: {prs_req}.

Add both extracted prefixes to `CMAKE_PREFIX_PATH` and link `choi::choi`:

```cmake
cmake_minimum_required(VERSION 3.18)
project(rectangle_example LANGUAGES CXX)
find_package(choi_exact {cpp_major_minor} CONFIG REQUIRED)
add_executable(rectangle_example main.cpp)
target_link_libraries(rectangle_example PRIVATE choi::choi)
```

Supported platforms: Linux, macOS, and Windows (MSYS2 MinGW-w64)."""
    )

    if args.prs_sha256:
        prs_asset = prs_asset_name(args.prs_version)
        sections.append(
            f"""## Verified dependency

This release was built and its package consumers tested against the
[pedestrian-ray-shooting `v{args.prs_version}`](https://github.com/{PRS_REPO}/releases/tag/v{args.prs_version})
release archive, exactly as users install it:

```text
{args.prs_sha256}  {prs_asset}
```"""
        )

    if has_python and (wheels or sdists):
        sections.append(
            f"""## Python package (#48)

Prebuilt wheels ({len(wheels)}) and source distribution ({len(sdists)}) are attached to this release.
Install from PyPI (once published) or directly from the attached wheel/sdist:

```sh
pip install exact-max-rectangle=={args.py_version or args.version}
```

Prebuilt wheels bundle FLINT 3, MPFR, and GMP (LGPL); license texts are included inside the wheels."""
        )

    if args.profile_bundle:
        bundle = args.profile_bundle
        base = f"https://github.com/{args.repo}/releases/download/{args.tag}"
        sections.append(
            f"""## Profiling baseline (#116)

After this release is published, the release workflow profiles it on the public
`general-smoke` workload and attaches [`{bundle}`]({base}/{bundle}) and
[`{bundle}.sha256`]({base}/{bundle}.sha256) (raw repeats, summaries, report, environment
log, input manifests and hashes). It is produced after publication, so it is not listed in
`SHA256SUMS.txt`; download both and verify the bundle with its own checksum file:

```sh
curl -fLO {base}/{bundle}
curl -fLO {base}/{bundle}.sha256
sha256sum -c {bundle}.sha256
```"""
        )

    if "SHA256SUMS.txt" in assets:
        sections.append(
            """## Verification

Verify downloaded artifacts against `SHA256SUMS.txt`:

```sh
sha256sum -c SHA256SUMS.txt --ignore-missing
```"""
        )

    out = pathlib.Path(args.output)
    out.write_text("\n\n".join(sections) + "\n", encoding="utf-8")
    print(f"wrote release notes to {out}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Release pipeline helper for exact-max-rectangle")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_meta = sub.add_parser("check-metadata")
    p_meta.add_argument("--root", default=".")
    p_meta.add_argument("--tag", default="")
    p_meta.add_argument("--github-output", default="")
    p_meta.set_defaults(func=cmd_check_metadata)

    p_cpp = sub.add_parser("verify-cpp-archive")
    p_cpp.add_argument("archive")
    p_cpp.add_argument("version")
    p_cpp.set_defaults(func=cmd_verify_cpp_archive)

    p_notes = sub.add_parser("render-notes")
    p_notes.add_argument("--tag", required=True)
    p_notes.add_argument("--version", required=True)
    p_notes.add_argument("--prs-version", required=True)
    p_notes.add_argument("--prs-minor", required=True)
    p_notes.add_argument("--prs-min-version", default="",
                         help="minimum pedestrian_ray_shooting version (check-metadata's prs_min_version; default --prs-version)")
    p_notes.add_argument("--assets-dir", required=True)
    p_notes.add_argument("--output", required=True)
    p_notes.add_argument("--has-python", default="false")
    p_notes.add_argument("--py-version", default="")
    p_notes.add_argument("--changelog", default="")
    p_notes.add_argument("--profile-bundle", default="", help="profile bundle asset attached after publication (#116)")
    p_notes.add_argument("--repo", default=os.environ.get("GITHUB_REPOSITORY") or "DanielJG123/exact-max-rectangle",
                         help="OWNER/REPO for the release download links (default: $GITHUB_REPOSITORY)")
    p_notes.add_argument("--prs-sha256", default="", help="SHA-256 of the verified upstream archive (#117)")
    p_notes.set_defaults(func=cmd_render_notes)

    p_fetch = sub.add_parser("fetch-prs", help="download, verify and extract the pinned pedestrian-ray-shooting archive")
    p_fetch.add_argument("--root", default=".")
    p_fetch.add_argument("--dest", required=True, help="directory to extract into (prefix = DEST/pedestrian-ray-shooting-X.Y.Z)")
    p_fetch.add_argument("--base-url", default=PRS_BASE_URL, help="release download base URL (tests)")
    p_fetch.add_argument("--expect-sha256", default="", help="also require this digest (one resolved by an earlier job), in addition to the pin and upstream checksums")
    p_fetch.add_argument("--github-output", default="")
    p_fetch.set_defaults(func=cmd_fetch_prs)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
