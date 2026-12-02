#!/usr/bin/env python3
"""Release helper for exact-max-rectangle (issues #46 and #48).

Subcommands:
  check-metadata      Verify version consistency across git tag, CMakeLists.txt,
                      CITATION.cff, and optional pyproject.toml; emit workflow outputs.
  verify-cpp-archive  Inspect a built CPack .tar.gz archive for required files,
                      clean layout, and absence of leaked build paths or dependency headers.
  render-notes        Build Markdown release notes with C++ (and optional Python)
                      installation and checksum verification instructions.
"""
from __future__ import annotations

import argparse
import pathlib
import re
import sys
import tarfile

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
    p_notes.set_defaults(func=cmd_render_notes)

    args = parser.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
