#!/usr/bin/env python3
"""Unit tests for tools/release_helper.py fetch-prs and the upstream pin (#117, #119)."""
from __future__ import annotations

import argparse
import hashlib
import io
import pathlib
import sys
import tarfile
import tempfile
import unittest
from contextlib import redirect_stdout

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import release_helper as rh  # noqa: E402

VERSION = "0.2.1"
ASSET = f"pedestrian-ray-shooting-{VERSION}.tar.gz"
CMAKE = (
    "project(choi_exact VERSION 0.1.0 LANGUAGES CXX)\n"
    f"find_package(pedestrian_ray_shooting {VERSION} CONFIG QUIET)\n"
    "FetchContent_Declare(prs GIT_REPOSITORY https://example.invalid/prs.git\n"
    f"    GIT_TAG {'a' * 40})  # v{VERSION}\n"
)
CONFIG_IN = f"find_dependency(pedestrian_ray_shooting {VERSION} CONFIG)\n"


def make_archive(path: pathlib.Path, version: str = VERSION, extra: str | None = None) -> str:
    top = f"pedestrian-ray-shooting-{VERSION}"
    files = {
        f"{top}/include/prs/geometry.hpp": b"// header\n",
        f"{top}/lib/cmake/pedestrian_ray_shooting/pedestrian_ray_shootingConfigVersion.cmake":
            f'set(PACKAGE_VERSION "{version}")\n'.encode(),
    }
    if extra:
        files[extra] = b"x"
    with tarfile.open(path, "w:gz") as tf:
        for name, data in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    return hashlib.sha256(path.read_bytes()).hexdigest()


class FetchPrsTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = pathlib.Path(self._tmp.name)
        self.root = self.tmp / "repo"
        (self.root / "tools").mkdir(parents=True)
        (self.root / "cmake").mkdir(parents=True)
        (self.root / "CMakeLists.txt").write_text(CMAKE, encoding="utf-8")
        (self.root / rh.PACKAGE_CONFIG_IN).write_text(CONFIG_IN, encoding="utf-8")
        self.mirror = self.tmp / "mirror"
        (self.mirror / f"v{VERSION}").mkdir(parents=True)
        self.archive = self.mirror / f"v{VERSION}" / ASSET
        self.digest = make_archive(self.archive)

    def tearDown(self):
        self._tmp.cleanup()

    def pin(self, digest: str):
        (self.root / rh.PRS_PIN_FILE).write_text(f"# comment\n{digest}  {ASSET}\n", encoding="utf-8")

    def upstream(self, name: str, digest: str):
        (self.mirror / f"v{VERSION}" / name).write_text(f"{digest}  {ASSET}\n", encoding="utf-8")

    def fetch(self, expect: str = "") -> pathlib.Path:
        args = argparse.Namespace(root=str(self.root), dest=str(self.tmp / "out"), base_url=self.mirror.as_uri(),
                                  expect_sha256=expect, github_output="")
        with redirect_stdout(io.StringIO()):
            rh.cmd_fetch_prs(args)
        return self.tmp / "out" / f"pedestrian-ray-shooting-{VERSION}"

    def test_metadata_resolves_pin_once(self):
        self.pin(self.digest)
        cmake_ver, prs_minor, prs_min, prs_sha, prs_ver = rh.parse_cmake(self.root)
        self.assertEqual((cmake_ver, prs_minor, prs_min, prs_sha, prs_ver),
                         ("0.1.0", "0.2", VERSION, "a" * 40, VERSION))
        self.assertEqual(rh.pinned_prs_sha256(self.root, VERSION), self.digest)
        self.assertEqual(rh.pinned_prs_sha256(self.root, "9.9.9"), "")

    def test_mismatched_installed_package_template_is_refused(self):
        self.pin(self.digest)
        (self.root / rh.PACKAGE_CONFIG_IN).write_text(
            "find_dependency(pedestrian_ray_shooting 0.2.0 CONFIG)\n", encoding="utf-8"
        )
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("choi_exactConfig.cmake.in", str(cm.exception))

    def test_pinned_digest_verifies_and_extracts(self):
        self.pin(self.digest)
        prefix = self.fetch()
        self.assertTrue((prefix / "include/prs/geometry.hpp").is_file())

    def test_upstream_checksum_alone_is_enough(self):
        self.upstream("SHA256SUMS.txt", self.digest)
        self.fetch()

    def test_wrong_pinned_digest_fails(self):
        self.pin("0" * 64)
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("checksum mismatch", str(cm.exception))

    def test_upstream_disagreeing_with_pin_fails(self):
        self.pin(self.digest)
        self.upstream(f"{ASSET}.sha256", "f" * 64)
        with self.assertRaises(SystemExit):
            self.fetch()

    def test_wrong_expect_override_fails(self):
        self.pin(self.digest)
        with self.assertRaises(SystemExit):
            self.fetch(expect="0" * 64)

    def test_conflicting_entries_in_one_file_are_refused(self):
        # A wrong digest first, then the right one: neither order may pass, even with the pin.
        self.pin(self.digest)
        (self.mirror / f"v{VERSION}" / "SHA256SUMS.txt").write_text(
            f"{'f' * 64}  {ASSET}\n{self.digest}  {ASSET}\n", encoding="utf-8")
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("conflicting digests", str(cm.exception))
        self.assertFalse((self.tmp / "out" / f"pedestrian-ray-shooting-{VERSION}").exists())

    def test_existing_prefix_is_refused_not_reused(self):
        self.pin(self.digest)
        self.fetch()
        # A second, separately checksummed archive holding only a header must not pass by
        # reading the first fetch's ConfigVersion.cmake.
        top = f"pedestrian-ray-shooting-{VERSION}"
        with tarfile.open(self.archive, "w:gz") as tf:
            data = b"// header only\n"
            info = tarfile.TarInfo(f"{top}/include/prs/geometry.hpp")
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
        self.pin(hashlib.sha256(self.archive.read_bytes()).hexdigest())
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("already exists", str(cm.exception))
        # Into a fresh directory, the incomplete archive fails on its own content, and no
        # prefix or work directory is left behind.
        args = argparse.Namespace(root=str(self.root), dest=str(self.tmp / "fresh"), base_url=self.mirror.as_uri(),
                                  expect_sha256="", github_output="")
        with self.assertRaises(SystemExit) as cm, redirect_stdout(io.StringIO()):
            rh.cmd_fetch_prs(args)
        self.assertIn("has no CMake package", str(cm.exception))
        self.assertEqual(list((self.tmp / "fresh").iterdir()), [])

    def test_expected_digest_is_required_in_addition(self):
        # --expect-sha256 (the digest the prepare job resolved) must match too...
        self.pin(self.digest)
        self.fetch(expect=self.digest.upper())
        # ...but is not a checksum source on its own.
        (self.root / rh.PRS_PIN_FILE).unlink()
        args = argparse.Namespace(root=str(self.root), dest=str(self.tmp / "other"), base_url=self.mirror.as_uri(),
                                  expect_sha256=self.digest, github_output="")
        with self.assertRaises(SystemExit) as cm, redirect_stdout(io.StringIO()):
            rh.cmd_fetch_prs(args)
        self.assertIn("no checksum", str(cm.exception))

    def test_no_checksum_anywhere_is_refused(self):
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("no checksum", str(cm.exception))

    def test_missing_asset_is_reported(self):
        self.pin(self.digest)
        self.archive.unlink()
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("not found", str(cm.exception))

    def test_unexpected_member_and_version_mismatch_refused(self):
        digest = make_archive(self.archive, extra="../escape")
        self.pin(digest)
        with self.assertRaises(SystemExit):
            self.fetch()
        digest = make_archive(self.archive, version="0.3.0")
        self.pin(digest)
        with self.assertRaises(SystemExit) as cm:
            self.fetch()
        self.assertIn("does not declare version", str(cm.exception))

    def test_repository_pin_matches_cmakelists(self):
        # The committed pin file must cover the version CMakeLists.txt and choi_exactConfig.cmake.in
        # agree on (v0.2.1), and parse_cmake must return a consistent 5-tuple on the live checkout.
        _, prs_minor, prs_min, _, version = rh.parse_cmake(ROOT)
        self.assertEqual(prs_min, version)
        self.assertEqual(prs_minor, ".".join(version.split(".")[:2]))
        self.assertTrue(rh.pinned_prs_sha256(ROOT, version),
                        f"{rh.PRS_PIN_FILE} has no digest for v{version}")


if __name__ == "__main__":
    unittest.main()
