"""Build the versioned Pages site from gallery ZIPs on published GitHub releases."""
from html import escape
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

TAG = re.compile(r"v(\d+)\.(\d+)\.(\d+)(?:-rc\.(\d+))?\Z")


def tag_order(tag):
    major, minor, patch, prerelease = TAG.fullmatch(tag).groups()
    return int(major), int(minor), int(patch), prerelease is None, int(prerelease or 0)


def install_archive(archive, directory):
    names = set()
    with ZipFile(archive) as bundle:
        for member in bundle.infolist():
            if member.is_dir():
                continue
            path = PurePosixPath(member.filename)
            file = path.name
            if not ((path.parent == PurePosixPath("gallery") and file in ("index.html", "gallery.json"))
                    or (path.parent == PurePosixPath("gallery/svg") and
                        re.fullmatch(r"[A-Za-z0-9_-]+\.svg", file))):
                raise ValueError(f"Unexpected gallery archive entry {member.filename!r}")
            name = tuple(path.parts[1:])
            if name in names:
                raise ValueError(f"Duplicate gallery archive entry {member.filename!r}")
            names.add(name)
            target = directory.joinpath(*name)
            target.parent.mkdir(parents=True, exist_ok=True)
            with bundle.open(member) as source, target.open("wb") as output:
                shutil.copyfileobj(source, output)
    if not {("index.html",), ("gallery.json",)} <= names or not any(p[0] == "svg" for p in names):
        raise ValueError(f"Incomplete gallery archive {archive.name}")


def build_site(archives, output):
    gallery = output / "gallery"
    gallery.mkdir(parents=True, exist_ok=True)
    links = []
    for tag in sorted(archives, key=tag_order, reverse=True):
        install_archive(archives[tag], gallery / tag)
        links.append(f'<li><a href="{escape(tag)}/">{escape(tag)}</a></li>')
    head = ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width, initial-scale=1">'
            '<title>Benchmark galleries</title></head><body>')
    (gallery / "index.html").write_text(head + "<h1>Benchmark galleries</h1><ul>" +
                                       "".join(links) + "</ul></body></html>\n", encoding="utf-8")
    (output / "index.html").write_text(head + '<h1>Exact maximum-area rectangles</h1>'
                                       '<p><a href="gallery/">Benchmark galleries</a></p></body></html>\n',
                                       encoding="utf-8")


def main():
    repository, site = sys.argv[1:]
    pages = json.loads(subprocess.check_output(
        ["gh", "api", f"repos/{repository}/releases?per_page=100", "--paginate", "--slurp"], text=True))
    with tempfile.TemporaryDirectory() as work:
        archives = {}
        for release in (row for page in pages for row in page):
            tag = release["tag_name"]
            name = f"gallery-{tag}.zip"
            if not TAG.fullmatch(tag) or release["draft"] or not any(
                asset["name"] == name for asset in release["assets"]
            ):
                continue
            subprocess.run(["gh", "release", "download", tag, "--repo", repository,
                            "--pattern", name, "--dir", work], check=True)
            archives[tag] = Path(work) / name
        if not archives:
            raise ValueError("No published release gallery archives found.")
        build_site(archives, Path(site))


if __name__ == "__main__":
    main()
