#!/usr/bin/env bash
# Install Homebrew GMP, MPFR and FLINT 3, and the pinned pedestrian-ray-shooting release
# archive, for macOS wheels.
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
PREFIX="/tmp/emr-prs"
WORKDIR="/tmp/emr-prs-build"

# Pinned pedestrian-ray-shooting: the upstream release archive named by CMakeLists.txt's
# GIT_TAG comment, verified by tools/release_helper.py fetch-prs against
# tools/prs-release.sha256, the upstream checksums and, when the release workflow passes
# it, PRS_SHA256 (#117). It is the same archive the release jobs test and users install.
fetch_prs() {  # fetch_prs <python> <dest>: prints the extracted prefix
    local py="$1" dest="$2" out
    out="$dest.env"
    rm -f "$out"
    local args=(fetch-prs --root "$PROJECT_DIR" --dest "$dest" --github-output "$out")
    if [ -n "${PRS_SHA256:-}" ]; then args+=(--expect-sha256 "$PRS_SHA256"); fi
    "$py" "$PROJECT_DIR/tools/release_helper.py" "${args[@]}" >&2
    sed -n 's/^prefix=//p' "$out"
}

brew install gmp mpfr flint ninja cmake
BREW_PREFIX="$(brew --prefix)"

mkdir -p "$WORKDIR" "$PREFIX"
PRS_RELEASE="$(fetch_prs python3 "$WORKDIR/prs-release")"
cp -R "$PRS_RELEASE"/. "$PREFIX"/
echo "Installed macOS dependencies into $PREFIX (Homebrew at $BREW_PREFIX, pedestrian-ray-shooting from $PRS_RELEASE)"
