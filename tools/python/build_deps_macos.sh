#!/usr/bin/env bash
# Install Homebrew GMP, MPFR, FLINT 3, and pinned pedestrian-ray-shooting for macOS wheels.
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
PREFIX="/tmp/emr-prs"
WORKDIR="/tmp/emr-prs-build"

# Resolve pinned pedestrian-ray-shooting SHA from environment or CMakeLists.txt (single source of truth).
if [ -z "${PRS_GIT_TAG:-}" ]; then
    PRS_GIT_TAG="$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' "$PROJECT_DIR/CMakeLists.txt" | awk '{print $2}' | head -n1)"
fi
if [ -z "$PRS_GIT_TAG" ]; then
    echo "ERROR: could not determine pinned pedestrian-ray-shooting GIT_TAG from $PROJECT_DIR/CMakeLists.txt" >&2
    exit 1
fi

brew install gmp mpfr flint ninja cmake
BREW_PREFIX="$(brew --prefix)"

if [ ! -d "$WORKDIR/prs-src" ]; then
    mkdir -p "$WORKDIR"
    git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git "$WORKDIR/prs-src"
fi
git -C "$WORKDIR/prs-src" checkout "$PRS_GIT_TAG"
cmake -S "$WORKDIR/prs-src" -B "$WORKDIR/prs-build" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DPRS_BUILD_TESTS=OFF \
    -DPRS_BUILD_TOOLS=OFF \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_PREFIX_PATH="$BREW_PREFIX"
cmake --install "$WORKDIR/prs-build" --prefix "$PREFIX"
echo "Installed macOS dependencies into $PREFIX (Homebrew at $BREW_PREFIX, pedestrian-ray-shooting $PRS_GIT_TAG)"
