#!/usr/bin/env bash
# Install Homebrew GMP, MPFR, FLINT 3, and pinned pedestrian-ray-shooting for macOS wheels.
set -euo pipefail

PREFIX="/tmp/emr-prs"
WORKDIR="/tmp/emr-prs-build"

brew install gmp mpfr flint ninja cmake || true
BREW_PREFIX="$(brew --prefix)"

if [ ! -d "$WORKDIR/prs-src" ]; then
    mkdir -p "$WORKDIR"
    git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git "$WORKDIR/prs-src"
fi
git -C "$WORKDIR/prs-src" checkout 6f3314ac3fcd55e7d12f404c9c0df62382c9e034
cmake -S "$WORKDIR/prs-src" -B "$WORKDIR/prs-build" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DPRS_BUILD_TESTS=OFF \
    -DPRS_BUILD_TOOLS=OFF \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_PREFIX_PATH="$BREW_PREFIX"
cmake --install "$WORKDIR/prs-build" --prefix "$PREFIX"
echo "Installed macOS dependencies into $PREFIX (Homebrew at $BREW_PREFIX)"
