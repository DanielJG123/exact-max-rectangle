#!/usr/bin/env bash
# Build dynamic GMP (--enable-cxx), MPFR, FLINT 3, and pinned pedestrian-ray-shooting
# inside a manylinux container so auditwheel bundles the LGPL shared libraries cleanly.
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
PREFIX="/opt/emr-deps"
WORKDIR="/tmp/emr-deps-build"
mkdir -p "$PREFIX" "$WORKDIR"

if [ -f "$PREFIX/.done" ]; then
    echo "Dependency prefix $PREFIX already built; skipping."
    exit 0
fi

# Resolve pinned pedestrian-ray-shooting SHA from environment or CMakeLists.txt (single source of truth).
if [ -z "${PRS_GIT_TAG:-}" ]; then
    PRS_GIT_TAG="$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' "$PROJECT_DIR/CMakeLists.txt" | awk '{print $2}' | head -n1)"
fi
if [ -z "$PRS_GIT_TAG" ]; then
    echo "ERROR: could not determine pinned pedestrian-ray-shooting GIT_TAG from $PROJECT_DIR/CMakeLists.txt" >&2
    exit 1
fi

NPROC="$(nproc 2>/dev/null || echo 2)"
export PATH="$PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$PREFIX/lib:$PREFIX/lib64:${LD_LIBRARY_PATH:-}"

# Ensure build tools (m4, xz, tar, curl, git, ninja) are available inside manylinux_2_28.
if command -v dnf >/dev/null 2>&1; then
    dnf install -y m4 xz tar curl git ninja-build
elif command -v yum >/dev/null 2>&1; then
    yum install -y m4 xz tar curl git
fi

cd "$WORKDIR"

# Pinned upstream source tarball SHA-256 digests.
GMP_SHA256="a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898"
MPFR_SHA256="277807353a6726978996945af13e52829e3abd7a9a5b7fb2793894e18f1fcbb2"
FLINT_SHA256="fdb3a431a37464834acff3bdc145f4fe8d0f951dd5327c4c6f93f4cbac5c2700"

# 1. GMP 6.3.0 (dynamic, with C++ gmpxx)
if [ ! -f "$PREFIX/include/gmpxx.h" ]; then
    curl -fsSL https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz -o gmp-6.3.0.tar.xz
    echo "${GMP_SHA256}  gmp-6.3.0.tar.xz" | sha256sum -c -
    tar -xf gmp-6.3.0.tar.xz
    cd gmp-6.3.0
    ./configure --prefix="$PREFIX" --enable-cxx --enable-shared --disable-static --with-pic
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 2. MPFR 4.2.1 (dynamic, thread-safe)
if [ ! -f "$PREFIX/include/mpfr.h" ]; then
    curl -fsSL https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.1.tar.xz -o mpfr-4.2.1.tar.xz
    echo "${MPFR_SHA256}  mpfr-4.2.1.tar.xz" | sha256sum -c -
    tar -xf mpfr-4.2.1.tar.xz
    cd mpfr-4.2.1
    ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" --enable-shared --disable-static --enable-thread-safe
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 3. FLINT 3.1.2 (dynamic, thread-safe)
if [ ! -f "$PREFIX/include/flint/qqbar.h" ]; then
    curl -fsSL https://github.com/flintlib/flint/releases/download/v3.1.2/flint-3.1.2.tar.gz -o flint-3.1.2.tar.gz
    echo "${FLINT_SHA256}  flint-3.1.2.tar.gz" | sha256sum -c -
    tar -xzf flint-3.1.2.tar.gz
    cd flint-3.1.2
    ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" --with-mpfr="$PREFIX" --enable-shared --disable-static
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 4. Pinned pedestrian-ray-shooting (read from CMakeLists.txt / PRS_GIT_TAG)
if [ ! -d "$WORKDIR/prs-src" ]; then
    git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git "$WORKDIR/prs-src"
fi
git -C "$WORKDIR/prs-src" checkout "$PRS_GIT_TAG"
cmake -S "$WORKDIR/prs-src" -B "$WORKDIR/prs-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DPRS_BUILD_TESTS=OFF \
    -DPRS_BUILD_TOOLS=OFF \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_PREFIX_PATH="$PREFIX"
cmake --install "$WORKDIR/prs-build" --prefix "$PREFIX"

touch "$PREFIX/.done"
echo "Built manylinux dependencies into $PREFIX (pedestrian-ray-shooting $PRS_GIT_TAG)"
