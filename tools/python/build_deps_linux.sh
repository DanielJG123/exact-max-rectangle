#!/usr/bin/env bash
# Build dynamic GMP (--enable-cxx), MPFR, FLINT 3, and pinned pedestrian-ray-shooting
# inside a manylinux container so auditwheel bundles the LGPL shared libraries cleanly.
set -euo pipefail

PREFIX="/opt/emr-deps"
WORKDIR="/tmp/emr-deps-build"
mkdir -p "$PREFIX" "$WORKDIR"

if [ -f "$PREFIX/.done" ]; then
    echo "Dependency prefix $PREFIX already built; skipping."
    exit 0
fi

NPROC="$(nproc 2>/dev/null || echo 2)"
export PATH="$PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$PREFIX/lib:$PREFIX/lib64:${LD_LIBRARY_PATH:-}"

# Ensure build tools (m4, cmake, ninja) are available inside manylinux_2_28.
if command -v dnf >/dev/null 2>&1; then
    dnf install -y m4 xz tar curl git ninja-build || true
elif command -v yum >/dev/null 2>&1; then
    yum install -y m4 xz tar curl git || true
fi

cd "$WORKDIR"

# 1. GMP 6.3.0 (dynamic, with C++ gmpxx)
if [ ! -f "$PREFIX/include/gmpxx.h" ]; then
    curl -fsSL https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz -o gmp.tar.xz
    tar -xf gmp.tar.xz
    cd gmp-6.3.0
    ./configure --prefix="$PREFIX" --enable-cxx --enable-shared --disable-static --with-pic
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 2. MPFR 4.2.1 (dynamic, thread-safe)
if [ ! -f "$PREFIX/include/mpfr.h" ]; then
    curl -fsSL https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.1.tar.xz -o mpfr.tar.xz
    tar -xf mpfr.tar.xz
    cd mpfr-4.2.1
    ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" --enable-shared --disable-static --enable-thread-safe
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 3. FLINT 3.1.2 (dynamic, thread-safe)
if [ ! -f "$PREFIX/include/flint/qqbar.h" ]; then
    curl -fsSL https://github.com/flintlib/flint/releases/download/v3.1.2/flint-3.1.2.tar.gz -o flint.tar.gz
    tar -xzf flint.tar.gz
    cd flint-3.1.2
    ./configure --prefix="$PREFIX" --with-gmp="$PREFIX" --with-mpfr="$PREFIX" --enable-shared --disable-static
    make -j"$NPROC"
    make install
    cd "$WORKDIR"
fi

# 4. Pinned pedestrian-ray-shooting (v0.2.0)
if [ ! -d "$WORKDIR/prs-src" ]; then
    git clone https://github.com/DanielJG123/pedestrian-ray-shooting.git "$WORKDIR/prs-src"
fi
git -C "$WORKDIR/prs-src" checkout 6f3314ac3fcd55e7d12f404c9c0df62382c9e034
cmake -S "$WORKDIR/prs-src" -B "$WORKDIR/prs-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DPRS_BUILD_TESTS=OFF \
    -DPRS_BUILD_TOOLS=OFF \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_PREFIX_PATH="$PREFIX"
cmake --install "$WORKDIR/prs-build" --prefix "$PREFIX"

touch "$PREFIX/.done"
echo "Built manylinux dependencies into $PREFIX"
