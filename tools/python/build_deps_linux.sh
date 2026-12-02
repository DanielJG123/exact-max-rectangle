#!/usr/bin/env bash
# Build dynamic GMP (--enable-cxx), MPFR and FLINT 3, and install the pinned
# pedestrian-ray-shooting release archive, inside a manylinux container so auditwheel
# bundles the LGPL shared libraries cleanly.
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
PREFIX="/opt/emr-deps"
WORKDIR="/tmp/emr-deps-build"
mkdir -p "$PREFIX" "$WORKDIR"

if [ -f "$PREFIX/.done" ]; then
    echo "Dependency prefix $PREFIX already built; skipping."
    exit 0
fi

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

# A Python 3.7+ for the helper: manylinux images ship CPython builds in /opt/python (the
# system python3 of manylinux_2_28 is 3.6).
PY=""
for candidate in /opt/python/cp312-cp312/bin/python /opt/python/cp311-cp311/bin/python \
                 /opt/python/cp310-cp310/bin/python python3.12 python3.11 python3.10 python3; do
    if command -v "$candidate" >/dev/null 2>&1 && "$candidate" -c 'import sys; sys.exit(sys.version_info < (3, 7))'; then
        PY="$candidate"
        break
    fi
done
if [ -z "$PY" ]; then
    echo "ERROR: no Python 3.7+ found for tools/release_helper.py" >&2
    exit 1
fi

NPROC="$(nproc 2>/dev/null || echo 2)"
export PATH="$PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$PREFIX/lib:$PREFIX/lib64:${LD_LIBRARY_PATH:-}"

# Ensure build tools (m4, xz, tar, curl, git, ninja) are available inside manylinux_2_28.
if command -v dnf >/dev/null 2>&1; then
    dnf install -y m4 xz tar curl ninja-build
elif command -v yum >/dev/null 2>&1; then
    yum install -y m4 xz tar curl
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

# 4. Pinned pedestrian-ray-shooting release archive (header-only: include/ and lib/cmake/)
PRS_RELEASE="$(fetch_prs "$PY" "$WORKDIR/prs-release")"
cp -R "$PRS_RELEASE"/. "$PREFIX"/

touch "$PREFIX/.done"
echo "Built manylinux dependencies into $PREFIX (pedestrian-ray-shooting from $PRS_RELEASE)"
