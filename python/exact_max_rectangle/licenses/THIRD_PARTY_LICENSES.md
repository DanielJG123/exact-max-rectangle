# Third-Party Licenses

`exact-max-rectangle` itself is licensed under the MIT License (see `LICENSE`).

Prebuilt binary Python wheels dynamically bundle native libraries (via `auditwheel` on
Linux, `delocate` on macOS, or `delvewheel` on Windows) and statically link `nanobind`
into the `_core` extension module. Full copies of the GNU Lesser General Public License
v3.0 (`LGPL-3.0.txt`), the GNU General Public License v3.0 (`GPL-3.0.txt`), the OpenBLAS
BSD-3-Clause notice (`LICENSE-OpenBLAS.txt`), and the nanobind BSD-3-Clause notice
(`LICENSE-nanobind.txt`) are shipped alongside this file in `exact_max_rectangle/licenses/`
and in the wheel's `.dist-info/licenses/` directory.

## Bundled libraries and versions by wheel platform

### Linux (`manylinux_2_28_x86_64`)
Built from source inside `manylinux_2_28` with SHA-256 verification (`tools/python/build_deps_linux.sh`) and bundled into `exact_max_rectangle.libs/`:

| Library | Version | Bundled shared library | License | Source |
| --- | --- | --- | --- | --- |
| **FLINT** | 3.1.2 | `libflint.so.19` | LGPL-3.0-or-later | https://flintlib.org/ |
| **GNU MPFR** | 4.2.1 | `libmpfr.so.6` | LGPL-3.0-or-later | https://www.mpfr.org/ |
| **GNU MP (GMP / GMPXX)** | 6.3.0 | `libgmp.so.10`, `libgmpxx.so.4` | LGPL-3.0-or-later OR GPL-2.0-or-later | https://gmplib.org/ |

### macOS (`macosx_*_arm64`, built on `macos-latest`)
Installed from Homebrew bottles (`tools/python/build_deps_macos.sh`) and bundled into `exact_max_rectangle/.dylibs/`:

| Library | Version | Bundled shared library | License | Source |
| --- | --- | --- | --- | --- |
| **FLINT** | 3.6.0 | `libflint.24.0.dylib` | LGPL-3.0-or-later | https://flintlib.org/ |
| **GNU MPFR** | 4.2.2 | `libmpfr.6.dylib` | LGPL-3.0-or-later | https://www.mpfr.org/ |
| **GNU MP (GMP / GMPXX)** | 6.3.0 | `libgmp.10.dylib`, `libgmpxx.4.dylib` | LGPL-3.0-or-later OR GPL-2.0-or-later | https://gmplib.org/ |

### Windows (`win_amd64`, built with MSYS2 UCRT64)
Installed from MSYS2 UCRT64 packages and bundled via `delvewheel` into `exact_max_rectangle.libs/`:

| Library | Version | Bundled DLL(s) | License | Source |
| --- | --- | --- | --- | --- |
| **FLINT** | 3.6.0 | `libflint-24.dll` | LGPL-3.0-or-later | https://flintlib.org/ |
| **GNU MPFR** | 4.2.2 | `libmpfr-6.dll` | LGPL-3.0-or-later | https://www.mpfr.org/ |
| **GNU MP (GMP)** | 6.3.0 | `libgmp-10.dll` | LGPL-3.0-or-later OR GPL-2.0-or-later | https://gmplib.org/ |
| **OpenBLAS** (FLINT dependency) | 0.3.34 | `libopenblas.dll` | BSD-3-Clause (`LICENSE-OpenBLAS.txt`) | https://www.openblas.net/ |
| **MinGW-w64 GCC Runtime** | 16.2.0 | `libstdc++-6.dll`, `libgcc_s_seh-1.dll`, `libgfortran-5.dll`, `libgomp-1.dll`, `libquadmath-0.dll` | GPL-3.0-or-later WITH GCC-exception-3.1 | https://gcc.gnu.org/ |
| **MinGW-w64 winpthreads** | 14.0.0 | `libwinpthread-1.dll` | MIT / BSD-style | https://www.mingw-w64.org/ |

### Header-only / statically linked dependencies (all platforms)

1. **pedestrian-ray-shooting** (`v0.2.1`) — MIT License,
   https://github.com/DanielJG123/pedestrian-ray-shooting
2. **nanobind** — BSD-3-Clause License (statically linked into `_core`; full notice in
   `LICENSE-nanobind.txt`), https://github.com/wjakob/nanobind

## Relinking with modified LGPL libraries

All LGPL dependencies (FLINT, MPFR, GMP, GMPXX) are linked dynamically as shared libraries
(`.so` / `.dylib` / `.dll`), never statically embedded into `_core`. Users may substitute
modified versions of these libraries either by replacing the shared libraries inside the
installed wheel directory (`exact_max_rectangle.libs/` or `exact_max_rectangle/.dylibs/`) or
by building from the source distribution (`pip install --no-binary exact-max-rectangle
exact-max-rectangle`) against their own system FLINT, MPFR, and GMP installation.

See the accompanying `LGPL-3.0.txt`, `GPL-3.0.txt`, `LICENSE-OpenBLAS.txt`, and
`LICENSE-nanobind.txt` files for the full license texts.
