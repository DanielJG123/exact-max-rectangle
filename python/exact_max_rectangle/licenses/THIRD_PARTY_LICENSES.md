# Third-Party Licenses

`exact-max-rectangle` itself is licensed under the MIT License (see `LICENSE`).

Prebuilt binary Python wheels dynamically bundle the following LGPL-licensed native
libraries (via `auditwheel`, `delocate`, or `delvewheel`):

1. **FLINT 3** (Fast Library for Number Theory) — GNU Lesser General Public License v3.0
   or later (LGPL-3.0-or-later), https://flintlib.org/
2. **GNU MPFR** — GNU Lesser General Public License v3.0 or later (LGPL-3.0-or-later),
   https://www.mpfr.org/
3. **GNU MP (GMP / GMPXX)** — dual-licensed under GNU LGPL v3.0 or later and GNU GPL v2.0
   or later, https://gmplib.org/
4. **pedestrian-ray-shooting** — MIT License,
   https://github.com/DanielJG123/pedestrian-ray-shooting
5. **nanobind** — BSD-3-Clause License (header/build-time bindings),
   https://github.com/wjakob/nanobind

## Relinking with modified LGPL libraries

All LGPL dependencies (FLINT, MPFR, GMP, GMPXX) are linked dynamically as shared libraries
(`.so` / `.dylib` / `.dll`), never statically embedded into `_core`. Users may substitute
modified versions of these libraries either by replacing the shared libraries inside the
installed wheel directory (`exact_max_rectangle.libs/` or `exact_max_rectangle/.dylibs/`) or
by building from the source distribution (`pip install --no-binary exact-max-rectangle
exact-max-rectangle`) against their own system FLINT, MPFR, and GMP installation.

Full text of the GNU Lesser General Public License v3.0:
https://www.gnu.org/licenses/lgpl-3.0.txt
