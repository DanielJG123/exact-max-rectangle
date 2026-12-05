# exact-max-rectangle

Find the exact maximum-area rectangle—at any orientation—inscribed in a simple polygon.
Available as a **Python package on [PyPI](https://pypi.org/project/exact-max-rectangle/)**
with prebuilt wheels on Linux, Windows, and macOS (no C++ toolchain or math library setup
required), and as a **header-only C++17 CMake package** on
[GitHub Releases](https://github.com/DanielJG123/exact-max-rectangle/releases).

This is an independent implementation of Yujin Choi, Seungjun Lee and Hee-Kap Ahn's
algorithm (*Maximum-area and maximum-perimeter rectangles in polygons*, Comput. Geom.
94:101710, 2021,
[doi:10.1016/j.comgeo.2020.101710](https://doi.org/10.1016/j.comgeo.2020.101710);
arXiv:1910.08686), not written or reviewed by the paper's authors; any errors are its own.

![Largest inscribed rectangle in a skewed hexagon](https://raw.githubusercontent.com/DanielJG123/exact-max-rectangle/main/examples/python/figures/largest_rectangle.png)

## At a glance

- **Objective:** maximum-area inscribed rectangle at any orientation. The paper also covers
  polygons with holes and the maximum-perimeter rectangle; neither is implemented here.
- **Input polygons:** any simple polygon without holes (clockwise or counterclockwise),
  including polygons with non-consecutive collinear vertices such as rectilinear floor
  plans, histograms, setbacks, and oblique collinear walls. Consecutive 180-degree
  (straight-angle) vertices are rejected and can be removed beforehand—in C++ with
  `choi::without_straight_angles(ring)`, or in Python with Shapely's `simplify(0)` (see
  [`examples/python/03_shapely.py`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/python/03_shapely.py)).
- **Exact arithmetic & output:** every sign, orientation, and area is decided exactly using
  real algebraic numbers (FLINT `qqbar`) with no floating-point tolerances or angle grids.
  In Python, `int`, `Fraction`, `Decimal`, and `float` coordinates are converted exactly
  (floats to their exact dyadic rationals), and results expose both float64 geometry
  (`r.area`, `r.corners`, `r.angle`) and exact algebraic values (`r.exact.area`,
  `r.exact.corners`, minimal polynomials, certified isolating intervals, and high-precision
  decimals). In C++, `choi::Rectangle` returns exact `choi::RealRoot` values directly.
- **Runtime** depends on polygon shape as well as vertex count.
  In the [`v0.2.0` release smoke run](https://github.com/DanielJG123/exact-max-rectangle/actions/runs/47492991637),
  eight of nine small fixtures had median runtimes of 14–76 ms on one thread. The 12-vertex corridor
  took 1.20 s on one thread and 0.47 s on four. The historical `v0.1.0`
  [benchmark results](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/09_speed_profile.md)
  on a 4-vCPU `ubuntu-24.04` runner
  ([`general_smoke_summary.csv`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/profile/general_smoke_summary.csv),
  [`scaling_full_summary.csv`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/profile/scaling_full_summary.csv))
  measured the pruned solver at ~0.02–0.09 s for 4–6 vertices, ~0.2–0.9 s for 8 vertices, ~1–6 s
  for 16 vertices, ~15–20 s on 4 threads (~35–42 s on 1 thread) for 32-vertex non-convex
  stars, and ~2.5 s (4 threads) / ~4.6 s (1 thread) for 32-vertex convex polygons (~114–128 s
  at 128 convex vertices).
- **Status & license:** MIT-licensed (links against LGPL-3.0 FLINT, MPFR, and GMP, which
  are bundled dynamically in prebuilt Python wheels). Every contact type is implemented and
  cross-checked against exact references; performance tuning is ongoing and the API may
  still evolve.

### Package and consumer names

| Surface | Name | Usage |
| --- | --- | --- |
| PyPI / pip package | `exact-max-rectangle` | `pip install exact-max-rectangle` |
| Python import module | `exact_max_rectangle` | `import exact_max_rectangle as emr` |
| CMake package | `choi_exact` | `find_package(choi_exact 0.2 CONFIG REQUIRED)` |
| CMake target & C++ namespace | `choi::choi` / `choi` | `target_link_libraries(app PRIVATE choi::choi)` |

Jump directly to [C++ usage](#using-it), [C++ installation](#installing-the-c-package),
[Python examples](https://github.com/DanielJG123/exact-max-rectangle/tree/main/examples/python),
or the [C++ example](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/largest_rectangle/README.md).

## Python quick start

Prebuilt wheels (`.whl`) and source distributions (`.tar.gz`) are available on
[PyPI](https://pypi.org/project/exact-max-rectangle/) and
[GitHub Releases](https://github.com/DanielJG123/exact-max-rectangle/releases) from
`v0.2.0` onward (`v0.1.0` contains only the C++ package).

```sh
pip install exact-max-rectangle
```

Run a first example (works outside a source checkout):

```python
import exact_max_rectangle as emr

poly = [(0, 0), (4, 0), (4, 3), (1, 3)]  # vertices in boundary order
r = emr.largest_rectangle(poly)
print(f"type={r.type}, area={r.area:.4f}, angle={r.angle:.4f} rad")
print("corners:", r.corners)

# Exact algebraic values (never silently rounded):
print("exact area:", r.exact.area.decimal(digits=30))
print("min poly:", r.exact.area.minimal_polynomial)
print("bounds:", r.exact.area.isolating_interval(bits=64))
```

Key Python API calls and attributes:

```python
r.type       # "A", "B1", ..., "F"
r.area       # float approximation (9.0 for the trapezoid above)
r.corners    # four (x, y) float pairs, counterclockwise
r.angle      # direction of the first side, radians in [0, pi/2)

r.exact.area                     # ExactNumber backed by FLINT qqbar (hashable & comparable with int/Fraction/float)
r.exact.area.minimal_polynomial  # primitive integer coefficients (c_0, ..., c_d), c_d > 0
r.exact.area.isolating_interval(bits=64)  # exact (Fraction, Fraction) isolating bounds
r.exact.area.decimal(digits=50)  # Arb midpoint decimal string (scientific notation for extreme scales; use isolating_interval() for certified bounds)
r.exact.corners                  # four (ExactNumber, ExactNumber) pairs, counterclockwise

emr.largest_rectangles(poly)            # every tied largest rectangle, in canonical order
emr.largest_by_type(poly)               # largest rectangle of each type present
emr.largest_rectangle(poly, threads=4)  # multi-threaded pruned solver (GIL released)
```

### Plotting with Matplotlib

Install with `python -m pip install exact-max-rectangle matplotlib`, then paste the code
into a notebook or a Python script to plot the polygon shown above.

```python
import exact_max_rectangle as emr
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

vertices = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
rectangle = emr.largest_rectangle(vertices)

fig, ax = plt.subplots()
ax.add_patch(Polygon(vertices, facecolor="none", edgecolor="black", label="Input polygon"))
ax.add_patch(Polygon(rectangle.corners, facecolor="tab:blue", alpha=0.35, label="Largest rectangle"))
ax.autoscale_view()
ax.set_aspect("equal")
ax.legend()
plt.show()
```

### Prebuilt wheels & Python details

Prebuilt wheels (Python 3.9–3.13) bundle FLINT 3, MPFR, and GMP dynamically so no C++
toolchain or math library installation is required on supported platforms:

| Platform | Prebuilt wheel | Notes |
| --- | --- | --- |
| **Linux** `x86_64` | `manylinux_2_28_x86_64` | Bundles FLINT 3.1.2, MPFR 4.2.1, GMP 6.3.0 |
| **Windows** `AMD64` | `win_amd64` | Bundles FLINT 3.6.0, MPFR 4.2.2, GMP 6.3.0, OpenBLAS, and MinGW-w64 runtime DLLs |
| **macOS** Apple Silicon (`arm64`) | `macosx_<runner>_arm64` (`macos-latest`, currently macOS 26+) | Built against Homebrew bottles (FLINT 3.6.0, MPFR 4.2.2, GMP 6.3.0). Older macOS versions and Intel (`x86_64`) Macs build from the source distribution. |

On platforms without a matching wheel, `python -m pip install exact-max-rectangle`
can build from the Python source distribution on PyPI. For a downloaded `v0.2.0`
Python source distribution, use `python -m pip install ./exact_max_rectangle-0.2.0.tar.gz`.
Building that release requires FLINT 3.1 or later, MPFR, GMP/GMPXX, CMake 3.18 or
later, and a C++17 compiler. Ubuntu 24.04 ships FLINT 3.0.1, so install a newer
FLINT and pass its prefix in `CMAKE_PREFIX_PATH` before building `v0.2.0` there.
CMake can use an installed `pedestrian_ray_shooting` package on that prefix path
or fetch its pinned sources.

- **Exactness of inputs & comparisons:** coordinates may be any `numbers.Integral` (such as
  `int`, `numpy.int32`, `numpy.int64`), `numbers.Rational` (`fractions.Fraction`),
  `decimal.Decimal`, or `float` / `numbers.Real` (`numpy.float32`, `numpy.float64`). Every
  finite IEEE-754 float is converted **exactly** to its dyadic rational (`Fraction(x)`), with
  zero rounding. For decimal values such as `0.1`, pass `Fraction(1, 10)` or `Decimal("0.1")`
  if you mean the exact tenth rather than the binary float `3602879701896397 / 2**55`.
  `ExactNumber` supports exact comparisons with `int`, `Fraction`, `Decimal`, and `float`
  (via `Fraction(x)`), and implements `__hash__` consistent with `__eq__`.
- **Orientation, collinearity & errors:** both counterclockwise and clockwise simple polygons
  are accepted (clockwise rings are normalized automatically), including polygons with
  non-consecutive collinear vertices (such as axis-aligned U-notches and architectural
  footprints). Invalid inputs — non-simple or zero-area polygons, fewer than 3 vertices,
  consecutive collinear (straight-angle) vertices, and non-finite coordinates — raise
  `ValueError` with the C++ library's diagnostic message.
- **GeoJSON / Shapely / GeoPandas interoperability:** `largest_rectangle`,
  `largest_rectangles`, and `largest_by_type` accept any object exposing a GeoJSON Polygon
  `__geo_interface__` (such as `shapely.Polygon` without holes), and `Rectangle` exposes
  `__geo_interface__` and `Rectangle.to_shapely()` without adding hard runtime dependencies.
  These exports use float64 corners in the input coordinate system and raise `ValueError`
  if rounding produces non-finite coordinates or an invalid polygon. Use `r.exact` for
  exact coordinates. Reproject geographic exports to longitude and latitude before writing
  GeoJSON, as shown in the GeoPandas example.
- **Runnable Python examples & plots:** see [`examples/python/`](https://github.com/DanielJG123/exact-max-rectangle/tree/main/examples/python) for
  end-to-end scripts covering basics and exact algebraic numbers, Matplotlib plotting,
  Shapely (`MultiPolygon`, hole rejection, collinear cleanup), GeoPandas/GeoJSON (with UTM
  metric projection), and NumPy `(n, 2)` arrays (`pip install "exact-max-rectangle[examples]"`).
- **LGPL & third-party licenses:** prebuilt binary wheels dynamically bundle FLINT 3, MPFR,
  and GMP (LGPL-3.0-or-later), statically link `nanobind` (BSD-3-Clause), and bundle
  OpenBLAS (BSD-3-Clause) and MinGW-w64 runtime DLLs on Windows. Full copies of
  `LGPL-3.0.txt`, `GPL-3.0.txt`, `LICENSE-OpenBLAS.txt`, `LICENSE-nanobind.txt`, bundled
  version inventories, and relinking instructions are shipped inside every wheel in
  `exact_max_rectangle/licenses/` and `.dist-info/licenses/`.

## Using it

Header-only, in namespace `choi` (`include/choi/largest.hpp`):

    #include "choi/largest.hpp"

    std::vector<prs::Point> ring = {...};            // simple polygon, exact coordinates
    const prs::SimplePolygon P(ring);
    const auto r = choi::largest_rectangle(P);       // std::optional<choi::Rectangle>
    r->area;                                         // exact real algebraic number (RealRoot)
    r->corners[i].first, r->corners[i].second;       // exact corners, counterclockwise
    r->type;                                         // "A", "B1", ..., "F"
    r->area.approx(); r->angle();                    // doubles, for display

`largest_rectangle(P)` uses the pruned solver on one thread: it skips work that provably
cannot beat the best rectangle found so far (spec/08). For several threads:

    const auto r = choi::largest(P, nullptr, 4);      // 4 threads; 0: all hardware threads

Both return the same rectangle (area, type and corners) for any number of threads, the first
of every largest rectangle in canonical order. `largest_rectangle_full(P)` gives the same
rectangle by the full per-type solver, the reference the tests compare with (issue #53). On
the test corpus the pruned solver takes about 20 s with one thread, against about 50 s for
the full one, and about 9 s with 6 threads (spec/03 3.22).

When several rectangles have exactly the largest area, `largest_rectangles(P)` (full solver)
and `largest_all(P, stats, threads)` (pruned) return all of them, each once, in a canonical
order: by their corners, listed counterclockwise from the lowest corner. A rectangle found by
several types is labelled with the earliest of them (A, B1, ..., F). `largest_rectangle` and
`largest` return the first, so their answer is the same rectangle every time (spec/03 3.23).

`largest_rectangles_by_type(P)` gives the largest rectangle of each type, and accepts a
`std::map<std::string, double>*` that receives the seconds spent per type (and `setup`).
`prs::exact(double)` turns a double into an exact rational. `tests/test_largest.cpp` checks
the returned corners independently (a rectangle, its area, inside P).

A runnable example with build instructions and an optional plot lives in
[`examples/largest_rectangle/`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/largest_rectangle/README.md)
(issue #79): it solves the 4x3 rectangle (exact area 12) and an L-shaped floor plan against
an installed package.

## Installing the C++ package

Versioned `exact-max-rectangle-<version>.tar.gz` archives are published on
[GitHub Releases](https://github.com/DanielJG123/exact-max-rectangle/releases) as
architecture-independent, relocatable CMake packages for C++17 consumers.

### Supported platforms & system dependencies

Requires **GMP** (with C++ bindings `gmpxx`), **MPFR**, and **FLINT ≥ 3.0**:

| Platform | Toolchain | System dependencies |
| --- | --- | --- |
| **Linux** (Ubuntu 24.04+ / Debian 13+)* | GCC / Clang (C++17), CMake ≥ 3.18 | `sudo apt-get install -y cmake ninja-build libgmp-dev libmpfr-dev libflint-dev` |
| **macOS** (Apple Silicon; Intel untested in CI) | Apple Clang (C++17), CMake ≥ 3.18 | `brew install cmake ninja gmp mpfr flint` |
| **Windows** (MSYS2 UCRT64 / MinGW64) | MinGW-w64 GCC (C++17), CMake ≥ 3.18 | `pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-gmp mingw-w64-ucrt-x86_64-mpfr mingw-w64-ucrt-x86_64-flint` |

\* Ubuntu 22.04 ships FLINT 2.8 and Debian 12 ships FLINT 2.9, which fail `ChoiDependencies.cmake` (FLINT ≥ 3.0 is required). On older Linux releases, build FLINT ≥ 3.0 from source.

You also need a compatible `pedestrian_ray_shooting` CMake package (`0.2.x`, at least `0.2.1`, matching the
pinned `v0.2.1` release of
[pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting/releases)).
Download its release archive, verify its SHA-256 against the digest pinned in
[`tools/prs-release.sha256`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/tools/prs-release.sha256) (and upstream `SHA256SUMS.txt` on the
`v0.2.1` release), and extract it. The extracted directory is a CMake prefix:

```sh
# Linux (and MSYS2). Each step runs only if the previous one succeeded, so nothing is
# extracted unless the checksum matches. Prefix: ./pedestrian-ray-shooting-0.2.1
curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/pedestrian-ray-shooting-0.2.1.tar.gz &&
  echo "f32bc49724b58f28f842a79893ede86eb28e01658cde5998e77771070b73005a  pedestrian-ray-shooting-0.2.1.tar.gz" | sha256sum -c &&
  tar -xzf pedestrian-ray-shooting-0.2.1.tar.gz
```

```sh
# macOS
curl -fLO https://github.com/DanielJG123/pedestrian-ray-shooting/releases/download/v0.2.1/pedestrian-ray-shooting-0.2.1.tar.gz &&
  echo "f32bc49724b58f28f842a79893ede86eb28e01658cde5998e77771070b73005a  pedestrian-ray-shooting-0.2.1.tar.gz" | shasum -a 256 -c &&
  tar -xzf pedestrian-ray-shooting-0.2.1.tar.gz
```

This is the archive the release workflow installs in every job
(`python3 tools/release_helper.py fetch-prs --dest DIR` does the same download, checksum
verification against both the local pin and upstream `SHA256SUMS.txt`, and extraction), and
one job checks that it matches the pinned source. To build from source instead, install from
the `v0.2.1` tag (on macOS with Homebrew, pass `-DCMAKE_PREFIX_PATH="$(brew --prefix)"` so
CMake finds Homebrew GMP):

```sh
git clone --branch v0.2.1 --depth 1 https://github.com/DanielJG123/pedestrian-ray-shooting.git prs-src
cmake -S prs-src -B prs-build -DCMAKE_BUILD_TYPE=Release -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF
cmake --install prs-build --prefix /path/to/prs-install
```

### Downloading and consuming a release

Download `exact-max-rectangle-<version>.tar.gz` and `SHA256SUMS.txt` from the
[latest release](https://github.com/DanielJG123/exact-max-rectangle/releases/latest),
verify the checksum, and extract:

```sh
sha256sum -c SHA256SUMS.txt --ignore-missing &&   # macOS: shasum -a 256 -c --ignore-missing
  tar -xzf exact-max-rectangle-<version>.tar.gz
```

Add both prefixes to `CMAKE_PREFIX_PATH`, along with any nonstandard dependency prefix
(such as `$(brew --prefix)` on macOS or `C:/msys64/ucrt64` on Windows MSYS2). Both
packages may also be installed into a single prefix. A minimal consumer `CMakeLists.txt` is:

```cmake
cmake_minimum_required(VERSION 3.18)
project(rectangle_example LANGUAGES CXX)
find_package(choi_exact 0.2 CONFIG REQUIRED)
add_executable(rectangle_example main.cpp)
target_link_libraries(rectangle_example PRIVATE choi::choi)
```

Use [`tests/package_consumer/main.cpp`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/tests/package_consumer/main.cpp) as
`main.cpp`. It calls `choi::largest_rectangle` and checks that the area is exactly 12.

```sh
cmake -S . -B build -DCMAKE_PREFIX_PATH="/path/to/exact-max-rectangle-<version>;/path/to/prs-install"
cmake --build build
```

To install the package from a source checkout, configure with
`-DCHOI_BUILD_TESTS=OFF` and run `cmake --install build --prefix /path/to/install`.
To produce the release archive from that configuration, run
`cpack --config build/CPackConfig.cmake -B dist`.

## What it implements

The implementation follows Choi, Lee and Ahn's paper closely:
- staircases maintained with the event map and event queues;
- rectangles detected at the paper's events;
- feasibility checked by ray shooting.

The plan, the paper inventory and every reading or departure from the text are in
`spec/`, mainly `spec/03_assumptions_and_gaps.md` and `spec/06_types_A_F.md`.

The paper classifies a largest rectangle by its contacts with the polygon. A side contact
(sc) is a reflex vertex on a side; a corner contact (cc) is a corner on an edge. Each type
has its own procedure. `largest_rectangles_by_type` (`include/choi/largest.hpp`) runs them
all and returns the largest rectangle of each type, exactly.

| Type | Paper | Where | Contacts | Tested against |
|---|---|---|---|---|
| A | Section 3 | `type_a.hpp` | ccs on two opposite corners at convex vertices (squares) | brute force (`test_type_a`) |
| B1, B2 | Sections 4.4, 4.5 | `type_b.hpp` | B1: four scs; B2: three scs and a cc | brute-force reference `tests/b_reference.hpp` (`test_type_b1`, `_b2`) |
| B3 | Section 4.6, Lemma 14 | `type_b3.hpp`: the paper's per-pair procedure (spec/03 3.19), with the ends where a second vertex reaches the top or right side (3.31), and every corner end where the area falls into the feasible side (3.32); the earlier sweep is `TypeB3Sweep` in `type_b.hpp` | two scs and a cc | the same reference (`test_type_b3`): every interior maximum of the clamped area function is required; other interval ends are each verified: reported by another type, or not a local maximum (3.32) |
| C, D | Section 5 | `type_cd.hpp`, on `families.hpp` | ccs on two or three corners with one or two scs | brute-force reference `tests/pattern_reference.hpp` (`test_cde_vs_reference`, `test_pattern_reference`); exact self-check (`test_type_cd`); corpus |
| E | Section 6 | `type_cd.hpp` | an sc on one side, ccs at both ends of the opposite side | brute-force reference `tests/pattern_reference.hpp` (`test_cde_vs_reference`, `test_pattern_reference`); exact self-check (`test_type_cd`); corpus |
| F | Section 7 | `type_f.hpp` | F1: ccs on three corners; F2: on all four | brute force over every F1 and F2 determining set (`test_type_f`) |

The layers below the types:

| Layer | Where | Tested by |
|---|---|---|
| Ray shooting and visibility polygons, with rational or algebraic coordinates (`FieldRayShooter`, used for the feasibility checks of types F and B3 in O(log n), spec/06 6.2 and spec/03 3.19) | [pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) | its own suite; `test_type_f` cross-checks F's shots against an exact scan |
| Exact algebraic numbers | `algebraic.hpp` | `test_algebraic`, `test_algebraic_rays` |
| Staircase at a fixed angle (Section 4.1), O(n) traversal of the boundary of V(u) | `staircase.hpp` | `test_staircase`, `test_staircase_construction` |
| Event catalogue through the rotation (Section 4.2) | `tests/event_catalogue.hpp` | `test_event_catalogue` |
| Event map, event queue, maintained staircase (Section 4.2) | `event_map.hpp`, `maintained_staircase.hpp` | `test_maintained_staircase`, `test_coincident_events` |
| Double staircase (Section 4.3) | `double_staircase.hpp` | `test_double_staircase` |
| Shared family engine and incremental detection for B2, C, D, E (also `TypeB3Sweep`, now used only for measurements and cross-checks) | `families.hpp` | the B2, C, D and E tests compare incremental and recomputed modes exactly |

Status and limits:
- C, D and E are compared with a brute-force reference (`tests/pattern_reference.hpp`,
  spec/07) on three polygons (`test_cde_vs_reference`): every one of the 130 production
  rectangles is a reference maximum, and of the reference's 134, the 4 not reported are
  interval ends with an extra contact, classified as hand-overs to another type by that
  rule, and each is verified: another production type reports it, or it is shown not to
  be a local maximum (spec/03 3.32). The coverage is small: three polygons of 16, 10
  and 10 vertices, and D2 occurs once.
- B3 and C follow the paper's per-candidate O(log n) ray checks (spec/03 3.19, 3.20). C's
  check at an interval end also isolates roots and scans the n vertices and edges, so it
  is linear per endpoint candidate (spec/03 3.31). The
  incremental detection of E still has an O(n^3 log n) upper bound per top contact,
  above the paper's (spec/03 3.16, 3.18). Families keyed by edge, as the paper counts them,
  were tried: exact only with extra conditions, and then slower (spec/03 3.36).
- No test polygon has an interior maximum of B3's midpoint shape. A search suggests the
  contact conditions exclude them, but that is not proved (spec/03 3.19).
- Input scope (issues #3, #82, #83; spec/03 3.27, 3.39): every simple polygon accepted by
  `prs::SimplePolygon` is supported directly by all public entry points in `largest.hpp`,
  including non-consecutive collinear vertices (such as rectilinear floor plans, rebates,
  setbacks, and oblique collinear walls). Three consecutive collinear vertices (a 180-degree
  straight angle) are rejected by `prs::SimplePolygon` and can be stripped with
  `choi::without_straight_angles(ring)`, which leaves the polygon and its largest rectangle
  unchanged. `GeneralPositionError` is no longer thrown by any public solver entry point in
  `largest.hpp`; `choi::collinear_triple(P)` and `choi::require_general_position(P)` remain
  available in `include/choi/general_position.hpp` for callers that want an explicit
  general-position check.
- Output contract for ties and sliding optima (spec/03 3.39): `largest_rectangles` and
  `largest_all` return distinct globally largest rectangles in canonical order, and
  `largest_rectangle` / `largest` return the first in that order. A simple polygon cannot
  have a 1D translation (sliding) continuum of globally largest rectangles; if any
  algebraic family has constant area over an orientation interval, its closed endpoint
  placements are reported.

## Building

Dependencies: a C++17 compiler, GMP (with gmpxx), FLINT 3 (and MPFR, which FLINT needs), CMake 3.18 or later (pedestrian-ray-shooting needs it), and Ninja. Several threads need FLINT and MPFR built thread-safe (with thread-local storage, the default for both); otherwise `largest(..., threads)` runs on one thread. Note: `include/choi/algebraic.hpp` uses FLINT's internal Sturm real-root counter `_fmpz_poly_num_real_roots_sturm` (verified on FLINT 3.0.1 through 3.6.0).
Source builds use `PRS_SOURCE_DIR` (by default `../pedestrian-ray-shooting`) if it
points to a checkout. Without a checkout, a build with tests disabled can use the
installed ray-shooting package. Otherwise CMake fetches the pinned v0.2.1 sources
from GitHub. The tests use fixtures from those sources.

**Windows (MSYS2).** Install MSYS2's mingw64 toolchain and libraries:

    pacman -S mingw-w64-x86_64-gcc mingw-w64-x86_64-gmp mingw-w64-x86_64-flint

Any CMake and Ninja work, for example `pip install cmake ninja`. From a Git Bash or MSYS2
shell:

    export PATH=/c/msys64/mingw64/bin:$PATH
    cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
          -DCMAKE_CXX_COMPILER=g++ -DCMAKE_PREFIX_PATH=C:/msys64/mingw64
    ninja -C build -j1

Notes:
- Keep `/c/msys64/mingw64/bin` on `PATH` when running the binaries too. Without it they
  load the wrong runtime DLLs and die at start with status 0xc0000139.
- Each test is one large, template-heavy translation unit: compiling one takes about 3 GB of
  memory, so choose `-j` by memory (`-j1` when it is short). `-DCHOI_FAST_TESTS=ON` compiles
  the suite at `-O1`, about a third faster to build and at most a few percent slower to run;
  the experiments and the benchmark keep the build type's flags.
- `-DCHOI_BUILD_TESTS=OFF` builds only the header library target `choi::choi`.

**Linux or macOS.** With GMP and FLINT 3 from the system package manager, the same
`cmake` and `ninja` commands work without the prefix path.

## Continuous integration

The `CI` workflow runs on every pull request update and on pushes to `main`. It runs
on Ubuntu and macOS in a public repository. In a private repository, automated runs use
Ubuntu and manual runs still use both platforms. GitHub branch protection requires the
`Full CTest suite` check on pull requests to `main`. That check requires the test matrix
to succeed. Each runner executes all registered CTest cases, including the slower reference
checks, and tests the relocated CMake package.

To rerun the full suite, use **Re-run all jobs** on the workflow run. **Actions → CI →
Run workflow** starts a fresh run on a selected ref. The **Record tested revision** step
logs the checkout SHA for each runner, which is the test merge commit on pull requests.
It also logs the pull request head SHA. Each runner uploads available CTest logs as a
`ctest-logs-<runner>` artifact.

### Releasing

`.github/workflows/release.yml` automates versioned releases (issues #46 and #48):

1. Update the version in `CMakeLists.txt` (`project(choi_exact VERSION X.Y.Z ...)`) and
   `CITATION.cff` (and `pyproject.toml` once the Python bindings are added).
2. Push a matching tag `vX.Y.Z` (or `vX.Y.Z-rc.1` for a prerelease). You can also run a
   dry-run via **Actions -> Release -> Run workflow** without creating a release.
3. The workflow checks version parity, runs the full CTest suite, builds and verifies the
   relocatable `exact-max-rectangle-X.Y.Z.tar.gz` CMake package against standalone
   consumers on Ubuntu, macOS, and Windows (MSYS2), generates `SHA256SUMS.txt`, and
   publishes a GitHub Release with install notes and checksums.
4. Once `pyproject.toml` is present (issue #48), the same workflow automatically builds
   and tests the Python source distribution and multi-platform wheels (`cibuildwheel`),
   attaches them to the GitHub Release, and optionally publishes them to PyPI via OIDC
   Trusted Publishing when the `pypi` GitHub environment is configured and the repository
   variable `PUBLISH_PYPI` is set to `true`.

## Running the tests

    ctest --test-dir build --output-on-failure --no-tests=error -j 12

The suite has 23 test programs, registered as 36 ctest entries: the heaviest run one entry
per polygon, the same checks as one run, so that `-j` spreads them over the cores. Running a
test takes little memory (under 200 MB), so use about as many jobs as the machine has
threads. On the development laptop (i7-1280P) the whole suite takes about 3.3 minutes with
`-j 12`, against about 12 minutes serially. `ctest --test-dir build -L quick` runs the quick
tier (a few seconds per test) while editing. Timings vary a lot between machines and
sessions (spec/03 3.17, 3.28).

Each test can also be run directly with larger sizes. The first argument is usually the
number of polygons:

    build/test_type_b1 30          # B1 on 30 polygons
    build/test_type_f 8 5          # type F on polygon 5 only (ctest runs "7 3")
    build/test_maintained_staircase

A test prints its counts and ends with a line `<name>: N checks, M failures`; the exit
status is nonzero on any failure.

Experiments, the benchmark and the references beyond the suite (`experiment_largest`,
`experiment_largest_f`, `experiment_assembly`, `choi_benchmark`, `test_cde_vs_reference`
and others) are not in the default build: build them with
`cmake --build build --target experiments`, or one by name.

## Comparing with an independent solver

The results were also checked against ProjectMIR, an earlier exact solver for the same
problem by the same author, built on different methods (not public). Its runs recorded
the largest rectangle (area as a double, and its type) for each polygon of a test corpus.
`tools/compare_projectmir_results.py` compares those records with `experiment_largest`,
given the corpus file (`corpus.json`) and the recorded runs (`combined.jsonl`), after
`cmake --build build --target experiment_largest`:

    python tools/compare_projectmir_results.py rings corpus.json > rings.txt
    build/experiment_largest rings.txt > ours.txt
    python tools/compare_projectmir_results.py compare ours.txt corpus.json combined.jsonl

Cases with collinear vertex triples are out of scope and skipped. Our largest area over
all types must agree with the recorded area to 1e-12 relative. Where ProjectMIR's optimum
is of type F, our type F area must also agree. The type a rectangle is filed under may
differ: at a breaking configuration a rectangle satisfies several types at once.

Current result: of 27 cases, 2 have collinear vertices and 2 have no recorded result. The
other 23 all agree, including all five type F optima.

### A numerical reference for convex polygons

ProjectMIR follows the same paper, so it cannot catch a misreading the two solvers share.
`tools/convex_reference.py` does not use the paper at all. At a fixed angle, the largest
rectangle in a convex polygon solves a concave program (maximize log width + log height
with every corner inside every edge's half-plane); the tool solves it with SciPy at 720
angles over a quarter turn and refines the best one. The search uses floating-point
feasibility tolerances and samples orientations. If a reference area exceeds the solver's
beyond the comparison tolerance, verify a feasible rectangle independently before
concluding that the solver missed one. The 300 seeded convex integer polygons and their
reference areas are committed in `tests/corpus/convex_reference/`:

    cmake --build build --target choi_benchmark
    build/choi_benchmark tests/corpus/convex_reference/rings.txt 1 1 > convex_solver.csv
    python tools/convex_reference.py compare tests/corpus/convex_reference/reference.csv convex_solver.csv

`python tools/convex_reference.py generate` rebuilds `rings.txt` byte for byte, and
`python tools/convex_reference.py reference rings.txt reference.csv` recomputes the
reference (NumPy and SciPy).

## Benchmarking

`choi_benchmark` times the library's own entry point per type on a rings file, and
`tools/benchmark.py` generates polygons, runs it, and summarises (see its docstring). Build it
first with `cmake --build build --target choi_benchmark`:

    python tools/benchmark.py rings --family star --sizes 8 16 32 --seeds 3 > rings.txt
    python tools/benchmark.py run build/choi_benchmark rings.txt --repeats 3 > results.csv
    python tools/benchmark.py summary results.csv          # median seconds per family and n
    python tools/benchmark.py run build/choi_benchmark rings.txt --threads 4 > pruned.csv   # largest() only
    python tools/benchmark.py rings --corpus corpus.json > corpus_rings.txt
    python tools/benchmark.py run build/choi_benchmark corpus_rings.txt > corpus.csv
    python tools/benchmark.py projectmir corpus.csv combined.jsonl

The CSV has one row per polygon and part: each type (time and its largest rectangle with
corners), `setup` (ray shooters, event maps, mirror image) and `total`. Families are random
star-shaped polygons: `star`, `spiky` (deep notches) and `mild` (nearly convex). The
`projectmir` step joins the totals with ProjectMIR's recorded exact runs (its solver time,
area and type). Times from different sessions or machines are not comparable without care
(spec/03 3.17); run with nothing else heavy on the machine and use `--repeats`.

**In pull requests** (`.github/workflows/pr-performance.yml`, issue #54), CI builds
`choi_benchmark` for the PR's base and head on one Ubuntu runner, each with its own CMake and so
its own pinned ray-shooting version. It runs both on `tests/bench/pr_rings.txt`: ten small
fixtures (random stars, office-style outlines and skewed convex shapes, whose answers cover
types B1, B2, C, E and F). It runs the full per-type solver and the pruned `largest()` on one
thread, three times each, interleaved. The run's summary page shows the median seconds per
fixture, base against head, and per type for the full solver; the raw CSVs are the
`pr-performance` artifact.
- **Answers first:** if any fixture's area or type differs between base and head, or between
  runs, the summary says so first, since the timings then compare different work.
- **Informational:** the job reports and never blocks. A runner's timings vary by a few percent
  from run to run, so read a change of a few percent as noise.
- **To reproduce:** build both revisions' `choi_benchmark`, run
  `choi_benchmark tests/bench/pr_rings.txt 1` (full) and `... 1 1` (pruned, one thread) as
  `results/<base|head>-<full|pruned>-<k>.csv`, add `results/environment.txt` with `base <sha>`
  and `head <sha>` lines, then run `python tools/compare_pr_benchmark.py results`.
- **Cost:** while the repository is private, each run uses Actions minutes: two builds and about
  10 minutes of runs per push to a PR.

### Profiling workflow

For repeatable corpus timings, stage breakdowns, F-pruning counters, thread scaling, and
size-scaling exponents (issue #10), run **Actions → Profile → Run workflow**
(`.github/workflows/profile.yml`, separate from PR and push CI). Automated tag releases in
`.github/workflows/release.yml` also invoke its public `general-smoke` baseline via
`workflow_call` after publishing the GitHub Release (larger and dissertation runs remain
manual). It streams a live progress bar with ETA and heartbeats, publishes a Markdown
summary, and uploads raw repeats and CSVs as artifacts. See
[docs/profiling-workflow.md](https://github.com/DanielJG123/exact-max-rectangle/blob/main/docs/profiling-workflow.md) for inputs, local reproduction via
`tools/profile_runner.py`, and the realistic corpus (`tests/corpus/realistic/`).

## Deviations from the paper

Every reading is recorded with its evidence in spec/03. Three of them change what the
paper says, not only how its text is read.

**Lemma 6 is false for the first and last steps; corrected (spec/03 3.6).** The lemma says
an edge that leaves a step (a, b) by a step event does not reappear on the staircase until
a_y > u_y. Its proof treats a and b as fixed points. The first and last steps have a foot
of u's ray as an end, and a foot slides along its edge and jumps at ray events. So the
edge can return earlier. There is a counterexample checked with the reference staircase
alone (`star(22, 1008, 0.05)`, u = 11, edge 18).
- *Correction:* the edge does not reappear until a_y > u_y or, if a or b is a foot, until
  the next ray event.
- *Effect:* Lemma 7 still follows, since each rotation has O(n) such resets. So Lemma 10
  and the O(n^3 log n) bound stand.
- *Status:* proved for steps between two vertices. Supported by tests, not proved, for
  steps with a foot end.

**Coincident events (spec/03 3.6).** General position does not keep events apart. A
step's hinge passes through a vertex whenever an angle a v b is right, which is common in
orthogonal polygons. In centrally symmetric polygons, a merge can fall on a ray event.
The paper processes events one by one.
- *What we do:* every handler writes the staircase as it is just after the event
  orientation, decided by exact one-sided signs. So repeating an event changes nothing, and
  events at one orientation can be processed in any order. Steps created at an
  orientation also take the other candidates at that orientation.
- *Evidence:* `test_coincident_events` uses symmetric and rotated orthogonal polygons,
  about 9,400 coincident candidates. Every rotation equals the definition. Under the first
  reading, 28 of 104 symmetric rotations were wrong.
- *Assumption dropped:* the unstated assumption A4 (no two events at one orientation) is
  not needed.

**Foot hinges (spec/03 3.5 and 3.6).** The corner of the first and last steps is built from
a foot of u's leftward or downward ray. It can hit an edge at an orientation that is a
cubic or quartic root, not a vertex alignment. The paper's event list covers it only under
"the hinge of a step hits a polygon edge". Lemma 12's queries for these steps name no
source for such events.
- *What we do:* schedule these hinge events. Each query is read as a ray shot that returns
  the edge the ray hits now, and the hinge event follows from those edges in O(1).
- *Rays from a foot:* these have no visibility polygon. They are shot with
  pedestrian-ray-shooting at a rational orientation, in an interval where the hit edge
  cannot change.
- *Ties:* hinge candidates are processed first at one orientation.
- *Evidence:* leaving the foot hinges out gives 12 missed staircase changes in
  `test_event_catalogue`. Querying only one of the two rays fails on comb polygons.

Other readings worth knowing, also in spec/03 and spec/06:
- the O(n) staircase traversal uses the boundary of V(u), not the boundary of P (3.5);
- B1's delegation of pinwheel configurations to other top vertices and types (3.9);
- sides and areas are reduced by polynomial gcd to remove 0/0 points at axis-aligned
  optima (3.14);
- the type F readings F1 to F11 (spec/06 6.2).

## Related repositories

| Repository | Role | Language | License |
| --- | --- | --- | --- |
| [`exact-max-rectangle`](https://github.com/DanielJG123/exact-max-rectangle) *(this repo)* | Exact maximum-area inscribed rectangle in a simple polygon (pruned & multi-threaded solver, exact algebraic outputs, PyPI wheels and CMake package) | Python & header-only C++17 | MIT *(links FLINT/MPFR/GMP, LGPL-3.0)* |
| [`pedestrian-ray-shooting`](https://github.com/DanielJG123/pedestrian-ray-shooting) | Standalone exact O(log n) ray shooting (Hershberger–Suri Steiner triangulation), segment containment, O(n) vertex visibility polygons, and algebraic-field ray shooting used underneath this solver | Header-only C++17 | MIT *(links GMP, LGPL-3.0 / GPL-2.0)* |
| [`ProjectMIR`](https://github.com/DanielJG123/ProjectMIR) | Earlier exact implementation of Choi, Lee and Ahn's algorithm with an interactive rotating-staircase HTML viewer, contact inspection, and built-in visualizers (source build, small inputs) | Python & C++17 | GPL-3.0 |

## Citing

If you use this library, please cite the paper whose algorithm it implements (above);
`CITATION.cff` gives both the paper and this software.

## License

MIT; see `LICENSE`. Ray shooting comes from
[pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) (MIT).
The arithmetic links against [FLINT](https://flintlib.org) (LGPL-3.0) and GMP (LGPL-3.0
or GPL-2.0).
