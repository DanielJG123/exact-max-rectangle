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

### Random polygon demo and interactive explorer

To generate a repeatable random polygon, solve it, and plot the result without a source
checkout, paste this snippet or run the full standalone script
[`examples/python/06_random_polygon.py`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/python/06_random_polygon.py):

```python
import math, random, time
import exact_max_rectangle as emr
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

seed = 42  # change or generate a fresh integer seed to replay any shape
rng = random.Random(seed)
n = 10
angles = [i * math.tau / n + rng.uniform(-0.3, 0.3) * math.tau / n for i in range(n)]
poly = [(10 * math.cos(a), 10 * math.sin(a)) for a in angles]

t0 = time.perf_counter()
rect = emr.largest_rectangle(poly)
dt = time.perf_counter() - t0
print(f"seed={seed}, type={rect.type}, area={rect.area:.4f}, time={dt:.3f}s")

fig, ax = plt.subplots()
ax.add_patch(Polygon(poly, facecolor="#eef3f8", edgecolor="black", label=f"Convex {n}-gon"))
ax.add_patch(Polygon(rect.corners, facecolor="tab:blue", alpha=0.3, label=f"Largest rectangle ({rect.type})"))
ax.autoscale_view()
ax.margins(0.14)
ax.set_aspect("equal")
ax.set_title(f"seed={seed} | area={rect.area:.4f} | {dt:.3f}s (float64 display)")
ax.legend(loc="upper right")
plt.show()
```

For both convex and single-notch concave polygons, headless `--save` output, replayable
random seeds, and an optional Matplotlib widget explorer, download
[`06_random_polygon.py`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/python/06_random_polygon.py)
and run:

```sh
python -m pip install exact-max-rectangle matplotlib
python 06_random_polygon.py --vertices 10 --shape concave --seed 42
python 06_random_polygon.py --vertices 12 --shape convex --seed 17 --save preview.png
python 06_random_polygon.py --interactive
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
  a repeatable random-polygon demo and interactive explorer,
  Shapely (`MultiPolygon`, hole rejection, collinear cleanup), GeoPandas/GeoJSON (with UTM
  metric projection), and NumPy `(n, 2)` arrays (`pip install "exact-max-rectangle[examples]"`).
- **LGPL & third-party licenses:** prebuilt binary wheels dynamically bundle FLINT 3, MPFR,
  and GMP (LGPL-3.0-or-later), statically link `nanobind` (BSD-3-Clause), and bundle
  OpenBLAS (BSD-3-Clause) and MinGW-w64 runtime DLLs on Windows. Full copies of
  `LGPL-3.0.txt`, `GPL-3.0.txt`, `LICENSE-OpenBLAS.txt`, `LICENSE-nanobind.txt`, bundled
  version inventories, and relinking instructions are shipped inside every wheel in
  `exact_max_rectangle/licenses/` and `.dist-info/licenses/`.

## Using it

Header-only C++17 library in namespace `choi` (`#include <choi/largest.hpp>`, CMake target
`choi::choi`). A complete, self-contained `main.cpp` solving a 6-vertex L-shaped floor plan:

```cpp
#include <choi/largest.hpp>

#include <iostream>
#include <vector>

int main() {
    const std::vector<prs::Point> ring{
        {0, 0}, {4, 0}, {4, 2}, {2, 2}, {2, 5}, {0, 5},
    };
    const prs::SimplePolygon polygon(ring);
    const auto r = choi::largest_rectangle(polygon);
    if (!r) {
        std::cerr << "No inscribed rectangle found\n";
        return 1;
    }

    std::cout << "type:  " << r->type << "\n";
    std::cout << "area:  " << r->area.approx()
              << " (exact == 10: "
              << (r->area == choi::RealRoot(choi::Rational(10)) ? "true" : "false")
              << ")\n";
    std::cout << "angle: " << r->angle() << " rad\n";
    for (int i = 0; i < 4; ++i) {
        std::cout << "corner " << i << ": ("
                  << r->corners[i].first.approx() << ", "
                  << r->corners[i].second.approx() << ")\n";
    }
    return 0;
}
```

Expected output (verified from a clean consumer directory against an installed package):

```text
type:  D
area:  10 (exact == 10: true)
angle: 0 rad
corner 0: (0, 0)
corner 1: (2, 0)
corner 2: (2, 5)
corner 3: (0, 5)
```

For a fuller standalone C++ consumer with multiple fixtures, collinear and invalid-input
handling, CTest verification, and an optional Matplotlib plot, see the primary C++ example
in [`examples/largest_rectangle/README.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/largest_rectangle/README.md).

Key C++ API calls (`include/choi/largest.hpp`):
- `choi::largest_rectangle(P)` runs the pruned solver on one thread, skipping work that
  provably cannot beat the best rectangle found so far. For several threads:

  ```cpp
  const auto r = choi::largest(P, nullptr, 4);  // 4 threads; 0 uses all hardware threads
  ```

  Both return the same rectangle (area, type, and corners) for any thread count—the first
  globally largest rectangle in canonical order. `choi::largest_rectangle_full(P)` returns
  the same rectangle using the unpruned per-type solver.
- When several rectangles tie for the exact largest area, `choi::largest_rectangles(P)`
  (full) and `choi::largest_all(P, stats, threads)` (pruned) return all distinct maxima in
  canonical order (counterclockwise from the lowest corner, labelled with the earliest
  matching type `A`, `B1`, …, `F`).
- `choi::largest_rectangles_by_type(P)` returns the largest rectangle of each type and
  accepts an optional `std::map<std::string, double>*` for per-type timings.
- `prs::exact(double)` converts a `double` to its exact rational coordinate;
  `choi::without_straight_angles(ring)` strips consecutive 180-degree vertices before
  constructing `prs::SimplePolygon`.

## Installing the C++ package

You can consume `exact-max-rectangle` either from a **prebuilt CMake release archive** or
by **building and installing from source**. Both paths provide the `choi_exact` CMake
package and `choi::choi` header-only target.

### Supported platforms & system dependencies

Both paths below use a C++17 compiler, CMake 3.18 or later, Ninja, GMP with C++
bindings (`gmpxx`), MPFR, and FLINT 3.1 or later for the published `v0.2.0`
headers. Several threads require thread-safe FLINT and MPFR, which is the default.

| Platform | Shell & toolchain | System dependencies | Dependency prefix |
| --- | --- | --- | --- |
| **Linux** (Ubuntu 26.04 / Debian 13)* | GCC / Clang (C++17), CMake ≥ 3.18 | `sudo apt-get install -y build-essential cmake ninja-build libgmp-dev libmpfr-dev libflint-dev` | System default |
| **macOS** (Apple Silicon; Intel untested in CI) | Xcode Command Line Tools (C++17), CMake ≥ 3.18 | `brew install cmake ninja gmp mpfr flint` | `$(brew --prefix)` (typically `/opt/homebrew`) |
| **Windows** (MSYS2 **MINGW64**)** | **MSYS2 MINGW64** shell, MinGW-w64 GCC (C++17), CMake ≥ 3.18 | `pacman -S mingw-w64-x86_64-gcc mingw-w64-x86_64-cmake mingw-w64-x86_64-ninja mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr mingw-w64-x86_64-flint` | `C:/msys64/mingw64` |

\* Ubuntu 24.04 ships FLINT 3.0.1. To use the `v0.2.0` archive or build that tag on
Ubuntu 24.04, install [FLINT 3.1 or later](https://flintlib.org/downloads.html)
separately and set `DEP_PREFIX` to its installation prefix. Install the other
Linux prerequisites from the table.

\*\* **MSYS2 subsystem rule:** Use **MSYS2 MINGW64** consistently (shell, `mingw-w64-x86_64-*` packages, and `C:/msys64/mingw64` prefix) so both `exact-max-rectangle` and `pedestrian-ray-shooting` share one validated Windows setup. Keep `/c/msys64/mingw64/bin` on `PATH` when running built binaries—otherwise Windows loads the wrong runtime DLLs and exits with `0xc0000139`. (MSYS2 **UCRT64** with `mingw-w64-ucrt-x86_64-*` and `C:/msys64/ucrt64` is also validated for release archives in `.github/workflows/release.yml`, but never mix MINGW64 and UCRT64 shells, packages, or prefixes.)

### Option 1: Prebuilt CMake release archives

Versioned `exact-max-rectangle-<version>.tar.gz` archives are published on
[GitHub Releases](https://github.com/DanielJG123/exact-max-rectangle/releases) as
architecture-independent, relocatable CMake packages. They require a compatible
`pedestrian_ray_shooting` CMake package (`0.2.x`, at least `0.2.1`, matching the pinned
`v0.2.1` release of
[pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting/releases)).

**1. Download, verify, and extract `pedestrian-ray-shooting` `v0.2.1`** (digest pinned in
[`tools/prs-release.sha256`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/tools/prs-release.sha256)
and upstream `SHA256SUMS.txt`):

```sh
# Linux and MSYS2 MINGW64 (nothing is extracted unless the checksum matches)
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

*(From a source checkout, `python3 tools/release_helper.py fetch-prs --dest DIR` automates
this download, checksum check against both the local pin and upstream `SHA256SUMS.txt`,
and extraction.)*

**2. Download, verify, and extract the C++ archive.** Run this in the same
directory as step 1. It verifies the checksum for the named C++ archive before
extracting it.

```sh
choi_version=0.2.0
choi_archive="exact-max-rectangle-${choi_version}.tar.gz"
choi_release="https://github.com/DanielJG123/exact-max-rectangle/releases/download/v${choi_version}"

if command -v sha256sum >/dev/null 2>&1; then
  check_sha256() { sha256sum -c "$1"; }
else
  check_sha256() { shasum -a 256 -c "$1"; }
fi

curl -fLO "$choi_release/$choi_archive" &&
  curl -fLO "$choi_release/SHA256SUMS.txt" &&
  awk -v file="$choi_archive" '$2 == file' SHA256SUMS.txt > "$choi_archive.sha256" &&
  test -s "$choi_archive.sha256" &&
  check_sha256 "$choi_archive.sha256" &&
  tar -xzf "$choi_archive"
```

**3. Configure, build, and run your consumer program** from a clean directory containing
`main.cpp` (the complete example in [Using it](#using-it) above) and this `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.18)
project(rectangle_example LANGUAGES CXX)

find_package(choi_exact 0.2 CONFIG REQUIRED)

add_executable(rectangle_example main.cpp)
target_link_libraries(rectangle_example PRIVATE choi::choi)
```

Save both files in the directory containing the two extracted package folders.
Set `DEP_PREFIX` before building if your dependency libraries are outside the
system search paths.

- **Linux with system dependencies:** leave `DEP_PREFIX` unset.
- **Linux with a separate FLINT installation:** set `DEP_PREFIX` to that installation's absolute prefix.
- **macOS:** `export DEP_PREFIX="$(brew --prefix)"`
- **Windows (MSYS2 MINGW64 shell):** `export DEP_PREFIX="C:/msys64/mingw64"`

```sh
package_root="$PWD"
if command -v cygpath >/dev/null 2>&1; then
  package_root="$(cygpath -am "$package_root")"
fi
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$package_root/exact-max-rectangle-${choi_version:-0.2.0};$package_root/pedestrian-ray-shooting-0.2.1${DEP_PREFIX:+;$DEP_PREFIX}"
cmake --build build
./build/rectangle_example
```

### Option 2: Building and installing from source

Clone and install `pedestrian-ray-shooting` (`v0.2.1`) and `exact-max-rectangle` into a
shared prefix (or separate prefixes):

```sh
# 1. Clone and install pedestrian-ray-shooting v0.2.1
git clone --branch v0.2.1 --depth 1 https://github.com/DanielJG123/pedestrian-ray-shooting.git prs-src
cmake -S prs-src -B prs-build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF \
  -DCMAKE_PREFIX_PATH="${DEP_PREFIX:-}"
cmake --install prs-build --prefix /path/to/install

# 2. Clone and install exact-max-rectangle (headers and CMake config only)
git clone https://github.com/DanielJG123/exact-max-rectangle.git
cd exact-max-rectangle
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCHOI_BUILD_TESTS=OFF \
  -DCMAKE_PREFIX_PATH="/path/to/install${DEP_PREFIX:+;$DEP_PREFIX}"
cmake --install build --prefix /path/to/install
```

Set `DEP_PREFIX` as shown for your platform in Option 1 before running these commands.

Notes for source builds and developing on the repository:
- **Ray-shooting discovery:** source builds check `PRS_SOURCE_DIR` (by default
  `../pedestrian-ray-shooting`) if it points to a local checkout. Without a checkout, a
  `-DCHOI_BUILD_TESTS=OFF` build uses an installed `pedestrian_ray_shooting` package on
  `CMAKE_PREFIX_PATH`; otherwise CMake fetches the pinned `v0.2.1` sources from GitHub
  (tests use fixtures from those sources).
- **Building the CTest suite:** omit `-DCHOI_BUILD_TESTS=OFF` and run `cmake --build build -j1`
  (each test is a large, template-heavy translation unit taking ~3 GB of RAM to compile;
  choose `-j` by available memory). Passing `-DCHOI_FAST_TESTS=ON` compiles tests at `-O1`
  (about a third faster to build and at most a few percent slower to run; experiments and
  benchmarks keep the build type's flags).
- **Packaging a release tarball locally:** from a `-DCHOI_BUILD_TESTS=OFF` build directory,
  run `cpack --config build/CPackConfig.cmake -B dist`.
- **Primary runnable C++ example:** once installed, follow
  [`examples/largest_rectangle/README.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/largest_rectangle/README.md)
  to build and run the multi-fixture example and optional plot against your install prefix.

## Verification and benchmarks

CTest covers the contact types, staircase events, and agreement between solver
modes. The project also uses external cross-checks.

- **Exact per-type and solver checks** include brute-force reference comparisons
  for `A`–`F`, agreement between the full and pruned solvers, exact containment
  and area checks, and coincident-event tests on symmetric and orthogonal polygons.
- **Independent solver cross-check:** compared against
  [`ProjectMIR`](https://github.com/DanielJG123/ProjectMIR) (an earlier exact solver by
  the same author); all 23 comparable corpus cases agree to `1e-12` relative, including
  all five Type F optima.
- **Numerical convex cross-check** uses SciPy to estimate maximum areas on 300
  seeded convex integer polygons. It samples orientations and uses numerical
  tolerances. [Convex reference procedure and results](https://github.com/DanielJG123/exact-max-rectangle/blob/main/tests/corpus/convex_reference/README.md)
- **Historical `v0.1.0` performance** was measured in a Release (`-O3`) build on a
  4-vCPU `ubuntu-24.04` runner. [Benchmark methods and results](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/09_speed_profile.md)
  - Small fixtures (`n = 4–6`): ~0.02–0.09 s (1 thread) / ~0.02–0.05 s (4 threads).
  - Non-convex `star` / `spiky` / `mild` polygons (pruned solver): ~0.4–0.9 s at `n = 8`,
    ~2.3–5.9 s at `n = 16`, and ~35–42 s (1t) / ~15–20 s (4t) at `n = 32`.
  - Convex polygons (pruned solver): ~1.1 s at `n = 16`, ~4.6 s (1t) / ~2.5 s (4t) at
    `n = 32`, ~19.5 s (1t) / ~13.9 s (4t) at `n = 64`, and ~128 s (1t) / ~114 s (4t) at
    `n = 128`.

**Benchmark gallery.** Gallery ZIPs on [GitHub Releases](https://github.com/DanielJG123/exact-max-rectangle/releases)
show the realistic polygons and their tied optima. [Build or regenerate a gallery](https://github.com/DanielJG123/exact-max-rectangle/blob/main/tests/corpus/README.md#visual-gallery).

See [`CONTRIBUTING.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/CONTRIBUTING.md)
to build and run the test suite, reproduce benchmarks and reference comparisons, or run
the CI and release workflows.

## Documentation map

| Document | Contents |
| --- | --- |
| [`examples/python/`](https://github.com/DanielJG123/exact-max-rectangle/tree/main/examples/python) | Standalone Python scripts: basics, exact numbers, Matplotlib plots, random-polygon demo & interactive explorer, Shapely, GeoPandas/GeoJSON, NumPy |
| [`examples/largest_rectangle/README.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/examples/largest_rectangle/README.md) | Standalone C++17 CMake consumer example with collinear/rejection demos and optional plot |
| [`docs/algorithm-and-implementation.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/docs/algorithm-and-implementation.md) | Paper-to-code mapping (Types A–F and supporting layers), coverage limits, and deviations from Choi, Lee and Ahn (2021) |
| [`spec/09_speed_profile.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/09_speed_profile.md) | Archived Release benchmark results, scaling exponents, per-type breakdowns, and thread scaling |
| [`docs/profiling-workflow.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/docs/profiling-workflow.md) | Reproducible profiling workflow, realistic corpus, and `tools/profile_runner.py` |
| [`spec/README.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/spec/README.md) | Full design specification, assumptions, gaps, and archived profiling evidence (`spec/profile/`) |
| [`CONTRIBUTING.md`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/CONTRIBUTING.md) | Building and running CTest, CI, releasing, ProjectMIR/convex-reference checks, and benchmarking |

## Related repositories

| Repository | Role | Language | License |
| --- | --- | --- | --- |
| [`exact-max-rectangle`](https://github.com/DanielJG123/exact-max-rectangle) *(this repo)* | Exact maximum-area inscribed rectangle in a simple polygon (pruned & multi-threaded solver, exact algebraic outputs, PyPI wheels and CMake package) | Python & header-only C++17 | MIT *(links FLINT/MPFR/GMP, LGPL-3.0)* |
| [`pedestrian-ray-shooting`](https://github.com/DanielJG123/pedestrian-ray-shooting) | Standalone exact O(log n) ray shooting (Hershberger–Suri Steiner triangulation), segment containment, O(n) vertex visibility polygons, and algebraic-field ray shooting used underneath this solver | Header-only C++17 | MIT *(links GMP, LGPL-3.0 / GPL-2.0)* |
| [`ProjectMIR`](https://github.com/DanielJG123/ProjectMIR) | Earlier exact implementation of Choi, Lee and Ahn's algorithm with an interactive rotating-staircase HTML viewer, contact inspection, and built-in visualizers (source build, small inputs) | Python & C++17 | GPL-3.0 |

## Citing

If you use this library, please cite the paper whose algorithm it implements (above);
[`CITATION.cff`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/CITATION.cff)
gives both the paper and this software.

## License

MIT; see [`LICENSE`](https://github.com/DanielJG123/exact-max-rectangle/blob/main/LICENSE).
Ray shooting comes from
[pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) (MIT).
The arithmetic links against [FLINT](https://flintlib.org) (LGPL-3.0) and GMP (LGPL-3.0
or GPL-2.0).
