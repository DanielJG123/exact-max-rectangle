# Largest rectangle example

A runnable example (issue #79) that solves a polygon with `choi::largest_rectangle` and
prints the result, built as a standalone CMake consumer of an installed `choi_exact`
package - the same shape as `tests/package_consumer`.

It runs three supported fixtures:

1. a known case, the 4x3 rectangle, whose largest rectangle is the polygon itself (area
   exactly 12),
2. an L-shaped concave floor plan with no three collinear vertices, and
3. a concave polygon with three non-consecutive collinear vertices (supported directly).

It also demonstrates how rejected input (a self-intersecting bowtie and a 180-degree
straight angle) and a missing result are handled, and writes the L-shaped floor plan and
its rectangle to `largest_rectangle_plot.txt` for the optional plot.

## Build and run against a local install

Install the library and its ray-shooting dependency, then build this directory with
`CMAKE_PREFIX_PATH` pointing at both prefixes. The library needs FLINT 3 (for
`flint/qqbar.h`) and MPFR; GMP and GMPXX come through pedestrian-ray-shooting. On
MSYS2 the development packages are under `mingw64/`; on Debian or Ubuntu install
`libgmp-dev libmpfr-dev libflint-dev`.

```sh
# 1. pedestrian-ray-shooting v0.2.1 or a later 0.2.x: choi_exact's config requires at
#    least 0.2.1 and rejects an existing 0.2.0 install at configure time
git clone --branch v0.2.1 --depth 1 https://github.com/DanielJG123/pedestrian-ray-shooting.git \
  "/path/to/pedestrian-ray-shooting"
cmake -S "/path/to/pedestrian-ray-shooting" -B /tmp/prs-build -G Ninja \
  -DPRS_BUILD_TESTS=OFF -DPRS_BUILD_TOOLS=OFF
cmake --install /tmp/prs-build --prefix /tmp/prs-install

# 2. the library itself (tests not needed here); the prefix path reuses step 1's
# pedestrian-ray-shooting install when the two checkouts are not sibling directories
cmake -S "/path/to/exact-max-rectangle" -B /tmp/choi-build -G Ninja \
  -DCHOI_BUILD_TESTS=OFF -DCMAKE_PREFIX_PATH="/tmp/prs-install"
cmake --install /tmp/choi-build --prefix /tmp/choi-install

# 3. this example
cmake -S . -B build -G Ninja \
  -DCMAKE_PREFIX_PATH="/tmp/choi-install;/tmp/prs-install"
cmake --build build
./build/largest_rectangle

# The example doubles as a self-check (ctest entry included):
ctest --test-dir build --output-on-failure
```

## Expected output

The program exits 0 only when all three supported examples succeed (the exact-area check
included, and the plot file written cleanly) and both rejection demos are rejected as
expected. A working setup prints:

```
1) a known case: the largest rectangle in a 4x3 rectangle is the polygon itself
== 4x3 rectangle (exact area 12) ==
type  F
area  12  (exactly 12)
corner 0  (0, 0)
corner 1  (4, 0)
corner 2  (4, 3)
corner 3  (0, 3)
exact check: the area equals 12
2) a small concave floor plan, no three collinear vertices
== L-shaped floor plan ==
type  D
area  10
corner 0  (0, 0)
corner 1  (2, 0)
corner 2  (2, 5)
corner 3  (0, 5)
wrote largest_rectangle_plot.txt for plot.py
3) a concave polygon with three non-consecutive collinear vertices (supported directly)
== collinear triple (accepted) ==
type  D
area  12  (exactly 12)
corner 0  (0, 0)
corner 1  (2, 0)
corner 2  (2, 6)
corner 3  (0, 6)
4) rejected input: a degenerate self-intersecting ring (zero area)
== bowtie (rejected) ==
rejected as expected: prs: polygon has zero area
5) rejected input: three consecutive collinear vertices (180-degree straight angle)
== straight angle (rejected) ==
rejected as expected: prs: degenerate input: vertex 1 is collinear with its neighbours
```

A failure prints `unexpected ...` and exits nonzero: for example a solver exception on a
supported polygon, a missing result, or a plot file that cannot be written. The rejection
messages are informative, not machine-parsed: edit the rings to see the checks in action.

## Exact values and what is printed

The solver's results are exact. The area is a real algebraic number (`choi::RealRoot`) and
the corners are exact coordinates; the program compares the known case against
exactly 12 and prints that check. The numbers printed as `area 12` or `corner 0 (0, 0)`
are the double approximations (`approx()`, and `mpq_class::get_d()` for polygon vertices)
used for display only - they are not how the library represents or compares values.

## Rejected input and missing results

- Rejected input is reported by exceptions: `prs::InputError` (an invalid ring, for
  example zero-area or self-intersecting) and `prs::DegenerateInput` (three consecutive
  collinear vertices / 180-degree straight angle) from the polygon constructor. Strip
  180-degree vertices with `choi::without_straight_angles(ring)`. Non-consecutive collinear
  vertices are accepted directly by the public solvers (`choi::require_general_position`
  remains available for callers who want an explicit `choi::GeneralPositionError` check).
- `choi::largest_rectangle` returns `std::optional<choi::Rectangle>`: `nullopt` means the
  polygon contains none of the solver's rectangle types. On the supported examples the
  example reports that as an unexpected failure and exits nonzero.

## Optional plot

`plot.py` overlays the polygon and the rectangle from `largest_rectangle_plot.txt` with
equal axes and saves `largest_rectangle.png`. It needs matplotlib, which is not a build
dependency:

```sh
pip install matplotlib
python plot.py [data-file] [output.png]
```

The data file holds the double approximations the example prints, so the figure is for
display, not for checking.