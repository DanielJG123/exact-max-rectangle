# Python Examples (`exact-max-rectangle`)

Runnable examples showing how to use `exact-max-rectangle` directly and alongside Matplotlib, Shapely, GeoPandas/GeoJSON, and NumPy (issue #118).

## Setup

Install the optional example dependencies (`numpy`, `matplotlib`, `shapely`, `geopandas`):

```sh
pip install "exact-max-rectangle[examples]"
```

Copy or download any script below into a directory of your choice and run it
from that directory. Each script includes its own input data. From a source
checkout, run the same commands from `examples/python/`.

To install the package from source, run this from the repository root. This
requires FLINT, MPFR, GMP/GMPXX, CMake ≥ 3.18, and a C++17 compiler.

```sh
pip install ".[examples]"
```

## Examples

| Script | Topic | Run command |
| --- | --- | --- |
| [`01_basics.py`](01_basics.py) | `largest_rectangle`, `largest_rectangles` (ties), `largest_by_type`, `threads=`, exact `minimal_polynomial` / `isolating_interval` / `decimal(50)`, float vs `Fraction`/`Decimal` input semantics | `python 01_basics.py` |
| [`02_plotting.py`](02_plotting.py) | Matplotlib figures: largest rectangle with labelled corners, overlaid tied optima, `largest_by_type` subplot gallery | `python 02_plotting.py` |
| [`03_shapely.py`](03_shapely.py) | `shapely.Polygon` input (both manual ring/orientation handling and direct `__geo_interface__`), `r.to_shapely()` & `shapely.geometry.shape(r)`, `rect.within(poly)`, `MultiPolygon`, hole rejection (#87), and collinear vertices (`simplify(0)` / `remove_repeated_points`) | `python 03_shapely.py` |
| [`04_geopandas_geojson.py`](04_geopandas_geojson.py) | `GeoDataFrame` of GeoJSON floor plans, projecting from `EPSG:4326` to a metric UTM CRS before solving, adding area/type/geometry columns, and exporting GeoJSON | `python 04_geopandas_geojson.py` |
| [`05_numpy.py`](05_numpy.py) | `(n, 2)` NumPy arrays (`int32`, `int64`, `float32`, `float64`), exact comparisons with NumPy scalars, and rotated integer polygons | `python 05_numpy.py` |
| [`06_random_polygon.py`](06_random_polygon.py) | Repeatable random convex/concave polygon generator, exact solve with timing, `--save` headless plot output, and local `--interactive` Matplotlib widget explorer (#157) | `python 06_random_polygon.py --vertices 10 --shape concave --seed 42` |

## Random polygon demo and interactive explorer

[`06_random_polygon.py`](06_random_polygon.py) requires only `exact-max-rectangle` and
`matplotlib` (`python -m pip install exact-max-rectangle matplotlib`) and runs in any
clean directory without a source checkout.

```sh
# Generate a default 10-vertex concave polygon with a fresh seed (printed for replay)
python 06_random_polygon.py

# Replay a specific concave or convex polygon from its seed
python 06_random_polygon.py --vertices 10 --shape concave --seed 42
python 06_random_polygon.py --vertices 12 --shape convex --seed 17 --save preview.png

# Launch the local interactive Matplotlib widget explorer (3-20 vertices)
python 06_random_polygon.py --interactive
```

Minimum supported vertex counts are `3` for `--shape convex` and `4` for `--shape concave`
(built by inserting one inward notch into a convex `(n - 1)`-gon). In `--interactive`
mode, changing controls leaves the current plot in place until **Generate and solve** is
pressed; leaving the seed box blank generates and displays a fresh seed on each click.
Displayed rectangle corners are float64 approximations of the solver's exact algebraic result.

## Generated figures

Running `python 02_plotting.py` writes three PNGs in `figures/` under the current
working directory. Use `--output-dir` to choose another location.

- [`figures/largest_rectangle.png`](figures/largest_rectangle.png) — tilted irrational optimum inside a skewed hexagon
- [`figures/tied_optima.png`](figures/tied_optima.png) — both exact tied optima overlaid on a symmetric L-shape
- [`figures/largest_by_type.png`](figures/largest_by_type.png) — per-type gallery (`largest_by_type`) on a 10-vertex non-convex polygon

To also reproduce [`figures/scaling.png`](figures/scaling.png) using the
repository's benchmark data generator, run this command from the repository root.

```sh
python examples/python/02_plotting.py --benchmark-tool tools/benchmark.py --output-dir examples/python/figures
```

## Running the example test suite

```sh
pytest -v examples/python/test_examples.py
```

Tests whose optional dependency (`matplotlib`, `shapely`, `geopandas`, or `numpy`) is not installed are skipped automatically via `pytest.importorskip`.
