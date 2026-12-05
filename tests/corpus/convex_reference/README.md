# Convex numerical reference

An independent check of the largest-rectangle answer on convex polygons, made without
Choi, Lee and Ahn's algorithm (see `tools/convex_reference.py` and the
[`CONTRIBUTING.md`](../../../CONTRIBUTING.md#a-numerical-reference-for-convex-polygons)
section "A numerical reference for convex polygons").

| File | What it is |
| --- | --- |
| `rings.txt` | 300 random convex polygons with integer coordinates (6 or more vertices, no three collinear), from `python tools/convex_reference.py generate` (seed 1, range 20, 14 points). POLYGON/RING lines for `choi_benchmark`. |
| `reference.csv` | Each polygon's largest-rectangle area found by numerical optimization (`python tools/convex_reference.py reference rings.txt reference.csv`). |

The reference areas are numerical estimates. The optimizer uses floating-point tolerances
for containment and samples orientations. `compare` fails if either area is missing or
invalid, or if a reference area exceeds the solver's by more than the tolerance (default
1e-6 relative). Investigate such an overage by verifying an independently constructed
feasible rectangle.

## Recorded comparison

The committed CSV was generated from all 300 rings using Python 3.12.1, NumPy 2.2.3
and SciPy 1.15.2 with 720 sampled angles and the golden-section refinement.
The solver run used the code from `82e1f85` on Windows with MinGW GCC 16.2.0 in
Release mode, pedestrian-ray-shooting v0.2.1, and the pruned solver on one thread.

All 300 cases had finite positive areas from both methods. The largest relative difference
(reference minus solver, divided by solver) was `2.012e-14`. The largest absolute relative
difference was `1.663e-13`. No reference area exceeded the solver area by the default
relative tolerance of `1e-6`.
