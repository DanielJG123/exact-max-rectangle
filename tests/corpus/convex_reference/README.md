# Convex numerical reference

An independent check of the largest-rectangle answer on convex polygons, made without
Choi, Lee and Ahn's algorithm (see `tools/convex_reference.py` and the README section
"A numerical reference for convex polygons").

| File | What it is |
| --- | --- |
| `rings.txt` | 300 random convex polygons with integer coordinates (6 or more vertices, no three collinear), from `python tools/convex_reference.py generate` (seed 1, range 20, 14 points). POLYGON/RING lines for `choi_benchmark`. |
| `reference.csv` | Each polygon's largest-rectangle area found by numerical optimization (`python tools/convex_reference.py reference rings.txt reference.csv`). |

The reference areas are floating-point lower bounds on the optimum, to the optimizer's
tolerance. `compare` fails if a reference area exceeds the solver's by more than the
tolerance (default 1e-6 relative), which would mean the solver missed a larger rectangle.
