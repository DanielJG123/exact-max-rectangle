# Certified raster bound: dry run for issue #186

A standalone prototype. It makes no change to the solver. It computes a certified upper bound on the area of any rectangle in P, over intervals of orientations. It then lists the reflex vertices and edges of P that no rectangle with area at least a lower bound LB can touch, and weights them by measured task time. That weighted time is the share of A–E tasks and Type F sets that a real version could skip. The method and results are in the #186 comment "Dry run: a certified bound keeps the ceiling".

| file | what it does |
|---|---|
| `cert.cpp` | The bound. Input: `n x y ...` then `K N T` (T <= 0: use its own LB). Output: `LB`, one `K k UB` line per interval, then `V` (reflex vertex) and `E` (edge) lines, each with the number of intervals in which it is reached. |
| `cert.py` | Weights the coverage with the task times in `data/`: `python cert.py <case> ...`. `K` and `GRID` can be set in the environment. |
| `check.py` | Soundness check with T = A*: the optimum's interval, vertices and edges must all be kept. `python check.py <repo> <count>` runs the six cases plus `count` random stars and staircases, solved with `build/choi_benchmark.exe`. |
| `timeit.py` | Time of `cert.exe` at four settings of K and N. |
| `taskt.patch` | The patch, on 35420e0, that printed the task times in `data/*.err`. It writes `TASKT pass u kind seconds`, where `u` is already P's vertex on the mirror pass; `VTX` lines; and `FT` lines (F sets). Collect with `CHOI_TASKT=1 choi_benchmark --stats <case>.txt 1 1 > <case>.out 2> <case>.err`. |
| `own.patch` | A temporary check in `largest_all`, not for merging. With `CHOI_OWN=1` it turns off the running floor and prints, for every A–E maximum, whether the task's vertex u lies on its boundary (`OWN type pass u on/OFF distance`). |
| `data/` | The six cases: rings (`.txt`), solver output (`.out`) and task times (`.err`), local, pruned mode, 1 thread, at 35420e0. |

Build: `g++ -O2 -std=c++17 -o cert.exe cert.cpp`.

## Results

K = 450, N = 400. Share of total run time skippable:

| case | share |
|---|---|
| R11-office-long-facade36 | 55.0% |
| R11-office-bays28-near | 48.0% |
| R11-traced-outline48 | 49.1% |
| R11-traced-outline60 | 46.1% |
| g2-mild-n32-s0 | 7.4% |
| g2-mild-n64-s0 | 18.8% |

The bound took 0.5–0.8 s per case. `check.py` passed on 51 polygons.

## In the solver (experiment)

`include/choi/raster_bound.hpp` is the same bound, coarse to fine: 90 intervals on a 200-cell grid, then 5 sub-intervals on a 400-cell grid inside each coarse interval that is still live. With `CHOI_RASTER_SKIP=1`, `largest_all` skips the A–E tasks of unreached reflex vertices and the F sets with an unreached edge. It does not run the bound for polygons with fewer than 4 reflex vertices. The header explains why the 1e-9 · R_max padding covers the double rounding. That argument needs coordinates centred exactly before rounding, which `largest_all` does.

## Open

- The rounding argument is written out, but it is not a formal proof, and it assumes `cos` and `sin` are within 1e-12 of exact.
- LB is the area of an inner-raster rectangle, computed in doubles. It is used only as the skip threshold, scaled by 1 − 1e-6, and never as the solver's floor.
- The cut-off of 4 reflex vertices is a guess. On the 59-polygon realistic corpus (`spec/profile/runs/16c15cd/realistic-all-run50895414559/inputs/rings.txt`, local, 1 thread), every answer was the same and the total fell from 71.6 s to 48.9 s (−32%). The realistic plans gained 38–55%. Two polygons got slower: G2-radial8 (0.28 → 0.43 s) and S11-spiky12 (2.27 → 2.68 s). On those, most intervals stay live, so the fine pass costs more than it skips.
- Task ownership is checked empirically, not proved. With `own.patch` and no floor, every A–E maximum touched its task's vertex: 2,800 on bays28, mild-n32 and facade36, and 6,659 on the 45 random polygons of `check.py`, across B1, B2, B3, C, D and E. Type F holds by construction: `feasible_by_rays` accepts a set only when its corners lie on the set's closed edges.
