# ChoiExact

An exact implementation of Choi, Lee and Ahn's algorithm for the largest rectangle in a
simple polygon (*Maximum-area and maximum-perimeter rectangles in polygons*,
Comput. Geom. 94:101710, 2021; arXiv:1910.08686), built as the paper describes:
- staircases maintained with the event map and event queues;
- rectangles detected at the paper's events;
- feasibility checked by ray shooting.

Work in progress; see `spec/` for the plan, the paper inventory and the open questions.

| Layer | Status |
|---|---|
| Ray shooting and visibility polygons | [pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) |
| Exact algebraic numbers (`include/choi/algebraic.hpp`, on FLINT) | done; cross-checked against ProjectMIR |
| Staircase at a fixed angle (§4.1, `include/choi/staircase.hpp`) | done, O(n): the paper's traversal over the boundary of V(u) (proof in `spec/05_staircase_construction.md`); the O(n log n) sweep kept as `staircase_by_sweep` and checked against it, and both against the definition |
| Event catalogue through the rotation (§4.2) | done: every staircase change happens at a listed event (`tests/test_event_catalogue.cpp`) |
| Event map, event queue, maintained staircase (§4.2, `event_map.hpp`, `maintained_staircase.hpp`) | done: equal to the definition after every event (`tests/test_maintained_staircase.cpp`); readings in spec/03 §3.6 |
| Double staircase (§4.3, `double_staircase.hpp`) | done: both staircases, f(t) and the double staircase events checked against the definition (`tests/test_double_staircase.cpp`); readings in spec/03 §3.7 |
| Types B1 to B3 (§4.4 to 4.6) | next |

Dependencies: GMP, FLINT 3, a C++17 compiler, CMake. pedestrian-ray-shooting is taken
from `../pedestrian-ray-shooting` if present, otherwise fetched from GitHub.
