# 1. Scope and decisions

## What following the paper means

Implement the algorithm the way the paper describes it: maintain each reflex vertex's
double staircase with the event map and an event queue (arXiv Sections 4.2 and 4.3),
detect determining sets (DSs) only at the events the paper names (Sections 4.4 to 7), evaluate
each DS's maximal configuration (MC) and breaking configurations (BCs) from the paper's list (Fig. 10), and check
feasibility with ray-shooting queries. That excludes ProjectMIR's substitutes:

- local certification in place of the event map;
- searching every incidence per family in place of the paper's BC list;
- full-turn sweeps of every F family and every reflex pair in place of the
  triggering-event analysis;
- exact whole-polygon containment in place of ray-shooting feasibility.

Target bounds: O(n^3 log n) time and O(kn^2) space (arXiv Theorem 1, hole-free case).

## Unavoidable departures (record each; none changes the output)

| # | Paper | Implementation | Why it is unavoidable |
|---|---|---|---|
| U1 | Real RAM: area extremes, event angles and intersections in O(1) | Exact algebraic numbers (tan substitution, isolating intervals, filtered signs) | A computer does not have exact real arithmetic. Cost per operation is constant only for bounded degree, which holds here. |
| U2 | Ray-shooting structure built in O(n) (Hershberger and Suri, given a linear-time triangulation) | O(n log n) triangulation, then the same structure | Linear-time triangulation (Chazelle) is not practical to implement. Preprocessing is dominated by O(n^3 log n). |
| U3 | Visibility region V(p) in O(n) (algorithm not cited) | A known linear-time algorithm, or O(n log n) | See gap G2. O(n log n) per vertex is O(n^2 log n) total, still dominated by the O(kn^2 log n) event map. |

## Decisions taken

| ID | Decision | Reason |
|---|---|---|
| S1 | Area only. Maximum perimeter (journal 8.2) out of scope. | Same as ProjectMIR. The journal says it only swaps the objective function. |
| S2 | Simple polygons without holes. Section 8 (Chen and Wang ray shooting, Goswami et al. range counting) deferred. | The paper itself develops the hole-free case first. |
| S3 | C++17 core, pybind11 bindings, CMake. | Matches ProjectMIR, so the exact layer is reusable and the two solvers are easy to compare. |
| S4 | Three libraries built in order, each finished and tested before the next: (1) ray shooting, (2) staircases and event map, (3) the A to F generators. | Each layer can be checked against ProjectMIR independently. |
| S5 | ProjectMIR is the test oracle at every layer: its ray feet, its staircases at fixed angles, its final areas. | It is exact and already checked on the corpus, S4 and S7. |
| S6 | Also implement Theorem 2 (convex, O(n^3), types A and F only) as an early end-to-end milestone. | It needs only library 1 and type F, and Cabello et al.'s convex results give a second oracle. |

## Open decisions

| ID | Question | Options | Recommendation |
|---|---|---|---|
| D1 | Degenerate input | (a) Reject input that violates general position, and fail loudly when a coincidence the paper excludes shows up at run time. (b) Symbolic perturbation (simulation of simplicity) so every input is handled. (c) Handle collinear vertices natively, layer by layer. | **Decided: (c)** (#3, #82, #83, PR #98). The public rectangle entry points accept every simple polygon accepted by `prs::SimplePolygon`, including polygons with non-consecutive collinear vertices; three consecutive collinear vertices (a straight angle) are still rejected by the polygon class and can be removed with `without_straight_angles`. (a) was the v1 rule (spec/03 3.27) and stays available as `require_general_position`. The degeneracy audit is `spec/collinear_audit.md`, and the completeness argument and output contract are spec/03 3.39. (b) was not needed. |
| D2 | Repository | | Its own repository. |
| D3 | One repository with three CMake targets, or three repositories | | One repository with three targets: shared exact layer, one CI. |
| D4 | Copy ProjectMIR's exact layer, or depend on it | | Copy the few headers with attribution to ProjectMIR (same author, GPL-3.0), then evolve them separately. |

## Success criteria

1. Every final area matches ProjectMIR exactly on the corpus, S4, S7 and the
   mirror and rotation screens. Any disagreement is investigated: it is a bug in
   one of the two, or a gap in the paper.
2. Event counts and operation counts measured against n and k, consistent
   with O(n^3) events and O(log n) per event.
3. No step performed that the paper does not prescribe, apart from U1 to U3.
