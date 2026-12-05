# Algorithm and implementation details

`exact-max-rectangle` is an independent implementation of Yujin Choi, Seungjun Lee and
Hee-Kap Ahn's algorithm for the maximum-area rectangle in a simple polygon (*Maximum-area
and maximum-perimeter rectangles in polygons*, Comput. Geom. 94:101710, 2021,
[doi:10.1016/j.comgeo.2020.101710](https://doi.org/10.1016/j.comgeo.2020.101710);
arXiv:1910.08686).

It is built as the paper describes:
- staircases maintained with the event map and event queues;
- rectangles detected at the paper's events;
- feasibility checked by ray shooting.

The design plan, paper inventory, and every reading or departure from the text live in
[`spec/`](../spec/README.md), mainly
[`spec/03_assumptions_and_gaps.md`](../spec/03_assumptions_and_gaps.md) and
[`spec/06_types_A_F.md`](../spec/06_types_A_F.md).

## Contact types (A–F)

The paper classifies a largest rectangle by its contacts with the polygon. A side contact
(sc) is a reflex vertex on a side; a corner contact (cc) is a corner on an edge. Each type
has its own procedure. `choi::largest_rectangles_by_type` (`include/choi/largest.hpp`) runs
them all and returns the largest rectangle of each type, exactly.

| Type | Paper | Where | Contacts | Tested against |
| --- | --- | --- | --- | --- |
| A | Section 3 | `type_a.hpp` | ccs on two opposite corners at convex vertices (squares) | brute force (`test_type_a`) |
| B1, B2 | Sections 4.4, 4.5 | `type_b.hpp` | B1: four scs; B2: three scs and a cc | brute-force reference `tests/b_reference.hpp` (`test_type_b1`, `_b2`) |
| B3 | Section 4.6, Lemma 14 | `type_b3.hpp`: the paper's per-pair procedure (`spec/03` 3.19), with the ends where a second vertex reaches the top or right side (3.31), and every corner end where the area falls into the feasible side (3.32); the earlier sweep is `TypeB3Sweep` in `type_b.hpp` | two scs and a cc | the same reference (`test_type_b3`): every interior maximum of the clamped area function is required; other interval ends are each verified: reported by another type, or not a local maximum (3.32) |
| C, D | Section 5 | `type_cd.hpp`, on `families.hpp` | ccs on two or three corners with one or two scs | brute-force reference `tests/pattern_reference.hpp` (`test_cde_vs_reference`, `test_pattern_reference`); exact self-check (`test_type_cd`); corpus |
| E | Section 6 | `type_cd.hpp` | an sc on one side, ccs at both ends of the opposite side | brute-force reference `tests/pattern_reference.hpp` (`test_cde_vs_reference`, `test_pattern_reference`); exact self-check (`test_type_cd`); corpus |
| F | Section 7 | `type_f.hpp` | F1: ccs on three corners; F2: on all four | brute force over every F1 and F2 determining set (`test_type_f`) |

## Layers below the types

| Layer | Where | Tested by |
| --- | --- | --- |
| Ray shooting and visibility polygons, with rational or algebraic coordinates (`FieldRayShooter`, used for the feasibility checks of types F and B3 in O(log n), `spec/06` 6.2 and `spec/03` 3.19) | [pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting) | its own suite; `test_type_f` cross-checks F's shots against an exact scan |
| Exact algebraic numbers | `algebraic.hpp` | `test_algebraic`, `test_algebraic_rays` |
| Staircase at a fixed angle (Section 4.1), O(n) traversal of the boundary of V(u) | `staircase.hpp` | `test_staircase`, `test_staircase_construction` |
| Event catalogue through the rotation (Section 4.2) | `tests/event_catalogue.hpp` | `test_event_catalogue` |
| Event map, event queue, maintained staircase (Section 4.2) | `event_map.hpp`, `maintained_staircase.hpp` | `test_maintained_staircase`, `test_coincident_events` |
| Double staircase (Section 4.3) | `double_staircase.hpp` | `test_double_staircase` |
| Shared family engine and incremental detection for B2, C, D, E (also `TypeB3Sweep`, now used only for measurements and cross-checks) | `families.hpp` | the B2, C, D and E tests compare incremental and recomputed modes exactly |

## Verification coverage and limits

- **C, D, and E reference coverage:** C, D and E are compared with a brute-force reference
  (`tests/pattern_reference.hpp`, [`spec/07_cde_reference.md`](../spec/07_cde_reference.md))
  on three polygons (`test_cde_vs_reference`): every one of the 130 production rectangles
  is a reference maximum, and of the reference's 134, the 4 not reported are interval ends
  with an extra contact, classified as hand-overs to another type by that rule, and each is
  verified: another production type reports it, or it is shown not to be a local maximum
  (`spec/03` 3.32). The coverage is small: three polygons of 16, 10 and 10 vertices, and D2
  occurs once.
- **Per-type complexity notes:** B3 and C follow the paper's per-candidate O(log n) ray
  checks (`spec/03` 3.19, 3.20). C's check at an interval end also isolates roots and scans
  the n vertices and edges, so it is linear per endpoint candidate (`spec/03` 3.31). The
  incremental detection of E still has an O(n^3 log n) upper bound per top contact, above
  the paper's (`spec/03` 3.16, 3.18). Families keyed by edge, as the paper counts them,
  were tried: exact only with extra conditions, and then slower (`spec/03` 3.36).
- **B3 midpoint shape:** No test polygon has an interior maximum of B3's midpoint shape. A
  search suggests the contact conditions exclude them, but that is not proved (`spec/03`
  3.19).
- **Input scope (`spec/03` 3.27, 3.39):** every simple polygon accepted by
  `prs::SimplePolygon` is supported directly by all public entry points in `largest.hpp`,
  including non-consecutive collinear vertices (such as rectilinear floor plans, rebates,
  setbacks, and oblique collinear walls). Three consecutive collinear vertices (a 180-degree
  straight angle) are rejected by `prs::SimplePolygon` and can be stripped with
  `choi::without_straight_angles(ring)`, which leaves the polygon and its largest rectangle
  unchanged. `GeneralPositionError` is no longer thrown by any public solver entry point in
  `largest.hpp`; `choi::collinear_triple(P)` and `choi::require_general_position(P)` remain
  available in `include/choi/general_position.hpp` for callers that want an explicit
  general-position check.
- **Output contract for ties and sliding optima (`spec/03` 3.39):** `largest_rectangles`
  and `largest_all` return distinct globally largest rectangles in canonical order, and
  `largest_rectangle` / `largest` return the first in that order. A simple polygon cannot
  have a 1D translation (sliding) continuum of globally largest rectangles; if any algebraic
  family has constant area over an orientation interval, its closed endpoint placements are
  reported.

## Deviations from the paper

Every reading is recorded with its evidence in
[`spec/03_assumptions_and_gaps.md`](../spec/03_assumptions_and_gaps.md). Three of them
change what the paper says, not only how its text is read.

**Lemma 6 is false for the first and last steps; corrected (`spec/03` 3.6).** The lemma says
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

**Coincident events (`spec/03` 3.6).** General position does not keep events apart. A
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

**Foot hinges (`spec/03` 3.5 and 3.6).** The corner of the first and last steps is built from
a foot of u's leftward or downward ray. It can hit an edge at an orientation that is a
cubic or quartic root, not a vertex alignment. The paper's event list covers it only under
"the hinge of a step hits a polygon edge". Lemma 12's queries for these steps name no
source for such events.
- *What we do:* schedule these hinge events. Each query is read as a ray shot that returns
  the edge the ray hits now, and the hinge event follows from those edges in O(1).
- *Rays from a foot:* these have no visibility polygon. They are shot with
  `pedestrian-ray-shooting` at a rational orientation, in an interval where the hit edge
  cannot change.
- *Ties:* hinge candidates are processed first at one orientation.
- *Evidence:* leaving the foot hinges out gives 12 missed staircase changes in
  `test_event_catalogue`. Querying only one of the two rays fails on comb polygons.

Other readings worth knowing, also in `spec/03` and `spec/06`:
- the O(n) staircase traversal uses the boundary of V(u), not the boundary of P (3.5);
- B1's delegation of pinwheel configurations to other top vertices and types (3.9);
- sides and areas are reduced by polynomial gcd to remove 0/0 points at axis-aligned
  optima (3.14);
- the type F readings F1 to F11 (`spec/06` 6.2).
