# 7. Brute-force references for types C, D and E

Journal Sections 5 and 6, Fig. 1 and 2 (arXiv Sections 5 and 6, Fig. 6 to 8). This file
holds our readings. Points that belong in spec/03 are listed at the end.

## 7.1 The reference

`tests/pattern_reference.hpp`, tested by `tests/test_pattern_reference.cpp`. Like
`b_reference.hpp`, it uses no staircase, event map or queue. It is written once for every
contact pattern, not once per type.

**Patterns.**
- A pattern says which sides carry an sc and which corners carry a cc.
- The canonical subtypes follow the definitions of Section 2.2, drawn with the
  definition's sc on the top side:

| Subtype | Definition (Section 2.2) | Canonical pattern |
|---|---|---|
| C1 | ccs on opposite corners c, c'; an sc on a side e at c | sc T; cc TR, BL |
| C2 | C1 and an sc on the side at c' adjacent to e | sc T, L; cc TR, BL |
| C3 | C1 and an sc on the side opposite to e | sc T, B; cc TR, BL |
| D1 | an sc on a side e, a cc on each end of e, and another cc | sc T; cc TL, TR, BL |
| D2 | an sc on e, a cc on each end of e, an sc on the side opposite to e | sc T, B; cc TL, TR |
| E1 | an sc on a side e, a cc on each end of the opposite side e' | sc T; cc BL, BR |
| E2 | E1 and another sc on a side other than e and e' | sc T, L; cc BL, BR |
| E3 | E1 and another cc on an end of e | sc T; cc TL, BL, BR |
| B1 to B3 | (cross-check with b_reference.hpp) | sc T, R, B, L / sc T, R, B; cc BL / sc T, R; cc BL |

- **Placements.** A placement is an image of the pattern under one of the eight
  symmetries of the square (four turns, with and without a mirror) that has an sc on
  the top side. That sc is u.

**The rectangle.**
- **Unknowns.** In the axes C_theta (chart q, t = tan(theta - q pi/2)) the unknowns are
  the sides T, R, B and L. Each contact is a linear equation in them, with coefficients
  polynomial in t:
  - sc vertex w on the top side: T = w_y (likewise for the other sides);
  - cc at corner (X, Y) on the edge E1 E2: dY X - dX Y = E1x dY - E1y dX.
- **Four contacts.** The sides follow by Cramer's rule, as quotients of polynomial
  determinants.
- **Three contacts** (C1 and E1; B3 in the cross-check). Gamma_theta(Z) is the largest
  axis-aligned rectangle satisfying Z (Section 2.3). Along the free direction the area
  is a quadratic. Its largest value is at the vertex of the quadratic (the paper's
  midpoint rule for B3 and C1), or at a cc on an end vertex of its edge.
  - The reference takes the vertex and each "cc on an end vertex" as separate shapes.
  - So the largest area is the largest over the shapes. A local maximum of one shape
    need not be an LMR.
  - Where the quadratic is convex, its vertex is a minimum. That shape is then still a
    valid rectangle, never the largest.

**Feasibility and maxima.**
- Feasibility is computed as in `b_reference.hpp`:
  - the roots of every polynomial at which it can change: a vertex on the line of a
    side, a corner on the line of an edge, a corner at an end of its edge, a degenerate
    side;
  - one rational sample per gap.
- **Sides and area in lowest terms.** They are reduced by the polynomial gcd
  (`reduce`). Cramer's quotients often share a factor. Where both vanish, the 0/0 is
  removable, not a degenerate rectangle. Unreduced, the area had no value at an interval
  end that was the maximum, and that maximum was lost (polygon 0, u 6, E1, chart 3,
  t ~ 0.3732). This is the same issue as spec/06 F10 and the families' `reduced`
  (spec/03 3.14).
- **Local maxima:** critical points and the ends of feasible intervals, joined across
  charts. A run reaching t = infinity in chart q ends at t = 0 of chart q + 1. That
  chart's rectangle is computed when needed, even if the prunes below skipped it. Ends
  where the area is 0 (no rectangle) are not reported.

**Pruning, in order.** Each prune is sound: it cannot drop a reported local maximum.
1. **Enumeration (visibility).**
   - *Rule:* sc vertices are reflex, visible from u and from each other. Each cc's edge
     has a part seen from every sc vertex.
   - *Why it is sound:* suppose Z is feasible on an open interval of orientations. At
     all but finitely many of them, no other vertex of P lies on the rectangle's
     boundary. There, the segment from an sc to another contact lies in the rectangle
     and meets no vertex or edge of P except at its ends. So the contacts see each
     other. Only local maxima of such intervals are reported.
2. **Pair and local conditions** (`pairs_possible`), checked before the rectangle is
   solved. They are necessary conditions that involve u and one or two other contacts:
   - an sc on L, R or B is below u, and on L left of u, on R right of u;
   - two scs on L, R or B are in the order of their sides;
   - a TL or TR cc: the line y = u_y meets its closed edge, on the correct side of u;
   - a BL or BR cc: its edge has an end below u and an end on the correct side of u;
   - at an sc, neither edge points into the rectangle's open half-plane;
   - at a cc inside its edge, the rectangle is on the edge's interior side. For example,
     TL needs the edge's dx <= 0 and dy <= 0.

   Each condition is decided by the signs of vertex-pair coordinate differences, or of
   one quadratic per edge. One table per (u, chart) holds the gaps of all these roots.
   Each condition is a bitset over those gaps, and a chart is ruled out when the AND of
   its DS's bitsets is empty.
   - *Why it is sound:* each condition is constant on the table's gaps. If Z is feasible
     on an interval, all its conditions hold on a whole gap.
3. **Contact conditions one at a time,** then jointly:
   - part 0: positive width and height;
   - each cc on its closed edge;
   - each sc strictly inside its side.

   Each part is decided by its own polynomials and the sides' denominators. Root
   isolations are cached per chart.
   - *Why it is sound:* a part is constant between its own roots, by the same argument
     as in step 2.
4. **Full stage.** Vertex breakpoints are taken only for vertices visible from u (with
   u's neighbours and Z's contacts), and corner-on-edge breakpoints only for edges seen
   from u.
   - *Why it is sound:* where feasibility changes between a feasible gap and an
     infeasible one, the limiting rectangle is in P with u on its top side. The segment
     from u to the touching vertex, or to the corner on the touched edge, lies in the
     rectangle and meets nothing else (by A2 for the top side's line). So that point is
     visible from u. Breakpoints between two feasible gaps, or two infeasible ones, only
     split runs, and runs are joined again.

## 7.2 Placements that occur

Placements with u on top that have a feasible rectangle on the three test polygons:

| Subtype | Placements with a feasible rectangle / all | (u, placement) pairs with one |
|---|---|---|
| C1 | 2 / 2 | 15 |
| C2 | 2 / 2 | 2 |
| C3 | 2 / 2 | 8 |
| D1 | 2 / 2 | 13 |
| D2 | 2 / 2 | 2 |
| E1 | 1 / 1 | 8 |
| E2 | 4 / 4 | 24 |
| E3 | 2 / 2 | 13 |

- **D2 needed a polygon of its own.** No D2 rectangle occurs on the first two polygons.
  Polygon 2 (`d2_polygon`, 10 vertices) is a trapezoid narrowing upward, with a notch
  pointing down from the top (reflex tip 7) and one pointing up from the bottom (reflex
  tip 2). The rectangle between the two tips has its top corners on the slanted walls
  (edges 4 and 9) and its bottom corners clear of them. Its coordinates are perturbed so
  that no three vertices are collinear. Its D2 rectangle occurs in both placements, with
  u = 7 and with u = 2 on top. These are the same rectangle a half turn apart: one
  distinct rectangle.
- **Production placements:** production C matched under C1, C2 and C3 on P, and under
  C1 and C3 on its mirror image (the mirror placements). D matched D1 and D2. E matched
  E1, E2 and E3.
- **Not done:** this file does not compare the occurring placements with the paper's
  figures.

## 7.3 Evidence

**`test_pattern_reference`.** Default run: notched(1, 500) with 16 vertices,
star(10, 501, 0.4), and `d2_polygon` (10 vertices).
- 0 failures, 1,129,183 checks, 125,310 DSs, 311 local maxima, 101 s.
- Polygon 0 alone: 76 s, 183 local maxima. Polygon 2 alone: 9 s, 82 local maxima.
- Checks:
  - feasibility at rational samples agrees with an independent test (contacts restated
    exactly, sides by ray shooting in world coordinates);
  - feasible samples' areas equal the world rectangle's and never beat the DS's best
    maximum;
  - maxima have feasible orientations next to them;
  - invariance under a quarter turn and under the mirror;
  - B1 to B3 agree with `b_reference.hpp`.
- Charts that the pair conditions rule out are still sampled at every eighth DS, as an
  audit of the prune.

**Fixes found on the way:**
- **The E2 "feasibility differs" failures** (polygon 0, u 2, t = 35901/8973) were in
  the test, not the reference:
  - `Rational(k * k, 9)` is not reduced by gmpxx, and GMP comparisons need canonical
    operands. For k a multiple of 3, the independent test's exact "vertex on its side"
    comparisons failed.
  - The rectangle there is in P, with all its contacts.
  - Regression `regression_e2`: every sample is canonical, and both tests accept the
    rectangle.
- **A lost E1 maximum:** a removable 0/0 at an interval end. Fixed by the gcd reduction
  (7.1).

**Timings** (one polygon at a time; another session was running on the machine):

| Run | Before | After |
|---|---|---|
| Polygon 0, all checks | not finished after 8 min (earlier draft run: 74 min) | 76 s |
| Default, 2 polygons | over 20 min, unfinished | 89 s |
| Default, 3 polygons (with `d2_polygon`) | (not run before) | 101 s |

The profile led the changes. Before them, for D1 at u 2 alone:
- the test's own sampling took 184 s (it re-solved the rectangle for each sample);
- the contact stage took 94 s (417,000 isolations);
- only 35 of 26,880 charts got past it.

After them, on polygon 0:
- 380,992 (DS, chart) pairs are ruled out by 241 cached pair polynomials;
- 1,311 charts reach the full stage.

**Planted bugs** (`CHOI_PREF_PLANT`), each caught on polygon 0:

| Planted bug | Caught by |
|---|---|
| 1. no corner-on-edge breakpoints | maxima not next to feasible orientations |
| 2. a wrong local condition at TL | a feasible sample beats every maximum (D1); the mirror check |
| 3. no gcd reduction | a feasible sample beats every maximum (E1); in `test_cde_vs_reference`, a production interval end not in the reference |
| 4. full stage only for Z's own vertices | the B cross-check against `b_reference.hpp` |

**Production against the reference (`test_cde_vs_reference`).**
- *Method:* rectangles are compared by an exact contact signature computed in Q(t*):
  vertices on sides, corners at vertices, corners inside edges. With it go t (the
  orientation modulo a quarter turn) and the exact area.
- *Production side:* `TypeC`, `TypeD` and `TypeE` for every reflex u with a nonempty
  interval, and `TypeC` on the mirror image.
- *Results, default 3 polygons (2026-11-28, after reviews 2 to 5; spec/03 3.31):*
  - 134 reference maxima, 130 production rectangles, all 130 matched with equal areas;
  - reference hand-over ends: 4 (reference interval ends with an extra contact; this is
    a contact heuristic, and the other type is not run to confirm it);
  - production ends not in the reference: 0;
  - real misses: 0;
  - 18 s.
- *Matched by production family:* C1 6, C3 4, D1 21, D2 1, E1 47, E2 10, E3 30,
  mirror C1 10, mirror C3 1. The D2 match is `d2_polygon`'s rectangle. (The earlier
  snapshot, 134 of 134, predates the one-sided end checks of issue #9.)
- Production interval ends must also be reference maxima (planted bug 3 is caught this
  way).

**The B3 witness of spec/03 3.18** (`check_e2_witness`): star(12, 201, 0.05), E2 with
top 3, right 0, BL on edge 9, BR on edge 10.
- The reference finds it feasible in chart 0 on the open interval t in (0.60661,
  1.18600), and on no other chart.
- Its only local maximum is that interval's end, at t ~ 1.18600, area 0.462961. This
  agrees with TypeE's largest rectangle at t ~ 1.18599542566582.
- Both feasibility tests agree on 81 grid points from t = 0.70 to 1.50.
- At t = 0.784204768064571 both accept, and the E2 area is 0.276649657834556. The B3
  endpoint's area is 0.276649657834557; the difference is consistent with rounding t to
  a rational.
- So the E2 family is feasible from the witness angle onward, and the B3 end there is
  the E2 rectangle.

## 7.4 For spec/03

- **3.12 and 3.13** ("awaiting a reference"): on the three reference polygons,
  production C, D and E find every reference local maximum, and report nothing else. This
  includes the C mirror pass and one D2 rectangle (on `d2_polygon`).
- **3.18:** the hand-over reading of the B3 witness is confirmed by the reference (7.3).
- **The same latent issue as 7.3's E2 failures, now fixed:** the sample orientations of
  `tests/test_b_reference.cpp` (`k * k / 16`, twice) and `tests/test_type_f.cpp`
  (`k * k / 9`) were built as `Rational(a, b)` without `canonicalize()`.
  - Both now use a canonical `sample_t(k)`, with a regression check that every sample is
    canonical. With `canonicalize()` removed, the check fails in both tests.
  - Neither test had failed because of it.
  - After the fix, `test_b_reference` (default): 754,491 checks, 0 failures, 143 s.
    `test_type_f 7 3`: 0 failures, the same results as before, 56 s.
- **Coverage:** three polygons, of 16, 10 and 10 vertices. Every subtype occurs. D2 occurs
  only once, as one distinct rectangle. More polygon shapes would strengthen the
  comparison.
