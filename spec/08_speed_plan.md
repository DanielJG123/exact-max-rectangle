# 8. Speed plan: filter, bound, then certify (draft, 2026-11-27)

The solver is exact and faithful, but slow: the 25 corpus rings take about 100 s, and
type F is about 80% of that. The cost is not the paper's bound. It is that every
decision is exact algebra. A sign test or a root isolation costs about 10 to 100 us,
against nanoseconds in floating point, and there are millions of them (F alone: 308,000
root isolations and 202,000 feasibility checks on the corpus).

**Goal.** For the largest rectangle, do almost all the work in cheap, rigorous interval
arithmetic. Use exact arithmetic only where an interval cannot decide, and for the final
answer. The output stays exact and identical. The full exact path stays as a mode, for
listing every LMR and for the tests.

## 8.1 The idea: a candidate handler with bounds

Every type ends the same way: a determining set Z, a rational area function A(t) on a
chart, a feasible interval, and its maxima. One shared handler can sit at that point for
all types.

1. **Cheap bound first.** Bound A(t) over Z's chart range with interval arithmetic: split
   [0, infinity) into a few pieces and evaluate N and D on each. This gives
   [lo(Z), hi(Z)], with no root isolation.
2. **Running best.** Keep L, the largest area of any rectangle certified feasible so far.
   Seed L early with a fast heuristic: for example, the largest rectangle at a few fixed
   orientations, or ProjectMIR's heuristics. Any certified feasible rectangle gives a
   valid lower bound.
3. **Discard.** Drop Z if hi(Z) < L. This is sound, because the bound is rigorous. Its
   true maximum cannot be the answer.
4. **Refine survivors in stages:**
   - tighter bounds (bisect the t range);
   - feasibility in floating-point intervals;
   - only for the few left, the current exact path: root isolation and feasibility in
     Q(t*).
5. **Certify the winner exactly,** as now.

This is the standard **branch and bound** pattern: best-first search with a running
incumbent, where an exact computation runs only on survivors. Interval arithmetic makes
the bounds rigorous.

What makes it effective here:
- Most DSs are small or infeasible. On polygon 0 of the C/D/E reference, 380,992 of
  about 385,000 (DS, chart) pairs are ruled out by cheap tests (spec/07).
- For the maximum we never need the losers' exact maxima. The paper lists every LMR, but
  the largest one is all we report.

## 8.2 Filtered predicates everywhere (independent of 8.1)

**The exact-computation paradigm, filtered.** Evaluate a predicate in floating-point or
interval arithmetic, with a certified error bound. Fall back to exact arithmetic only
when the interval contains 0. Well-known forms, to be checked before we cite them:
- Shewchuk's adaptive-precision predicates (1997);
- CGAL's filtered and lazy-exact kernels (interval filters by Bronnimann, Burnikel and
  Pion);
- Yap's "exact geometric computation".

For us:
- **Root isolation.** `RealRoot::real_roots` calls `qqbar_roots_fmpz_poly`, which factors
  each polynomial and builds every complex root as an exact algebraic number. We only
  need the positive real roots, as isolating intervals.
  - Use FLINT's real root isolation with arb balls instead (`arb_fmpz_poly` is already
    included).
  - Build the exact `qqbar` only when two roots must be compared and their balls
    overlap.
  - Likely the single cheapest large win, and it helps every type.
- **Signs at algebraic t** (`sign_at`, `FieldValue` signs): evaluate with arb balls at the
  root's enclosure first, and refine only if the ball contains 0.
- **Staircase and event queue:** order events by interval enclosures of their angles, and
  use exact comparison only on ties. This is harder, and touches
  `maintained_staircase.hpp`.

## 8.3 Order of work

1. **Profile** `experiment_largest` alone, per type: time in root isolation, in
   `FieldValue` signs and in feasibility. That confirms the hot spots before any change.
2. **Cheaper root isolation (8.2).** Compare the corpus output with today's: it must be
   identical.
3. **Bound and prune in F (8.1).** Its DSs are generated at events and then evaluated
   independently (`TypeF::evaluate`), so the handler fits there directly. Measure how
   many DSs reach exact evaluation.
4. **The same handler for B2 to E** through `FamilyEngine` (shared by those types), then
   B1 and A.
5. **Floating-point filters in the staircase and event queue** last, if the profile still
   points there.

**Validation at each step:**
- `experiment_largest` gives byte-identical output on the corpus;
- the type tests and the references pass in the exact mode;
- counters show how many candidates each stage removed;
- a planted bug that loosens a bound (makes it non-rigorous) must be caught by comparing
  with the exact mode.

## 8.4 Open questions

- **Bounds near degeneracies:** interval bounds on A(t) near a pole, a removable 0/0, or
  t to infinity. The gcd reduction helps; the chart's last piece needs care.
- **Seeding L:** how good a lower bound a quick heuristic gives on these polygons. A weak
  L prunes little at first, but L rises as candidates are certified, so processing
  candidates in descending order of hi helps.
- **Combinatorics:** whether the staircase and event combinatorics can be computed in
  floating point and only spot-checked. Not needed for 8.1 and 8.2.

## 8.5 Done so far (2026-11-27, branch speed-plan)

Every change keeps `largest_by_type` exact and unchanged. Pruning only runs inside
`largest(P)`. Since the merge with main (2026-11-28) it returns a `Rectangle` (exact corners), with
the type chosen by `largest_rectangle`'s rule (the first type, in the order A to F, that reaches the
largest area). Its filters keep equal areas, which that rule needs.

**Exact arithmetic (all types, commit 5e5a7e9).**
- `RealRoot::real_roots` memoizes by primitive integer polynomial and solves linear
  polynomials directly. Linear polynomials were a quarter of the 770,000 calls on the
  corpus.
- `FieldValue::polynomial` reduces once modulo the minimal polynomial.
- `TypeF` memoizes `rect(Z, q)`.

A profile with temporary timers had shown root isolation as the largest single cost (about
40 s of 120 s). `FieldValue` signs, `to_root` and root comparisons were negligible.

**Type F pruning (4dc3d0e).** `TypeF::run(stats, lower)` takes the DSs best-first by a
rational, orientation-free bound, and stops when the bound falls below the running best.
The bound is the minimum of:
- width times height from endpoint distances;
- the corner-triangle determinant (brief 3.2), at every corner triple for F2;
- the largest of four per-chart projection bounds (brief 4.2, one quarter-turn chart at a
  time).

Charts are skipped by their own bound. Candidates are skipped before the feasibility test
when their area cannot exceed the best (`FieldValue::exceeds`: arb balls first, exact only
on overlap). On the corpus, F evaluates 4,829 of 15,704 DSs.

**The area-bound handler (`area_bounds.hpp`, d3542fd and 0c55101).** This is brief 6 in
interval form.
- *What it does:* given N/D and a chart range, it returns a certified upper bound on
  |N/D| from arb balls on subdivided pieces. The tail t in [T, infinity) is mapped to
  s = T/t in (0, 1].
- *Failing open:* it returns nothing when a denominator cannot be kept away from 0, or
  when deg N > deg D on a tail.
- *Who uses it:* `largest()` publishes its running best through `area_floor()`, and
  three users read it. With no floor, which is every other caller, all three behave as
  before.
  - `FamilyEngine` (B2, the family B3 in type_b.hpp, C, D, E) skips a family at
    insertion when every chart of its remaining range is bounded below the floor. It
    tries the unreduced area first, then the reduced one, and drops maxima that cannot
    exceed the floor.
  - `TypeB3` (type_b3.hpp) skips a pair's chart when all three shape areas are below.
  - `TypeB1` skips charts and drops maxima the same way.
- *Why skipping a family is sound for the maximum:* a feasible interval cut short by the
  skip can only gain an end inside the skipped range, where its area is below the floor
  too.

**Validation.**
- `experiment_largest` with `CHOI_LARGEST_MODE=check` runs both functions. `largest()`
  equals the largest of `largest_by_type` on all 25 corpus rings, and the BEST lines are
  byte-identical to before.
- `test_area_bounds` checks random rational functions on finite ranges and tails exactly
  at samples. Halving the bound (a planted bug) gives 63,089 failures; on the corpus,
  the same plant changes one answer.
- The type tests pass: `test_type_b1`, `b2`, `b3`, `cd`, `f 7 3`.

**Times** (one run each, the machine shared with another session):
- In one process, `largest()` took 21.6 s and `largest_by_type` 52.4 s. In another,
  26.1 s and 73.3 s.
- Before these changes, the full run took 107 to 128 s.

**Mapping to `rectangle_area_pruning_design.md`.**
- *Done:* 3.2 (triangle, F) and 4.2 (per-chart projection, F). The handler implements 6,
  for every type with a rational area function. 8 is covered by the planted bounds and
  the check mode.
- *Also checked:* the shared-corner caution of 2.2 against the F bounds. Width and height
  are maximized over independent copies of the shared corner, and the determinant is
  affine in each distinct point.
- *Not yet:* the harmonic projection bound of 2.1 (it would tighten F's width-times-height
  term), 3.4, 5.2 and 5.3. Role-based geometric bounds for families would need contact
  roles in `Family`, which only the generators (type_b.hpp, type_cd.hpp) know.

**Next, by expected value:**
1. A better initial floor: run the cheap types first and F last, as now, plus a quick
   certified seed.
2. Role-based bounds for families, added to `Family` by the generators.
3. The 2.1 projection bound for F.
4. Floating-point filters in the staircase and event queue (8.2), if a profile still
   points there.

## 8.6 Second round (2026-11-28)

A per-type profile of `largest()` on the corpus, with temporary timers (cumulative):

| Part | Time |
|---|---|
| F | 7.5 s |
| B3 | 3.5 s |
| E | 3.0 s |
| C | 2.5 s |
| B2 | 1.9 s |
| D | 1.2 s |
| B1 | 0.9 s |
| event maps | 3.8 s |

**What the profile showed.**
- *B1 to E don't benefit from tighter bounds.* The same run with an impossibly high floor
  (everything prunable pruned) left B1 to E unchanged. Their remaining cost is the
  rotation and the generation of families, not the evaluation of candidates. Only F
  dropped, from 7.5 s to 3.1 s. So contact-role bounds for the families (8.5, next
  step 2) would not save time, and were not done.
- *Each family type paid for its own rotation.* A bare double-staircase rotation over all
  top vertices of P and its mirror costs about 1.8 s. B2, C, D and E each ran their own.

**What was tried and kept, or dropped.**
- **Order of types (dropped):** running the cheap types first over all top vertices, to
  raise the floor before the expensive ones, changed nothing measurable.
- **The harmonic projection bound for F (dropped):** brief 2.1 and 4.1, per chart, for
  each pair of opposite sides, at endpoint combinations. It cut F's evaluated sets from
  4,829 to 4,201, but its cost (up to 16 combinations and a square root, per chart)
  outweighed the saving: `largest()` went from 0.41 to 0.46 of `largest_by_type`'s time.
  It was removed. It could pay off on larger polygons, where an evaluation costs more.
- **A shared rotation (kept, 3cb04ea).**
  - `FamilyEngine::run_shared` runs B2, C, D and E on one rotation per top vertex (B2 and
    C on the mirror image).
  - Each keeps its own sweep state, so only the staircase and its events are shared.
  - `test_shared_families` checks that the result equals separate runs exactly, in order:
    64 top vertices and 3,549 maxima. Withholding updates from all but the first type
    fails it.
  - On the corpus, `largest()` is 0.29 of `largest_by_type`'s time in the same run, down
    from 0.36 to 0.41. All 25 answers are equal, and the BEST lines are byte-identical.

**Still open.**
- B1 and B3 (type_b3.hpp) still run their own rotations; they are not built on
  `FamilyEngine`.
- The event maps (3.8 s) are built once per polygon and its mirror image.
- Floating-point filters in the staircase (8.2) are not indicated by the profile.

## 8.7 Merge with main (2026-11-28)

- `largest()` now returns a `Rectangle` with exact corners, built with main's `corners()`. On
  equal areas it keeps the earlier type, and the filters prune only strictly smaller areas
  (`FieldValue::below`).
- (Since issue #53, `largest_rectangle(P)` forwards to the pruned `largest(P)`, and
  `largest_rectangle_full(P)` is the full-solver reference.) Before it:
  `largest_rectangle(P)` and `largest_rectangles_by_type(P)` were unchanged; they still ran the full
  solver. Switching the public `largest_rectangle` to the pruned path waits for issue #6, the
  canonical order of tied optima.
- On the 25 corpus rings: `CHOI_LARGEST_MODE=check` gives the same area, type and corners as
  `largest_rectangle` on all 25. The BEST and RECT lines are byte-identical to main's own binary.
- In the same session, main's binary took 128 s for the full run, against 51 s for the merged
  full mode (the exact-arithmetic changes) and 17.8 s for the pruned `largest()`.
