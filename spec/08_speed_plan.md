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
