# Collinear input: audit of the silent reliance on general position (issue #3, step 2)

For each type's families, the conditions and rectangle formulas are listed, together with
their degenerate forms under collinearity (and parallel edges, which general position allows).
Each form is one of:
- **Isolated:** degenerate at finitely many orientations only. Covered by the coincidence-angle
  step.
- **Persistent:** degenerate for every orientation, because the vertices involved are collinear
  or the edges parallel. It needs a decision here.
- **Excluded:** cannot occur.

Status column:
- *reasoned*: argued below;
- *tested*: an adversarial polygon exercises it;
- *open*: not yet decided.

## The staircase layer (`maintained_staircase.hpp`): found and fixed

Root cause of lattice 26 (D's rectangle outside P) and of lattice 38 (the missed 8-rectangle). Neither was a defect of a type.

- **What happened.** In a polygon with collinear vertices, the maintained staircase went wrong at coincident events, with no check failing. The events were a ray event and a left-foot event at one angle (top 10), or a ray through two collinear vertices (top 2, where u, v3 and v7 lie on x = 0). One step lost its oblique edge.
- **Why.** The handlers' local rules assume that coincident events are independent, as they are in general position (3.6). Collinear vertices make them interact.
- **The fix.**
  - If P has three collinear vertices, the staircase is rebuilt from scratch after the last candidate at an orientation that had two or more candidates.
  - A ray event whose ray from u holds another vertex triggers the same rebuild.
  - The rebuild is exact: an infinitesimal after a rational angle, or a rational sample inside the following gap for an irrational one.
  - It costs O(n log n) per such orientation, and is never taken in general position. `Stats::rebuilt` is required to be 0 by the staircase tests.
- **The check.** `experiment_collinear` compares every maintained staircase with the one built exactly in every gap between its events, for every reflex u.
- **Effect.** All 42 polygons of the collinear corpus agree with the perturbation limit (before: 40). That includes lattice 38, which no longer needs a separate fixed-orientation pass.

**Consequence for the plan.** The isolated degenerate states that the fixed-orientation pass was meant to catch were, in the cases seen, wrong staircases after coincident events. With the staircases exact in every gap, the families see the right state on each side of every event, as in general position. What remains unproved:
- **Families valid only at an event angle.** No case is known since the fix. Singletons in general position need their own families (3.32).
- **The types' persistent degenerate forms** (below).

## E (`type_cd.hpp`, TypeE)

The rectangle: top side through u; bottom-left corner on edge el (a low oblique step); bottom-right corner on edge er (a right oblique step); bottom height B.

| Family | Formula or condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|---|
| E1 (51, 0, el, er) | B = (k T - c0) / (2k), with k = slope(er) - slope(el), slopes dX/dY | el parallel to er gives k = 0 identically: the rectangle is undefined at every theta | Persistent (parallel edges, also in general position) | With parallel edges the width does not depend on B and the area is linear in B, so its maximum is at a limit of the steps: a corner at a step's lower vertex. That is family (51, 1) or (51, 2), or an interval end. The E1 family is correctly empty. | reasoned; general-position tests have parallel edges |
| E1 | el and er collinear (different edges on one line) | Width 0 at every height | Persistent | Area 0; never a candidate | reasoned |
| E2 (52, 0, p, el, er) | B = y on el at X(p), p = L.a, excluded if el is incident to p | p on el's line, el not incident to p: the corner is at p for every theta | Persistent | The rectangle is the corner-at-vertex family with w = p; a low_ok condition is identically 0, which counts as holding | open (does the step's oblique run really reach p? needs a test) |
| E3 (53, ...) | B = y on el at x on le of Y(u) | le parallel to el, or collinear with it | Persistent | open | open |
| low_ok, right_ok | Corner within the step's limits: inequalities ge(cx, up_x), ge(y, lo_y) | Identically 0 when the corner is the limit point for every theta | Persistent | Counts as holding (closed contact); E does not check containment, so candidate validation (step 1) guards it | reasoned |

## C (`type_cd.hpp`, TypeC)

C checks containment exactly at every candidate (`contained`, `feasible_inside`). A degenerate condition there can only miss a rectangle, never report one outside P.

| Family | Formula or condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|---|
| C1 midpoint | corner = mid(x on ep at T, R), mid(T, y on ep at R) | ep through u's line | Isolated | coincidence step | reasoned |
| C2 (up, ep) | corner = (X(up), y on ep at X(up)), excluded if ep is incident to up | up on ep's line, not incident | Persistent | The corner is at up: a duplicate of C1 with the corner on vertex up | reasoned |
| C3 (lo, ep) | corner = (x on ep at Y(lo), Y(lo)), excluded if ep is prev(lo) | lo on ep's line, not incident | Persistent | The corner is at lo: a duplicate of the corner-on-vertex family | reasoned |

## B1 (`type_b.hpp`, TypeB1)

Z = {u, p, q, v}: four vertex contacts (tips), with Gamma = [p_x, v_x] x [q_y, u_y]. Feasibility comes from the staircase structure: (p, q) is a type (A) step, v = f(q), and the bottom-right corner is not cut.

| Condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| The rectangle and the alignment conditions use vertex coordinates only | Two contacts at one height or x happen only when their line is parallel to an axis | Isolated (the line's direction) | coincidence step | reasoned |
| The corner cut by the oblique edge of the step at q's height | That edge's line through q or v | Persistent if collinear | The corner on the edge's line exactly: a closed contact, which counts as holding; candidate validation guards it | open (test) |

## D (`type_cd.hpp`, TypeD)

The rectangle: left side through eta-bar(u), right side through lambda-bar(u), bottom from a corner on the first or last step's oblique edge (D1), or from the first tip or the right staircase's last-step end (D2). The conditions cover only the first step of S_theta(u) and the last step of S_{theta+pi/2}(u). That the rest of the bottom side is clear follows from the staircases' structure in general position. D does not check containment.

| Condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| left_ok, right_ok: height above the step's end; the corner on the right side of the step's oblique edge | ? | ? | **Lattice 26:** D reported a rectangle outside P (area 18.6) at an orientation that is not axis-parallel, so not at the collinear line's angle. Root cause being traced; candidate validation rejects it meanwhile. | open |

## Still to audit
- B2, B3, F, A.
- The event map's C and L lists: entries whose polynomials are identically zero.
- The staircase invariants: two extremal vertices at one height persistently (a horizontal collinear line through extremal vertices); a step with two oblique segments on two collinear edges.
