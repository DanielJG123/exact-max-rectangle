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
  - On all inputs, if two or more events change the staircase at one orientation (`applied_here_ >= 2`, spec/03 3.36), the staircase is rebuilt from scratch for the following gap.
  - If P has three collinear vertices (`collinear_input_`), the staircase is additionally rebuilt after any orientation with two or more candidates (`same_angle_ > 0`), after any ray event whose ray from u holds another vertex, or when a general-position handler check fires (`recover(e)`).
  - The rebuild is exact: an infinitesimal after a rational angle, or a rational sample inside the following gap for an irrational one.
  - It costs O(n log n) per such orientation; single non-coincident events keep the O(log n) local rules.
- **The check.** `experiment_collinear` compares every maintained staircase with the one built exactly in every gap between its events, for every reflex u.
- **Effect.** All 42 polygons of the collinear corpus agree with the perturbation limit (before: 40). That includes lattice 38, which no longer needs a separate fixed-orientation pass.

**Consequence for the plan.** The isolated degenerate states that the fixed-orientation pass was meant to catch were, in the cases seen, wrong staircases after coincident events. With the staircases exact in every gap, the families see the right state on each side of every event, as in general position. As proved in `spec/03_assumptions_and_gaps.md` (3.39, local continuity and adjacent-window recovery), every isolated globally optimal rectangle `R*` at orientation `theta*`—even one whose `theta*`-determining set is absent from both adjacent windows—is the exact limit of fixed-angle local maxima `R_+(theta)` and `R_-(theta)` on the non-event open gaps `(theta*, theta* + eps)` and `(theta* - eps, theta*)`. Closing the `TypeB3` (`end_of_I` and horizontal/vertical edge pole) and `TypeF` (collinear Case 1/2 visibility and coincident Case 2 alignment) gaps makes every adjacent-gap family recover `R*` at `theta*`.

## E (`type_cd.hpp`, TypeE)

The rectangle: top side through u; bottom-left corner on edge el (a low oblique step); bottom-right corner on edge er (a right oblique step); bottom height B.

| Family | Formula or condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|---|
| E1 (51, 0, el, er) | B = (k T - c0) / (2k), with k = slope(er) - slope(el), slopes dX/dY | el parallel to er gives k = 0 identically: the rectangle is undefined at every theta | Persistent (parallel edges, also in general position) | With parallel edges the width does not depend on B and the area is linear in B, so its maximum is at a limit of the steps: a corner at a step's lower vertex. That is family (51, 1) or (51, 2), or an interval end. The E1 family is correctly empty. | reasoned; general-position tests have parallel edges |
| E1 | el and er collinear (different edges on one line) | Width 0 at every height | Persistent | Area 0; never a candidate | reasoned |
| E2 (52, 0, p, el, er) | B = y on el at X(p), p = L.a, excluded if el is incident to p | p on el's line, el not incident to p: the corner is at p for every theta | Persistent | Since p lies on el's line, y_on(el, X(p)) == Y(p) and x_on(el, B) == X(p) identically: the corner is at p (a duplicate of the corner-at-vertex family with w = p), `low_ok` evaluates `0 >= 0` (closed contact), and exact containment in `largest.hpp` guards feasibility. | reasoned; tested |
| E3 (53, ...) | B = y on el at x on le of Y(u) | le parallel to el, or collinear with it | Persistent | If le and el are parallel on distinct lines, `y_on(el, x_on(le, Y(u)))` is well-defined with denominator `dX_el * dY_le` (isolated poles only) and guarded by `low_ok`/`right_ok` + exact containment. If le and el are collinear on the same line, `B == Y(u)` identically (height 0, area 0, skipped). | reasoned; tested |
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
| `cut_poly`: `(v_x, q_y)` on the line of oblique edge `o` | `o`'s line through `q` or `v` | Isolated (`cut_poly` cannot be identically zero: `q` is on the low staircase and `v` on the right staircase, so `q != v` and `(v_x, q_y)` traces the positive-diameter circle `D(vq)`, which meets any line in at most 2 points) | `sign_after(cut_poly, th.t)` is strictly `+1` or `-1` on every open gap; closed contact at roots is guarded by candidate validation. | reasoned; tested |

## D (`type_cd.hpp`, TypeD)

The rectangle: left side through eta-bar(u), right side through lambda-bar(u), bottom from a corner on the first or last step's oblique edge (D1), or from the first tip or the right staircase's last-step end (D2). The conditions cover only the first step of S_theta(u) and the last step of S_{theta+pi/2}(u). That the rest of the bottom side is clear follows from the staircases' structure in general position. D does not check containment; candidate validation in `largest.hpp` checks exact containment on every candidate.

| Family | Formula or condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|---|
| D1 (`fo != le`, `ro != re`) | `y = y_on(fo, x_on(le, Y(u)))` (and mirror with `ro`, `re`) | `fo` collinear with `le` (or `ro` with `re`) on the same line; or parallel on distinct lines | Persistent | If collinear on the same line, `y == Y(u)` identically (height 0, area 0, skipped). If parallel on distinct lines, `y` is well-defined with isolated poles `dX_fo * dY_le = 0`, and `left_ok`/`right_ok` + exact containment guard feasibility. The earlier Lattice 26 failure was caused by the staircase bug fixed in #64 (confirmed: `inv_rejected = 0` and exact match with `pattern_reference.hpp`). | reasoned; tested |
| D2 (`fb` or `ra` reflex) | `y = Y(fb)` or `y = Y(ra)` | `le` or `re` horizontal (`dY = 0`) | Isolated | Only isolated poles at edge-horizontal orientations; no persistent degeneracy. | reasoned; tested |

## A (`type_a.hpp`, `type_a`)

Opposite-corner squares on pairs of visible convex vertices `{v, w}` (`v < w`).

| Condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| Visibility `V(v)` and 4-side ray shooting `shoot_from_vertex` (`h.t >= 1`) | Square side collinear with a polygon edge or passing through a collinear vertex | Persistent or isolated | `pedestrian-ray-shooting` v0.2.0 handles collinear vertices in both `visibility_from_vertex` and `shoot_from_vertex` with closed containment (`h.t >= 1`). No invalid square can be accepted and no valid square is dropped. | reasoned; tested |

## B2 (`type_b.hpp`, TypeB2)

Three kinds (`kind` 0, 1, 2): two side contacts and one corner contact on an oblique step edge (`kind` 0, 1) or the right staircase's down edge (`kind` 2).

| Family / condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| `kind 0`: `H.side(cut, X(v), Y(q))` | `cut` line through `(X(v), Y(q))` | Isolated (`v != q`, so `(X(v), Y(q))` traces circle `D(vq)`) | Never identically zero; roots are isolated condition cuts. | reasoned; tested |
| `kind 1`: `ge(x_on(edge, Y(q)), upper)` | `upper` is `X(k.upper)` (cannot equal `x_on(edge, Y(q))` identically since `k.upper != q`) or `x_on(left_edge, Y(u))` with `edge` parallel to `left_edge` and `q - u` equal to their offset | Persistent (parallel offset match) | Condition is identically 0, which counts as holding (closed contact); exact containment in `largest.hpp` guards feasibility. | reasoned; tested |
| `kind 2`: `H.side(cut, x_on(edge, T), Y(q))` | `cut` parallel to `edge` with `q - u` matching their offset | Persistent (parallel offset match) | Condition is identically 0 (closed contact); exact containment in `largest.hpp` guards feasibility. | reasoned; tested |

## B3 (`type_b3.hpp`, TypeB3)

`Z = {u, e, v}`: midpoint of `pq` along `e` or endpoint `EndA`/`EndB`, checked at local maxima, `C(v, u)` corner events, and top/right alignment ends.

| Condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| `midpoint(e, v, c)` and parameter `s` | `e` horizontal (`dY_e = 0`) or vertical (`dX_e = 0`), or double flush-edge `end_of_I` | Isolated | `dX^2 + dY^2 = |E2 - E1|^2 (1 + t^2) > 0` never vanishes; poles of `s` are isolated edge-axis orientations only. `contact_end`, `end_of_I`, and `corners` pass the active one-sided shape (`EndA`/`EndB`) to `check` so endpoint shapes survive poles of `s`, and `end_of_I` checks `th` directly when `corner_contained(v, th)` holds (closing double flush-edge B3 optima). | reasoned; tested |
| `alignments(x, horizontal)` | `W.Y - X.Y = 0` or `W.X - X.X = 0` | Isolated | Linear in `t`, vanishes only at the unique alignment orientation of `x` and `w`. | reasoned; tested |
| Step 3 containment (6 exact ray shots) | Side collinear with an edge or passing through a collinear vertex | Isolated or persistent | Exact closed-containment ray shooting (`FieldRayShooter`); never reports an invalid rectangle. | reasoned; tested |

## F (`type_f.hpp`, TypeF)

Three-corner (`F1`) and four-corner (`F2`) edge-contact determining sets, evaluated at critical points and breaking configurations, checked by exact ray shooting (`feasible_by_rays`).

| Condition | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| `rect(Z, q)` with parallel/collinear edges in `Z` | Denominator identically zero (parallel/collinear edge pair makes intersection undefined) or removable `0/0` | Persistent or isolated | `fdetail::reduce` cancels removable `0/0` factors; identically zero denominators are rejected by `sign_at(f->D, t) == 0` in `feasible_by_rays`; collinear-edge pairs yield zero width/height and are rejected (`R - L <= 0` or `T - B <= 0`). | reasoned; tested |
| `feasible_by_rays` (4 side shots + `on_edge`) | Side collinear with an edge or corner at a vertex | Isolated or persistent | Closed segment check (`on_edge`) and exact `FieldRayShooter::shoot_from_edge` (`reaches(1)`). Cross-checked against `set_reference_generation(true)` on all adversarial collinear fixtures with exact area agreement. | reasoned; tested |
| `TypeF::generate` Case (1) & Case (2) events | Intermediate collinear vertex on horizontal segment `uv` or downward ray `delta-bar(eta-bar(u)) -> p`, or Case (2) coinciding with horizontal alignment `a`/`b` | Isolated | When `has_collinear` is true, Case (1) and Case (2) fall back to exact ray containment (`shoot_from_vertex` / `FieldRayShooter::shoot_from_edge`) if perturbed rays are intercepted by an intermediate collinear vertex, and `down_from` retains boundary Case (2) candidates on `[a, b]` (deduplicated). | reasoned; tested |

## EventMap (`event_map.hpp`) and staircase invariants

| Component | Degenerate form | Kind | Decision | Status |
|---|---|---|---|---|
| `EventMap::build_C` (`corner_on_line(A.X, B.Y, E1, E2)`) | Identically zero polynomial | Excluded | `a != b` and `E1 != E2`: the hinge `(A.X, B.Y)` moves on the positive-diameter circle `D(ab)`, which cannot contain a straight line. At most 2 roots per chart. | reasoned |
| `EventMap::build_L` (`corner_on_line(T.X, P.Y, E1, E2)` and transpose) | Identically zero polynomial | Excluded | `t != p`: the corner moves on the positive-diameter circle `D(tp)`, which cannot contain a straight line. At most 2 roots per chart. | reasoned |
| `EventMap::edge_hit_after` | Ray from `p` passes through two or more collinear vertices of `V(p)` | Isolated | Binary search places `lo` strictly counterclockwise past all collinear vertices at that angle, landing on the correct following boundary edge. | reasoned; tested |
| Staircase invariants (two extremal vertices at one height; step with two collinear oblique edges) | Coincident height / collinear ray | Isolated (collinear line direction) | On all inputs, `MaintainedStaircase` rebuilds after any orientation where `applied_here_ >= 2` (3.36); when `has_collinear_triple()` is true, it additionally rebuilds after any orientation with `same_angle_ > 0`, after any ray event through another vertex, or on handler recovery (#64). Every open gap between events has an exact staircase (verified by `experiment_collinear` and reference probes with 0 wrong gaps). | reasoned; tested |
