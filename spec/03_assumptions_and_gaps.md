# 3. Assumptions and gaps

## 3.1 Stated assumptions

- **A1.** P is simple, vertices given in boundary order (Sec. 2).
- **A2.** General position: no three vertices of P on a line (Sec. 2). This is the only
  general-position condition stated.
- **A3.** k >= 1 reflex vertices for Sections 3 to 7; convex P handled by Theorem 2.

## 3.2 Unstated assumptions the algorithm relies on

- **A4.** No two events at the same orientation unless the text handles them
  together (e.g. ray events with their shift events). Not stated. Two independent
  events can coincide in exact arithmetic even when A2 holds.
- **A5.** Area functions are not constant on an interval ("O(1) extremal values").
  A flat family would have infinitely many maximal configurations.
- **A6.** Each BC's added contact gives a nonsingular system ("solving basic system
  of linear equations", Sec. 5.2, 6).
- **A7.** Ray feet are well defined at event angles, where rays pass exactly
  through vertices. Such angles are exactly the ray and step events, so they
  occur by design even under A2. Ray semantics there must be exact (see library 1).

Under D1(a) each of these becomes a run-time check that fails loudly.

## 3.3 Gaps: places where the paper is silent or terse

| ID | Gap | Where | What must be decided |
|---|---|---|---|
| G1 | The rotation range is never stated as a whole: B is over interval I where u's horizontal line is locally tangent; Fig. 3 uses 0 < theta < pi/2; F uses theta and three quarter-turn shifts | Sec. 4.3, 7 | Pin down per type which range of theta is swept, and check that the union covers every orientation of every LMR once. |
| G2 | Linear-time visibility polygon used, no algorithm cited | Sec. 1, Lemma 11 | Pick one (candidates to verify before use: Lee 1983; Joe and Simpson 1987, which corrects earlier algorithms) or accept O(n log n) (U3). |
| G3 | F's O(n^3) case-(2) events: "We can compute them in O(n^3) time in total", no method | Sec. 7, after Lemma 24 | Derive an enumeration method. Naive per pair (u, p) is O(n^2) pairs times the angles at which rho(delta(u)) meets p; needs the feet of rays from u as functions of theta. |
| G4 | B2: scheduling of g(q) changes is terse; J uses staircase membership while e may be absent | Sec. 4.5 | ProjectMIR Q2. |
| G5 | E: text writes delta-bar(t), Fig. 8(d) and Lemma 20 use delta-bar(v) | Sec. 6 | ProjectMIR Q3; follow the figure and lemma. |
| G6 | B3, C1: area called "convex" in the corner position while maximized at a midpoint | Sec. 4.6, 5.1 | ProjectMIR Q6: concave in the relevant regime; treat as a wording error, keep the midpoint rule. |
| G7 | BC list given only as a figure (Fig. 10) with deduplication "up to symmetry" | Sec. 2.3 | Turn the 27 panels into an explicit table with the symmetry maps (ProjectMIR candidate-coverage.md already has a draft). |
| G8 | "Area functions of the other cases of type E can be defined in a similar way" | Sec. 6 | Derive all remaining E (and C, D) area functions; check each against ProjectMIR's family algebra. |
| G9 | C(p, q) "sorted in angular order with respect to p and q": two centers, one order | Sec. 4.2 | Decide which order each binary search needs, from how C(a, b) is queried in Lemma 12. |
| G10 | Lemma 12 ray event: "construct S(q)" for the removed tip q, at that orientation | Sec. 4.2 | O(n) static construction at an algebraic angle; ray shooting gives the start foot. |
| G11 | Real-RAM O(1) for maximal configurations of trigonometric area functions | Sec. 4.4 onward | U1: exact roots after tan substitution, as in ProjectMIR. |
| G12 | Feasibility check "checking if the boundary of the rectangles are in P" via ray shooting; correct for hole-free P only | Sec. 3, 4.5 | Fine under S2; with holes needs Sec. 8. |

## 3.4 Known risks

- **The paper's completeness arguments are proof sketches.** A faithful
  implementation can disagree with ProjectMIR because of a gap in the paper, not
  a bug. Keep every disagreement case and its analysis.
- **Simultaneous events (A4) occur in our test corpora.** Symmetric and
  hand-made polygons often produce them. Under D1(a) those inputs fail loudly,
  so the comparison set shrinks. Count how many cases are affected before
  deciding D1 for good.

## 3.5 Findings while implementing (2026-11-27, re-checked)

- **The staircase's validity condition is not a gap.** The paper uses S_θ(u) only for
  θ ∈ I (§4.3, both versions), where u's horizontal line is locally tangent to the
  boundary. That puts the closed lower-left quadrant at u inside P.
  - An early test of ours requested staircases outside I. With an edge at u entering
    the quadrant, the chain from η̄(u) then passes through u.
  - `staircase.hpp` rejects such θ explicitly.
- **The O(n) construction in §4.1, tested (2026-11-27).** We implemented the paper's
  rules (`staircase_traversal.hpp`) with two readings of points the text leaves open:
  - R1: only the chain inside the quadrant band counts (δ̄_y ≤ y ≤ u_y, x ≤ u_x);
  - R2: rules are applied per edge at its end vertex. "Remove the portion violated"
    uses the whole edge, and "append it with v" appends the edge's visible part
    including its first point.

  Every change is at the staircase's end, which is what makes the construction O(n).
  Compared with the definition on 6,516 staircases (stars, combs and spirals; rational
  and algebraic angles; all quadrants), 6,507 agree.
- **The 9 disagreements are a single configuration:**
  1. The walk reaches a vertex c (a spike tip, convex or reflex) from below-right along
     a steep edge.
  2. That edge's lower end becomes the staircase's last point t.
  3. It then leaves c along a shallower edge descending to the right. That edge lies
     above the steep one near c, so the true staircase follows it.
  4. All of it is left of t, so "v_x < t_x: ignore v" discards it.
  5. A later vertex removes the steep edge's lower end. Nothing restores the shallow
     edge, because it should have replaced the *middle* of the staircase, not its end.

  Example: star(44, seed 96), quadrant 1, t = 0, u = 10: tip v6, steep edge from v5
  below the band, shallow edge v6→v7.

  So the sketch, read with end-only updates, is not correct in general. A repair would
  merge the edge leaving c with the staircase pieces after c. That is no longer an
  end-only operation, and its linear bound would need a proof. The paper gives none.
  (An earlier run showed 180 disagreements. Those came from our reading of R1 omitting
  the x ≤ u_x clip; that is fixed.)
- **Current implementation.** `staircase.hpp` uses an exact slab sweep over the same
  chain, O(n²) worst case, within the O(kn² log n) budget.
  - Every staircase equals the definition evaluated over the whole boundary. This
    confirms the premise that only the chain from η̄(u) to δ̄(u) matters.
  - Next: implement the edge-merge reading of the O(n) traversal and compare it with the
    definition on the same corpus. If it always agrees, switch to it.
- **Visibility regions (Lemma 11)** are computed with Joe and Simpson's Algorithm 1
  (pedestrian-ray-shooting `visibility.hpp`). This closes G2.
- **A second reading, probably closer to the authors' intent (2026-11-27).** "Edges
  walked right to left contribute only their end vertex, never an oblique segment."
  It removes all 8 spike cases. 1 of 6,516 still disagrees, the mirror image of a spike:
  1. The walk leaves the band downward along a forward edge (v29 → v30). Its crossing
     with the band's bottom becomes the staircase end t.
  2. It returns up-left to v31, which lies left of t but is not dominated.
  3. v31 belongs in the middle of the staircase, which end-only rules cannot do.

  Example: star(50, seed 162), quadrant 3, t = 27/97, u = 45. Run
  `BACKWARD_AS_VERTEX=1 experiment_staircase_traversal`.

  We stopped here. The library builds staircases with the exact sweep (O(n log n) with a
  balanced tree of active edges), which matches the definition in every case and meets
  the cost Lemma 12 needs at ray events.
- **The §4.2 event list is complete (2026-11-27).** Every combinatorial change of
  S_θ(u) over the rotation happens at one of three kinds of angle:
  - two vertices aligned horizontally or vertically (a rational t);
  - a corner (x of one vertex, y of another) on the line of an edge (quadratic);
  - a corner built from a foot of u's leftward or downward ray on the line of an edge.
    These are the hinges of the first and last steps (cubic and quartic).

  `test_event_catalogue` samples exact rational angles between consecutive candidates:
  102,075 interval pairs over 18 polygons, all four quadrants, no change inside any
  interval. Leaving out the foot-based corners gives 12 changes, so those hinges must be
  scheduled too. The paper's list covers them under "the hinge of a step hits a polygon
  edge".

**Independent witness (tests/witness_staircase.cpp, experiment target).** The staircase is the boundary of the set of corners p for which the rectangle u..p lies in P, so at each piece midpoint m the rectangle to m + (d, d) must be inside P and the one to m - (d, d) must not. "Inside" is checked directly against the polygon edges, sharing no code with either construction. Over the 5,302 rational-angle staircases of the traversal corpus, at two values of d: the exact sweep passes everywhere. Every traversal mismatch (9 end-only, 1 direction-aware) fails it, always as "too generous": the traversal's staircase includes corners whose rectangle crosses the boundary. The sweep is right and the traversal readings are wrong in these cases.

**Reading R3: traverse the boundary of u's visibility polygon (resolves the O(n) construction).** Every point of S(u) is visible from u (the rectangle u..p is empty, so segment up is too), so S(u) depends only on the visible part of the chain. Traversing the boundary of V(u) (Joe and Simpson, O(n); `prs::visibility_from_vertex`) counterclockwise with the plain end-only rules, instead of the raw boundary of P, gives exactly the sweep's staircase on all 22,200 rational-angle staircases of a 1,000-polygon corpus (WITNESS_POLYGONS=1000), where the raw-boundary readings fail 26 (end-only) and 6 (direction-aware) times, all "too generous" by the independent witness. The spikes and dips that broke the raw traversal are hidden from u, and V(u)'s boundary is angularly ordered around u, which matches the staircase's order. Total O(n). The paper says "the boundary of P"; R3 is our reading, supported by tests only (no written proof yet). Choi's event map uses V(p) throughout, so the visibility polygon is already part of the algorithm.
