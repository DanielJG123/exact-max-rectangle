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

A4 is not needed by the maintained staircase: coincident events are processed one by one
and give the same staircase in any order (2026-11-27; 3.6, "Coincident events").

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

## 3.6 Step 4: the maintained staircase (Lemmas 9 to 12), readings and evidence (2026-11-27)

Implemented in `include/choi/event_map.hpp` (Lemma 11) and
`include/choi/maintained_staircase.hpp` (Lemma 12); tested by
`tests/test_maintained_staircase.cpp`. The test replays the rotation of every reflex
vertex. On 12 small polygons it compares the steps with `choi::staircase` at a rational
orientation in every interval of the brute-force catalogue (`tests/event_catalogue.hpp`,
the reference of `test_event_catalogue`). Every orientation at which the maintained
staircase changed must also be a catalogue candidate. On 12 larger polygons (stars with
14 to 20 vertices, combs, spirals), where the catalogue is too expensive, it compares
after every popped candidate. Default run: 110 rotations, 1,911 events, 71,456 compared
orientations, 0 failures. A stress run on stars with 22 to 28 vertices (45 rotations,
1,255 events): 0 failures.

**Direction and range of the rotation.** As theta increases, points turn clockwise in the
local axes. This matches every step event the paper names ("delta(a) meets b" merges,
"eta(b) meets v" splits). The staircase of u is defined while the closed lower-left
quadrant at u lies in P near u. That is an open interval of length (interior angle at u)
minus pi/2. It starts when the edge to next(u) lies along eta(u), and ends when the edge
from prev(u) lies along delta(u). The staircase is built just after the start (below).

**Building a staircase at an event angle (G10).** At an event angle the configuration is
degenerate by definition. Where the paper constructs a staircase there (the initial
S(u), and S(q) at a ray event), we build it just after the event: t = t* + epsilon, with
exact rational functions of epsilon (`include/choi/infinitesimal.hpp`). Every such
angle is a pair alignment, so t* is rational.

**C(p, q) (G9).** Reading: C(a, b) holds
- the polygon vertices in the closed disk D(ab) that are visible from both a and b;
- the points where edge pieces visible from both cross the circle bounding D(ab).

The hinge (a_x, b_y) of step (a, b) always lies on that circle (the angle at the hinge is
a right angle). Both kinds of entry are sorted by the orientation at which step (a, b)
meets them:
- a vertex v is met when eta(b) meets v (a split);
- a crossing is met when the hinge reaches it (type A to B, or B to A).

"Sorted in angular order with respect to p and q" is then one order per role. C(a, b)
and C(b, a) are separate lists.

delta(a) is never needed. During the rotation it can only meet b (the merge, computed
directly). A vertex reaching delta(a) inside the step would come from inside the
rectangle with diagonal u and the hinge, which lies in P. Popped C(a, b) entries:
59 applied, 31 dropped (default run at 1493db6; the drops came with the
coincident-events reading below).

**C for convex endpoints.** Section 4.2 builds C "for every pair of reflex vertices". The
proof of Lemma 11 says "each reflex vertex p and each vertex q". The second is needed: a
convex vertex is an extremal vertex wherever two oblique segments meet at it (the
paper's definition allows this; tips are the reflex extremal vertices). We build C for
every ordered pair with at least one reflex vertex. A step between two convex extremal
vertices is a single polygon edge, and its only event is the merge, so it has no C entries.

**L(p, e).** Built as in the paper: corners (t_x, p_y) or (p_x, t_y) on e, which are points
of e on the boundary of D(tp). Entries where t is an endpoint of e need care. They occur
when e is vertical (left foot) or horizontal (down foot):
- down foot, t the left end of e: a real split. eta(delta-bar(u)) runs along e and t
  becomes extremal. Evidence: spiral(4, seed 2), u = 8.
- left foot, t the lower end of e: real only when t is the first tip (a merge).
  Otherwise it is the same instant as the first step's hinge event, and it is dropped.

**The hinge of the first and last steps: the queries are ray shots, not vertex events
(revised 2026-11-27).** Lemma 12 schedules a first step's events by "binary search on
L(u, e) and V(v) with queries delta(eta-bar(u)) and eta(v)" (for a last step,
eta(delta-bar(u)) and delta(v)). The hinge hitting an edge is an event of this step
whose angle is a cubic or quartic, never a vertex alignment. Our first reading took both
queries as sources of vertex events, so the hinge events had no source in the paper.
They were then found by testing the hinge against every edge visible from the step's
vertex end, at a cost of O(n) per creation of a first or last step. Creations can number
Theta(n^2) per u, so that reading broke Lemma 10's bound (review of 2026-11-27).

Reading now used: each query asks which edge the ray hits now. A binary search on V(v)
with the ray eta(v) is a ray shot from v through its visibility polygon. The hinge event
follows from those edges in O(1):
1. Type (A) step, hinge r. Just before r reaches an edge g, both rays through r hit g just
   beyond r: nothing else fits in the shrinking corner. The exception is a ray whose
   source lies on g, which never hits it. This happens when g is the foot's own edge
   turning vertical (or horizontal), or an edge at the vertex end turning horizontal (or
   vertical). The other ray still hits g. So g is one of the (at most) two edges hit by
   the rays through r, and the event is the first root of "r on the line of that edge".
2. Type (B) step: the oblique segment shrinks to the hinge on its own edge.
3. The edge a ray hits changes only when the ray meets a vertex or its source changes
   edge. Those are the entries of V(b), V(a) and L(u, e), and the ray events, all already
   in the queue. The step is rescheduled when each of them is popped.

So a first step queries eta(b) on V(b) and delta(eta-bar(u)). A last step queries delta(a)
on V(a) and eta(delta-bar(u)). The single step (eta-bar(u), delta-bar(u)) queries both foot
rays.
- A ray from a foot has no visibility polygon. It is answered by the ray-shooting structure
  of Lemma 5 (pedestrian-ray-shooting), shot at a rational orientation between the query
  and the next entry of L(u, e) or the next ray event, an interval in which its edge cannot
  change. The text names no structure for this query. Ray shooting is our choice and costs
  O(log n), as the lemma requires.
- Ties: the hinge reaching a foot's own edge happens at the same instant as the L(u, e)
  entry for that edge's endpoint. Hinge candidates are therefore processed first among
  candidates at one orientation.

Evidence. The default run of `test_maintained_staircase` is unchanged in every count
against the reading it replaces: 1,911 events, 71,456 compared orientations, 0 failures.
It gives 346 hinge events applied (the old reading dropped 54). Since the
coincident-events reading below, 346 more are popped and dropped (default run at 1493db6). The stress
run (`test_maintained_staircase 0 -1 -1 12 22`: stars of 22 to 28 vertices, combs,
spirals; 108 rotations, 2,851 events) has 0 failures. Querying one ray only fails, as the
exception predicts. With eta(delta-bar(u)) alone for the single step, comb(2, seed 7)
u = 2 throws when edge 0 turns horizontal. With eta(b) alone for the first step,
comb(2, seed 1) u = 5 throws when an edge at b turns horizontal.

**V(a) with query delta(a) on the last step.** Read as a vertex event source, it never
produced an event (0 of 210 popped candidates applied, default run at 1493db6). Its role is the query above: each
popped entry re-queries the edge delta(a) hits. A popped entry that would change the
staircase still fails loudly.

**V(b) with query eta(b) on the first step.** A vertex v met by eta(b) splits the step only
if v lies on the step's horizontal segment: between the hinge (type A) or eta-bar(b) on
the oblique edge (type B), and b. Visibility from b is not enough. A neighbour of b is
always "visible", and eta(b) may leave P at b at once. Evidence: star(16, seed 1005),
u = 9, where next(b) turns horizontal. The same exact check is applied to C(a, b) splits.

**Update rules for step events ("we update S(u) and T accordingly").** Types after an
event, decided by exact signs just after the event angle:
- merge of (a, b) and (b, c): (a, c) takes the oblique edge of (b, c). This also holds
  when (a, b) is a degenerate type B (b convex).
- the upper tip leaves (delta(eta-bar(u)) meets the first tip): the same rule.
- the lower tip leaves (eta(delta-bar(u)) meets the last tip): (a, delta-bar(u)) takes the
  oblique edge of (a, b).
- split of (a, b) by v: (a, v) keeps the oblique edge. (v, b) gets v's outgoing edge if
  that edge runs down to the right, else it is type A ("possibly along with an edge").
- delta(eta-bar(u)) meets a vertex t from the left: (eta-bar(u), t) gets t's incoming edge
  if it runs down to the right into t. (t, b) keeps the oblique edge.

**Ray events: four discontinuous kinds, the paper describes two.** Points rise across
eta(u) and move leftward across delta(u). For the vertex q met:
1. eta(u), q's outgoing edge rises: the foot jumps farther. This is the paper's case. S(q)
   is built and the steps before p (the first extremal vertex of S(u) after q) are
   replaced by the steps of S(q) above p's height.
   - Subcase the paper does not cover: p lies below delta-bar(q). Both downward feet are
     then on one oblique edge, so "the step on S(q) that the new eta-bar(p) belongs to"
     does not exist. The last step of S(q) continues along that edge down to p.
     Evidence: comb(2, seed 1), u = 2.
2. eta(u), q is the first tip and its outgoing edge descends: q leaves the staircase. The
   foot jumps nearer, onto q's outgoing edge, and the new first step takes the oblique
   edge of (q, next). Not in the paper.
3. delta(u), q before the foot: the foot jumps nearer onto q's outgoing edge, and the
   steps below eta-bar(q) are replaced. This is the paper's case.
   - If that edge descends to the right, q is added as a tip with the step (q,
     delta-bar(u)) along it. This is the paper's wording.
   - If the edge rises, q stays off the staircase and one step ends at the new foot.
     Evidence: star(14, seed 1004), u = 6. The default run has 16 of the first and 42 of
     the second.
4. delta(u), q the right end of the foot's edge, with q's outgoing edge going left: the
   ray passes q and the foot jumps farther. q becomes a tip with one new step (q,
   delta-bar(u)), on the edge behind q in V(u). Not in the paper.

Kinds 2 and 4 are mirror images of 3 and 1 under the reflection x <-> y, which also
reverses the rotation. There are also the continuous changes of the edge holding a foot
("eta-bar(u) meets a vertex of V(u)" without a jump). There the first or last step may
gain or lose an oblique edge, or q may become extremal.

Default run: eta(u) 533 events (55 jumps farther, 168 first tip leaves, 310 edge
changes); delta(u) 531 events (58 nearer, 34 farther, 439 edge changes). 111 steps
were taken from S(q).

**Candidates are checked when popped.** Lemma 12 inserts "the next candidate step event
that may occur". When popped, a candidate that does not change the staircase is dropped
and the step's next one is scheduled. Most drops are L(u, e) entries for vertices that
are not on the foot's vertical or horizontal segment, or are hidden behind the chain.
- Default run at 1493db6: 785 left-foot and 799 down-foot entries dropped, against 148
  and 147 applied. (Earlier: 570 and 590, and 637 and 652 before hinge candidates took
  precedence at equal orientations.)
- This is within Lemma 10's count: L(u, e) has O(n) entries per edge.

**The tree T: order labels (2026-11-27).** T is ordered by position along the staircase,
which is not a key of the steps, so each step carries an order label.
- Labels used to be rational midpoints of their neighbours'. Their size is unbounded in the
  worst case. Measured maximum: 13 bits on stars of 40 to 50 vertices.
- They are now 62-bit integers kept by list labelling (Bender, Cole, Demaine,
  Farach-Colton and Zito, "Two simplified algorithms for maintaining order in a list",
  ESA 2002; `order_labels.hpp`). This costs O(log n) amortized relabels per insertion,
  and comparisons are machine integers, as Lemma 12's O(log n) per update assumes.
- The staircase tests never exhaust a gap with 62 bits (0 relabels). The relabelling is
  tested on its own (`test_order_labels`): about 38,000 random insertions and deletions
  with 62-bit and 20-bit labels, order checked against a list after every operation, 0.2
  to 0.3 relabels per insertion, and exhaustion reported.

**Lemma 6: a discrepancy, its correction, and its effect (2026-11-27).**

*The lemma (journal numbering; arXiv Lemma 9).* "Suppose a polygon edge e disappears from a
step (a, b) of S_theta(u) at theta by a step event. Then e never appears again to the
staircase during the remaining rotation until a_y becomes larger than u_y." The proof has
two parts. The first: e leaves only when the oblique segment ob(a, b) shrinks to a point on
e; at other step events e stays. The second: after theta1, the orientation "that aligns a
and b vertically", every point of e lies left of a or below b, so e cannot reappear until
a_y > u_y.

*Discrepancy.* The statement is true for steps whose two ends are polygon vertices. It is
false for the first and last steps, whose ends include a foot, eta-bar(u) or delta-bar(u).
The second part of the proof uses a and b as fixed points. A foot is not fixed: it slides
along its edge and, at a ray event, jumps to another edge, and the shift events replace
the steps around it. After a jump the edge can come back while a is still below u.

*Counterexample, checked with the reference staircase alone* (`choi::staircase`, from
the definition; no maintained staircase involved). `prs_test::star(22, 1008, 0.05)`,
which is polygon 108 of the stress run, u = 11, edge 18:
- theta 2.000 to 2.010: step (16, delta-bar(u)) with oblique edge 18;
- 2.012: the same step is type (A). Edge 18 has left by the proof's own case, the oblique
  segment shrinking to the hinge;
- about 2.024: a delta(u) ray event adds vertex 5; the steps become (16, 5), (5,
  delta-bar(u));
- from 2.089: edge 18 is back, as the oblique segment of (16, 5).

Throughout, a_y - u_y is between -0.40 and -0.38. Vertex 16 is level with u only at
theta 2.76 and 5.90.

*Reading considered and rejected.* "Never appears again" could mean only "in step (a, b)",
and this example would then be no counterexample. But Lemma 7 uses Lemma 6 to bound how
often an edge appears on the whole staircase, and the same-step reading gives no such
bound. So the lemma means the whole staircase.

*Correction.* Suppose e leaves a step (a, b) of S_theta(u) by a step event. Then e does not
appear on the staircase again until either a_y has become larger than u_y, or, if a or b
is a foot of u, the next ray event.

Status of the correction:
- Steps between two vertices: the paper's proof applies unchanged. Its first part is loose
  about two limiting cases. The point the segment shrinks to can be an endpoint of e. And
  at a merge "delta(a) meets b" the edge can run exactly from a to b and turn vertical; it
  cannot be oblique again within a rotation range (it would have to turn through about
  3 pi / 2). Neither case affects the statement.
- Steps with a foot end: supported by tests, not yet proved.
- Measured by `test_maintained_staircase`, default and stress runs, with a probe since
  removed:
  - steps between two vertices: 14 and 22 reappearances, all after a rose above u;
  - last steps: 6 and 2 reappearances before a rose, all after a ray event;
  - first steps (a = eta-bar(u), for which "a_y > u_y" never happens): 10 and 14
    reappearances, all after a ray event;
  - no counterexample to the corrected statement.

*Effect.* Lemma 6 is used only for Lemma 7: "a polygon edge appears to the staircase as an
oblique segment at most O(n) times", hence O(n^2) events per reflex vertex. That still
follows from the corrected statement:
1. Fix e. Between each departure of e and its next return lies a reset: some vertex
   crossing u's horizontal line, or a ray event.
2. The departure-to-return intervals of e are disjoint, so each reset lies in at most one.
3. A rotation has O(n) resets: each vertex is level with u O(1) times, and Lemma 7 already
   counts O(n) ray events.
4. So e appears O(n) times, and there are O(n^2) oblique appearances in all.

Lemma 7, Lemma 10 and the O(n^3 log n) bound stand. Measured, per rotation: at most
0.16 n^2 events, falling to 0.07 n^2 at n = 28, and at most 1.3 n ray events.

*Corrections to our own earlier notes.* Two earlier claims of ours were wrong:
- that the proof misses edges leaving with an endpoint (those are the limiting cases above);
- that Lemma 7's bound was unproved.

*Test.* `test_maintained_staircase` checks the weaker form "until a rises above u or a ray
event intervenes" on every step. It does not yet check the stricter form for steps between
two vertices.

**Coincident events: handled as the paper processes events, one by one (revised
2026-11-27).** The paper's general position (no three vertices collinear) does not prevent
several events of one staircase from falling at one orientation:
- a step's hinge (a_x, b_y) passes exactly through a vertex v whenever the angle a v b is
  a right angle. Right angles are common, e.g. in orthogonal polygons, and A2 does not
  exclude them. The same holds for the single step's hinge, built from the feet;
- symmetry: in a centrally symmetric polygon the hinge of u's single step passes through
  -u once per rotation, and a merge can fall on a ray event.

The paper processes "the events in the queue one by one in the order of priority". That is
correct for ties if every update writes the staircase as it is just after the event
orientation, decided from the geometry: Bae et al.'s rotating staircases, which Section
4.2 adopts, are functions of theta. Read that way, applying an event again changes nothing,
and the candidates at one orientation can be processed in any order.

Our first reading did not do this, so ties gave wrong staircases (or, under a later
check, were rejected as degenerate):
1. The update rules gave a new step the oblique edge of a step it replaced. At a
   coincidence that edge may have shrunk to a point at that instant, or the new step's
   oblique segment may lie on an edge at the vertex just added.
2. A step created at orientation theta skipped the candidates at theta, so the other
   events of the same instant never reached it.
3. The handlers tested their conditions at theta itself, where a coincidence makes them
   ambiguous, and some toggled state (a hinge event flipped the step's type).

Reading now used (`maintained_staircase.hpp`):
- Every handler applies its change only if it is true just after theta, by exact one-sided
  signs:
  - a merge, if b is left of a;
  - a split or an added tip (from C(a, b), V(b), L(u, e)), if the vertex is strictly
    inside the step's region and not on the staircase yet;
  - a tip leaving, if it is past the foot's ray;
  - a hinge event, setting the type the step has just after theta.
- A new step's oblique edge is chosen among the rule's edge and the edges at the vertex
  the event adds. The step takes the one whose oblique segment is there just after theta:
  the edge runs down to the right, spans the step (from below a to left of b), and has
  the hinge strictly outside it.
- Steps created at theta also take the candidates at theta (except while the initial
  staircase is built, just after the start).
- A ray from a step's vertex or foot that leaves P at once hits no edge; that happens only
  in a step about to be replaced at the same instant.
- A guard stops a loop if candidates at one orientation do not settle; it has not fired.

Evidence:
- General-position corpora: unchanged in every count (default run 1,911 events, stress run
  2,851, 0 failures). There are 0 oblique corrections and 0 rays leaving P at once, so the
  rules' own choices stand there. The 936 and 1,113 candidates popped at an orientation
  where the staircase had just changed are steps re-checking the event that created them,
  and they are dropped.
- `test_coincident_events` (in the suite, 24 seeds; also run with 100):
  - centrally symmetric polygons: 452 rotations, 4,696 coincident candidates;
  - orthogonal polygons (all right angles, rotated off the axes, no three vertices
    collinear): 399 rotations, 4,687 coincident candidates;
  - every rotation equals the definition between every two events. None is rejected or
    wrong, and there are no other errors.

  Under the first reading, 28 of the 104 symmetric rotations of the 24-seed run were wrong.
  Under the rejection check that followed it, 56 were rejected.

Cost: the extra checks are O(1) exact signs per handled candidate. Re-checking candidates at
a step's creation angle adds pops (the default run takes 75 s instead of 62 s), and the
bounds are unchanged.

The double staircase shares delta-bar(u) between its two staircases, so a ray event of
delta(u) changes both at one orientation. Each staircase processes its own events as
above, and `test_double_staircase` checks both against the definition.

## 3.7 Step 5: the double staircase (Section 4.3), readings and evidence (2026-11-27)

Implemented in `include/choi/double_staircase.hpp`; tested by
`tests/test_double_staircase.cpp`. At rational orientations between events the test
checks:
- both staircases against `choi::staircase` at theta and theta + pi/2;
- f(t) for every tip t of S_theta(u);
- the double staircase events, as described below.

On 6 small polygons the orientations are one per interval of the catalogue of both
staircases, and every event angle must be a catalogue candidate. On 12 larger polygons
they are one between every two consecutive events of the queue. Default run: 93 double
staircases, 19,413 compared orientations, 8,417 values of f(t), 0 failures.

**The interval I (G1, for type B).** I is where the horizontal line through u is locally
tangent at u, which is where both staircases are defined. It runs from the start of
S_theta(u)'s range (see 3.6) to a quarter turn before its end. Its length is the
interior angle at u minus pi. The paper says "we construct the double staircase of u,
S_0(u) and S_{pi/2}(u)". Orientation 0 is generally not in I, so both staircases are
built (just after the event, see 3.6) at the start of I. The rotation runs to the end of
I. Every reflex vertex has a nonempty I.

**S_{theta+pi/2}(u) in the axes of C_theta.** It is the lower-right staircase at u. Its own
x-axis is C_theta's y-axis, so "aligned horizontally in C_theta" is a vertical alignment
in its axes. It runs from delta-bar(u) up to the foot of u's rightward ray. It is the
same maintained staircase as in 3.6, run a quarter turn ahead.

**The queue.** The paper keeps one queue Q per u. It holds
- the staircase events of both staircases;
- "the orientations at which two vertices of V(u) are aligned horizontally", inserted
  at the start: two per pair and turn, O(n^2).

We keep the two staircases' queues (each one Lemma 12's) and the sorted list of pair
alignments, and always process the earliest of the three. That is the same order as a
single queue.

**Real double staircase events.** A pair alignment is a double staircase event when one
vertex is a tip of S_theta(u) and the other a tip of S_{theta+pi/2}(u), checked in O(1)
from counts kept with the trees. Default run: 2,149 candidates, 107 real. The test
verifies two things:
- every tip pair (one tip of each staircase) present on both sides of an interval
  swaps heights exactly when an event for that pair was reported in between: 107 swaps,
  107 events;
- every event angle is a catalogue candidate.

**f(t).** f(t) is "the upper tip of the step on S_{theta+pi/2}(u) aligned horizontally
to t", found by binary search on that staircase's tree with t_y, as the paper says
(Section 4.4). Reading: the step (a', b') of S_{theta+pi/2}(u) with a'_x' <= t_y < b'_x'
in its axes, and f(t) = b', the end with the larger y in C_theta. When b' is the foot of
the rightward ray, that foot is returned. If t is not at the height of that staircase,
nothing is returned.

**R3 adopted.** `staircase()` is now the O(n) traversal over the boundary of V(u). The proof is in spec/05_staircase_construction.md. The sweep is kept as `staircase_by_sweep`. `test_staircase_construction` (in the suite) compares the two node by node at rational, algebraic and just-after-alignment angles: 7,887 staircases, 0 differences. Steps 4 and 5 pass unchanged on top of it.

## 3.8 A brute-force reference for type B (prepared for Sections 4.4 to 4.6)

`tests/b_reference.hpp` gives, for a reflex vertex u as the top side contact, every
local maximum of the area of Gamma_theta(Z) over every determining set Z of type B. It
uses no staircase, event map or queue, so the B1 to B3 procedures can be checked
against it. For each Z it writes the rectangle in each chart as rational functions of
t. It then isolates the roots of every polynomial at which feasibility can change,
tests feasibility once between consecutive roots, and takes the critical points of the
area and the endpoints of the feasible intervals.

**Patterns.** The type definitions (Section 2.2) allow several placements of the
contacts with u on the top side: one for B1, six for B2 and two for B3 (listed in the
header). Sections 4.5 and 4.6 and Figure 4(b, c) describe one of each. For B2 that is
corner c at the top right, c' at the bottom left, and the extra sc on the bottom. For
B3 it is c at the top right. Whether the other placements are found with another
vertex as the top sc, or by a symmetric pass, is not stated. The reference reports
each placement separately, so the implementation can be tested against all of them.
Open question for the B2/B3 step.

**Readings.**
- Feasibility is closed: the rectangle may touch the boundary of P. Endpoints of the
  feasible intervals count, as the paper counts the endpoints of J.
- An orientation that is feasible alone, with infeasible orientations on both sides,
  is not reported. The original reading said this needs a coincidence that general
  position excludes. That is wrong (reviews 2 and 5, spec/03 3.31): two corners of the
  rectangle can each lie inside an edge, leaving P on opposite sides of the turn. The
  references and the family engine now report such singletons (3.32, #42).
- B3: for fixed theta, the area is a quadratic in the corner's position along e. Its
  maximum on e is at the midpoint of pq (Section 4.6) when the quadratic is concave and
  the midpoint lies on e, otherwise at an endpoint of e. The reference treats the
  midpoint and the two endpoints as three shapes. The largest B3 area is the largest
  over the shapes, but a local maximum of one shape need not be an LMR.

**Checks** (`tests/test_b_reference.cpp`, 3 polygons by default):
- At rational samples in every chart, feasibility agrees with an independent test,
  which checks the rectangle's sides in world coordinates with pedestrian-ray-shooting's
  `segment_inside`.
- Every feasible sample's area is at most the reported maximum for its Z, and also
  equals the area recomputed from the world corners.
- Each maximum has feasible orientations next to it, and an interior maximum is not
  beaten next to it.
- For B3, the best corner on e is found directly at each sample, without the midpoint
  formula, and never beats the reference.
- A quarter turn of P leaves every local maximum unchanged.
- The mirror image gives the same largest areas, with left and right swapped.

Five deliberately planted bugs were each caught: the missing 1/(1 + t^2) area factor, a
wrong corner on e for B2, dropped breakpoints, the endpoint test reversed, and a wrong
B3 midpoint. Default run: 7,824 determining sets, 193 local maxima, every pattern
feasible somewhere, 754,467 checks, 0 failures, about 145 s.

## 3.9 Type B1 (Section 4.4), readings and evidence (2026-11-27)

Implemented in `include/choi/type_b.hpp` (`TypeB1`); tested by `tests/test_type_b1.cpp`
against the reference of 3.8. Z = {u, p, q, v}: side contacts u top, p left, q bottom, v
right. Gamma_theta(Z) = [p_x, v_x] x [q_y, u_y].

**Feasibility from the double staircase.** Split the rectangle at u's vertical line.
- The left half (diagonal u to (p_x, q_y)) lies in P exactly when (p, q) is a type (A)
  step of S_theta(u): its hinge is the bottom-left corner.
- The right half (diagonal u to (v_x, q_y)) lies in P exactly when v = f(q) (3.7) and the
  point (v_x, q_y) is not cut off by the oblique segment of that step of
  S_{theta+pi/2}(u).

The paper names neither condition:
- "type (A)": a type (B) step (p, q) gives a cut bottom-left corner, which is B2's case.
- The bottom-right corner reaching the oblique edge of f(q)'s step is one of B1's breaking
  configurations (Fig. 2, third B1 panel). Its orientation (a corner on the line of an
  edge) is not among the events of the queue: not a staircase event of S_theta(u) or
  S_{theta+pi/2}(u), and not a double staircase event.

We add it as an event of the candidate: the roots of "(v_x, q_y) on the line of the
oblique edge", O(1) per candidate. On 30 polygons it splits 29 windows, so it is needed.
p, q and v are reflex (tips); a foot is never a side contact of B1.

**The paper's delegation, and why it is complete.** Section 4.4: "We process only the case
that q is a tip on S_theta(u), since the other case can be handled when fixing p as an
upper side contact." A B1 rectangle is a determining set with each of its four contacts on
top (at theta + k pi/2):
- from u (and from q, rotated by pi) it is processed while q_x < u_x;
- from p (and from v) while v_y < p_y.

Neither covers the pinwheel q_x > u_x and v_y > p_y. With the axes turning by theta,
W = v_x - p_x and H = u_y - q_y satisfy dW/dtheta = v_y - p_y and dH/dtheta = q_x - u_x,
so

    dA/dtheta = (v_y - p_y) H + W (q_x - u_x).

In a pinwheel both terms are positive. The area strictly increases, so a pinwheel has no
maximal configuration. Its only possible local maximum is the end of its interval, a
breaking configuration with a fifth contact:
- a corner on an edge: then it is also a breaking configuration of type B2 or B3 (or
  another type), found by that type's procedure;
- another side contact w on a side: then there is a second B1 family through the
  rectangle, with w in place of the contact on that side. The rectangle is a local maximum
  (an LMR) only if it is a maximum of that family too. If that family is not a pinwheel,
  B1 finds the rectangle there; if it is a pinwheel, its area also increases, and the
  rectangle is not an LMR.

So the delegation loses no LMR. This is our reading of Choi's argument; the paper does not
spell it out.

**Intervals J and reported maxima.** For each Z, the maximal closed intervals of
orientations on which the conditions above hold are its intervals J. Reported:
- the critical points of the area inside J that are local maxima;
- the ends of J where the area does not increase into J.

The paper reports both ends of J as breaking configurations. An end where the area
increases into J is not a local maximum, and leaving it out changes no maximum. An end of
J where q crosses u's vertical line is a hand-over to another top vertex, not a breaking
configuration. It is reported if the area does not increase into J: a feasible rectangle,
harmless for the maximum (25 such ends on 30 polygons).

**Detection: incremental, and how it departs from the paper's.** The paper finds O(1)
determining sets per event of S_theta(u) and per double staircase event, and leaves the
changes of f(q) caused by events of S_{theta+pi/2}(u) to the rotation of q. It takes
J = [theta_a, theta_E], with theta_a the latest of three maintained timestamps, one of them
"the orientation at which f(q) was set to v". Taken literally this cannot be maintained:
f(q) can become v through an event of S_{theta+pi/2}(u), for example when the tip between
q's height and v leaves that staircase. That event is not processed at u, so u never
learns when it happened. It also misses the corner cut above.

Our reading (`TypeB1`, default):
- Each tip q of S_theta(u) has at most one candidate, its step (p, q) and v = f(q), with an
  open interval.
- A candidate is re-evaluated, in O(log n), only when something can change it:
  - a change of S_theta(u) at q's step (the change log of the maintained staircase);
  - a double staircase alignment involving q;
  - a change of S_{theta+pi/2}(u) in q's height range: the tips of S_theta(u) in the
    height range spanned by the changed steps, found by a height query on the tree of
    S_theta(u), O(log n + k);
  - its own corner cut, kept in a small queue of one entry per candidate.
- When the candidate changes, its interval closes and the maxima on it are computed.

Cost: O(log n) per event plus O(1) per candidate change. The changes that the paper leaves
to q's rotation are counted here at u as well. So each change of a determining set is
counted at most twice in all, at u and at q, and the total stays within the paper's
O(kn^2 log n).

The way that recomputes all candidates between consecutive events is kept as a mode. The
test requires the two to give the same maxima, exactly:
- on 30 polygons, 163 rotations, every rotation agrees;
- 25,993 re-evaluations;
- dropping the re-evaluation on double staircase alignments, or the one on changes of
  S_{theta+pi/2}(u), each makes the test fail (7 failures on the default 9 polygons).

**Evidence** (`test_type_b1`; the comparison is over all top vertices together, by
rectangle: contacts, orientation modulo a quarter turn, exact area). 30 polygons
(notched squares with 1 or 2 notches per side, 12-vertex stars; 163 rotations):
- 78 reference local maxima: 64 found directly, and 3 found as the same rectangle under
  other contacts;
- the other 11 are pinwheel ends, accounted for as above: 5 with a corner contact
  (another type's), 6 that are not LMRs;
- reference pinwheel maxima: 14, all interval ends, none interior, as the formula for
  dA/dtheta requires;
- 0 failures. With both ways run, 30 polygons take 242 s; the suite runs 9 polygons (41 s).

**The 5 corner-contact pinwheel ends, checked against B2 and B3** (2026-11-27,
`tests/check_b1_pinwheel_ends.cpp`, same 30 polygons, 169 s). For each end, every B2 and
B3 local maximum was collected, from every reflex top vertex on P and on its mirror image.
A match needs the same t, the same exact area, side contacts among the end's four, and
the same touched edge. All 5 are reported by B2 as an interval end, and none by B3:

| Polygon | Sides T, L, B, R | Corner contact | Area | Reported by (top vertex) |
|---|---|---|---|---|
| 5 | 12, 16, 26, 5 | BL on edge 18 | 1.774990 | B2 kind 1 (12), sc 12, 26, 5 |
| 11 | 5, 12, 19, 23 | TR on edge 25 | 1.709177 | B2 kind 1 (19), sc 19, 5, 12 |
| 15 | 9, 19, 26, 5 | TL on edge 11 | 1.404269 | B2 kind 1 (5), sc 5, 19, 26 |
| 22 | 4, 6, 8, 10 | BR on edge 9 | 0.048955 | mirror B2 kinds 0 (4) and 2 (8), sc 4, 6, 8 |
| 23 | 19, 26, 5, 9 | TR on edge 11 | 1.489977 | B2 kind 1 (5), sc 5, 19, 26 |

In each, the B2 rectangle drops one of the two side contacts at the touched corner, and
the corner contact takes its place. So on these polygons the delegation argument above
holds: 0 failures.

## 3.10 Type B2 (Section 4.5), readings and evidence (2026-11-27)

Implemented in `include/choi/type_b.hpp` (`TypeB2`, and `include/choi/mirror.hpp`); tested by
`tests/test_type_b2.cpp` against the reference of 3.8.

**Placements: two families, mirror images.** The reference's six B2 placements (3.8) form
two families. Each family is closed under quarter turns, that is, under the choice of which
side contact is on top:
- family 1: c = TR with the extra contact on the bottom (Fig. 5(b)), c = TL with it on the
  right, and c = BL;
- family 2, its mirror image: c = TR with it on the left, c = TL with it on the bottom, and
  c = BR.

The paper's text covers family 1 and says nothing of family 2. A rotation cannot turn one
family into the other. The paper reduces the breaking configurations "up to symmetry"
(Fig. 2), so our reading is that the mirror placements are handled by the mirrored
procedure: the same procedure, run on the mirror image of P, at the same cost.

Family 2 does need it, and no delegation covers it. Its area is not monotone in theta:
differentiating as in 3.9 gives terms of both signs, so interior maxima are possible.
- On these polygons the reference found family-2 maxima only at interval ends. The mirror
  pass finds all of them; the procedure on P alone finds none.
- B3 has the same structure: c = TR (Fig. 5(c)) and its mirror c = TL. Both have interior
  maxima in the reference (54 each on 6 polygons).
- B1 is its own mirror image.

**The procedure, from the double staircase.** With q the bottom side contact, the left
side is decided by S_theta(u) at q's height and the right side by S_{theta+pi/2}(u):
- kind 0 (q left of u; "e is the edge containing the oblique segment of the step q belongs
  to as the lower tip"): q is the lower end of a type (B) step of S_theta(u) with oblique
  edge e, and v = f(q) is a tip. Feasibility needs the bottom-right corner not cut, as for
  B1.
  - e must not end at q. Then eta-bar(q) is q itself, a corner contact on the vertex q
    with u and v, which is type B3. Without this condition the procedure reported
    rectangles with q at the corner (found as extra maxima and fixed).
- kind 1 (q right of u; "g(q), the edge that contains eta-bar(q)"): (q, v) is a type (A)
  step of S_{theta+pi/2}(u), so the bottom-right corner is its hinge. The rectangle lies
  in P exactly when S_theta(u) at q's height is on the oblique segment of e = g(q):
  - otherwise the leftward ray from q passes the staircase and the rectangle contains its
    vertex;
  - so the paper's boundary check by ray shooting ("we do not know if e appears on
    S_theta(u) or not") reduces to: the step of S_theta(u) at q's height has oblique edge
    e, and the corner is right of that step's upper end.
  - That last condition changes when the corner reaches the upper end, a breaking
    configuration (B2 with a side contact on the left). Its orientation is not an event of
    the queue; it is added per candidate, like B1's corner cut.
- kind 2 (c = BL; "e is the edge containing lambda-bar(u)"): (p, q) is a type (A) step of
  S_theta(u) with p and q tips, and f(q) is the foot of u's rightward ray, on e.
  Feasibility needs the point (lambda-bar_x, q_y) not cut by the oblique edge of the last
  step of S_{theta+pi/2}(u).

Intervals and reported maxima are as for B1 (3.9).

**This version** recomputes the candidates between every two consecutive events. An
incremental version like B1's is to follow.

**Evidence** (`test_type_b2`; comparison over all top vertices together, by rectangle: the
three side contacts, the corner's edge, the orientation modulo a quarter turn, exact area).
- 15 polygons, family 1 only (before the mirror pass): 87 reference local maxima, all found;
  no extras except hand-over ends.
- 6 polygons, both families (procedure on P and on its mirror image): 90 reference local
  maxima, all found; 0 failures; 402 s.
- The suite runs 3 polygons.

Unlike B1, no B2 maximum is left to another type or found only through other contacts.

## 3.11 Type B3 (Section 4.6), readings and evidence (2026-11-27)

Implemented in `include/choi/type_b.hpp` (`TypeB3`); tested by `tests/test_type_b3.cpp`
against the reference of 3.8. Z = {u, e, v}: side contacts u on the top and v on the right,
and the bottom-left corner c on edge e.

**Shapes.** For a fixed theta the area over c on the line of e is a quadratic. Its maximum on
e is at the midpoint of pq when that lies on e (Section 4.6), otherwise at an endpoint of e.
As in the reference, the midpoint and the endpoints are taken as shapes. A corner on an
endpoint is a corner contact on a vertex w, and it is the same rectangle whichever of w's two
edges is called e. It is identified by w alone. (The reference lists it under both edges;
treating it under one only, as we first did, missed 6 of 20 maxima on one polygon.)

**Feasibility from the double staircase.** The paper finds B3 per triple (u, e, v): the
maximising orientations, then "two orientations theta1, theta2 closest to theta_Z such that
the top-right corner of Gamma_theta(Z) is contained in P", by binary search on C(u, v), then
a boundary check by ray shooting. We decide the same feasibility exactly from the double
staircase. The rectangle lies in P exactly when:
- c lies on S_theta(u): the midpoint on the oblique segment of e (right of its step's upper
  end, above its lower end), or the vertex w extremal on S_theta(u);
- the step (a', v) of S_{theta+pi/2}(u) holds c's height (a'_y <= c_y <= v_y), with (v_x, c_y)
  not cut by that step's oblique edge.

These are polynomial sign conditions, solved exactly in each window between events, as for
B1 and B2. The paper's statement that e "appears as an oblique segment on S_theta(u)" holds
for the midpoint shape. For an endpoint shape the vertex may be a tip between two steps with
neither of its edges oblique; the rectangle is still B3.

**Mirror placement.** c = TL is the mirror image of c = TR (Fig. 5(c)), found by the same
procedure on the mirror image of P (3.10). Both have interior maxima.

**This version** recomputes candidates between events. The paper's per-triple procedure, and
an incremental version, are left to the incremental pass at the end. (The solver now uses the
paper's per-pair procedure, 3.19; this sweep is kept as `TypeB3Sweep`.)

**Evidence** (`test_type_b3`; over all top vertices together, by rectangle: the two side
contacts, the edge (midpoint) or the corner vertex, the orientation modulo a quarter turn,
exact area):
- 5 polygons (notched squares with 1 and 2 notches, 12-vertex stars), both placements: 141
  reference local maxima, all found, no extras;
- 0 failures, 92 s. The suite runs 2 polygons.

## 3.12 Types C and D (Section 5): implementation, checked against the reference of spec/07 (2026-11-27)

Implemented in `include/choi/type_cd.hpp` (`TypeC`, `TypeD`) on a shared engine
(`include/choi/families.hpp`). Each candidate family gives the rectangle's sides and the sign
conditions under which it lies in P. The engine solves them exactly in each window between
events and reports maxima as for B (3.9). This version recomputes per window.

**Readings** (with u the top side contact):
- C: corner contacts at the top-right, on the edge e holding lambda-bar(u), and at the
  bottom-left corner c, on S_theta(u). The right half is feasible when
  S_{theta+pi/2}(u) at c's height is in its last step and (lambda-bar_x, c_y) is not cut.
  - C1: c at the midpoint of pq on an oblique segment (the B3 rule with v replaced by
    lambda-bar(u)), or on an extremal vertex. When the midpoint is off the segment, the
    paper takes "the point on the oblique segment closest to the midpoint": that is an end
    of the segment, which is the C2 or C3 configuration, or a vertex.
  - C2: another side contact p on the left; c = delta-bar(p).
  - C3: another side contact on the bottom: q left of u with c = eta-bar(q), or v right of
    u, the lower end of S_{theta+pi/2}(u)'s last step, with c on S_theta(u)'s oblique
    segment at v's height.
  - The mirror placement (corner contacts top-left and bottom-right) is found on the mirror
    image of P (3.10).
- D: corner contacts at both top corners, on the edges holding eta-bar(u) and
  lambda-bar(u). Only the first step of S_theta(u) and the last of S_{theta+pi/2}(u) are
  involved.
  - D1: a bottom corner on one of their oblique edges.
  - D2: a bottom side contact, the first tip of S_theta(u) or the lower end of the last step
    of S_{theta+pi/2}(u).
  - D is its own mirror image. An oblique edge that holds the foot itself puts the corner
    at u's height (a degenerate rectangle) and is excluded.
- A limit where a side is undefined is not reported. This happens at an end of I, where an
  edge holding a foot turns parallel to the top line.

**Check so far** (`test_type_cd`): every reported maximum is verified exactly at its
orientation, independently of the staircases:
- positive sides, and u on the closed top side;
- the area matches the rectangle;
- no edge of P meets the open rectangle.

On 6 polygons, 572 maxima pass (C1 296, C2 52, C3 66, D1 137, D2 21). This rules out false
rectangles, not missing ones.

**Against the reference** (spec/07 7.3, `test_cde_vs_reference`, default 3 polygons:
notched(1, 500), star(10, 501, 0.4) and `d2_polygon`): C, D and E together, including C's
mirror pass, give 134 distinct rectangles, and the reference gives the same 134, matched
by exact contacts, orientation and area. No reference end is a hand-over, production
reports no end the reference lacks, and there are no misses. By family: C1 17, C2 1, C3 4,
D1 21, D2 1, mirror C1 11, mirror C3 1 (E below, 3.13). D2 occurs once, on `d2_polygon`;
three polygons of 16, 10 and 10 vertices are the whole coverage.

## 3.13 Type E (Section 6): implementation, checked against the reference of spec/07 (2026-11-27)

Implemented in `include/choi/type_cd.hpp` (`TypeE`) on the engine of 3.12.

**Readings.**
- u is the top side contact. The bottom-left corner is on an oblique edge e_l of S_theta(u)
  and the bottom-right corner on an oblique edge e_r of S_{theta+pi/2}(u), with the bottom
  side between them at height B.
- The rectangle lies in P exactly when each corner lies on its staircase's oblique segment
  (the low one right of its step's upper end and above its lower end; the right one above
  its lower end and left of its upper end). This is what the paper's
  "lambda-bar(delta-bar(p)) in ob(t, v) or lambda-bar(q) in ob(t, v)" expresses.

The subtypes:
- E1: for a fixed theta the area (T - B)(x_r(B) - x_l(B)) is a quadratic in B (Fig. 9(a),
  "|rx| = |ur| sin(beta + theta) / (2 sin theta)"). Its maximiser B = (k T - c_0) / (2k),
  with k = dx_r/dy - dx_l/dy and c_0 the width at B = 0, is a maximum when k > 0, and k > 0
  is a condition of the family. When the optimum is off the segments, a corner is at a
  vertex: E1 with a corner on an extremal vertex of either staircase (the same rule as for
  B3 and C1).
- E2: another side contact p on the left (B at delta-bar(p) on e_l) or v on the right (B at
  the point of e_r below v). An edge incident to the contact is excluded (the contact would
  be at the corner).
- E3: the left side through eta-bar(u) when e_l is the oblique edge of the first step of
  S_theta(u) ("the step incident to eta-bar(u)"), or the mirror case at lambda-bar(u). An
  oblique edge that holds the foot itself is excluded.
- E is its own mirror image: all placements are taken at u.

The paper's case (2) events ("lambda-bar(q) meets delta-bar(t) on an edge", found on v's
double staircase and inserted into u's queue) are where a corner reaches the end of its
segment. Here they are roots of the corner conditions, found in each window.

**Check so far** (`test_type_cd`, the self-check of 3.12): on 6 polygons, 5,370 C, D and E
maxima (E1 4,450, E2 146, E3 202) are all rectangles in P with u on the top side, area
verified.

**Against the reference** (spec/07 7.3, the same comparison as 3.12): every E reference
maximum is found and nothing else is reported: E1 43, E2 9, E3 26 rectangles, on the same
three polygons.

## 3.14 Assembly, and a comparison with ProjectMIR's recorded results (2026-11-27)

`include/choi/largest.hpp` (`largest_by_type`) runs types A, B1-B3, C, D and E, with types B2,
B3 and C also on the mirror image of P, and returns the exact largest area per type. Type F is
not included yet.

**Comparison with ProjectMIR.** ProjectMIR's recorded runs give its exact solver's
largest rectangle (area rounded to double, and its type) for each case of its corpus
(`corpus.json` and `combined.jsonl`, not public).
`tools/compare_projectmir_results.py` writes the corpus rings and compares those records with
`experiment_largest`, without running ProjectMIR again:
- where ProjectMIR's largest is of type A to E, our largest over A to E must equal it;
- where it is of type F, ours must not exceed it.

Of 27 cases:
- 2 have collinear vertices (out of scope);
- 2 have no recorded exact result;
- the other 23 all agree to 1e-12 relative where ProjectMIR's optimum is of type A to E,
  and ours is below every type F optimum (after the library fix below).

**Removable singularities (found by this comparison).**
- Axis-aligned floor plans failed at first: ours was smaller in 11 of 22 cases.
- Their optimum is axis-aligned. It is the closed end of a family's interval, at theta = 0
  or a multiple of pi/2: an end of I, since every reflex vertex of an axis-aligned polygon
  has a right interior angle.
- There a side written as a composition, for example the x on edge e of the point of e at
  lambda-bar's x, is 0/0 because e is horizontal. The engine skipped that end as undefined.
- Sides and areas are now reduced by the gcd of numerator and denominator
  (`reduced`, families.hpp), and the endpoint is reported.
- On G1-03-L the optimum is then found as E3 (corners on the left wall, the bottom edge and
  the right wall, with the top through u), equal to ProjectMIR's (which files it as C).
- Many axis-aligned optima are reported here as E3 and by ProjectMIR as B or C. At such an
  optimum the rectangle satisfies several types at once; the comparison is by area.

**pedestrian-ray-shooting: a visibility failure in general position, fixed upstream.**
Corpus case G2-random5-s100 (5 vertices, no three collinear) made `visibility_from_vertex`
throw "RIGHT at the last vertex" for vertex 4.
- Cause: Joe and Simpson's step V3 (the top stack edge crossing the ray z v_n) was checked
  only after a step, never on the initial stack. A convex viewpoint whose interior angle is
  smaller than the angle of v_1 was therefore mishandled.
- Fixed in pedestrian-ray-shooting 1048308 (pushed), with regression cases.
- On 1,801 small random polygons the old code threw on 0.6% of viewpoints, always as an
  exception, never as a wrong polygon.
- With the fix, all 23 in-scope corpus cases with records agree with ProjectMIR
  (G2-random5-s100: 29.8133, type C there, D here).

**Assembly after merging type F.** `largest_by_type` evaluates F with the ray shooter
used for A. The corpus comparison now requires agreement with the recorded double area
for all types, and also checks the F result itself for the five recorded F optima.
All 23 cases with records pass. CTest runs polygon 3 of `test_type_f` (`7 3`),
which passed 2,049 checks in 41 s. The type F feasibility cost is recorded in spec/06 6.2.

## 3.15 B2 and B3 on the shared family engine (2026-11-27)

B2 and B3 now supply sides and sign conditions to `FamilyEngine`, which reduces the
rational sides and area as in 3.14. B2 keeps the interval key of its previous implementation
(placement, contacts, and the features used in its conditions). B3 keeps its determining
set and shape as the interval key, so changes to the steps around them join across windows.
The public B2 and B3 results keep their original fields.

An exact comparison against the previous implementations on four polygons and their
mirrors passed all 38 rotations (88 B2 and 242 B3 maxima). It compared contacts, full
angles, areas and endpoint flags. The default `test_type_b2` and `test_type_b3` runs
also passed against the brute-force reference. Candidate enumeration still follows 3.10
and 3.11.

## 3.16 Incremental family detection (2026-11-27)

### Shared sweep and B2

`FamilyEngine` associates each candidate with the staircase features that generated it.
Each candidate has a queue entry for its next condition root or chart boundary. Exact
one-sided signs decide feasibility just after each event. All staircase changes and
condition roots at one angle are applied together. An interval for a family id stays open
while any of its candidates remains feasible, and both modes use the same rule for
maxima on the closed interval.

B2 tracks the bottom contact on the low staircase (kinds 0 and 2) or the right staircase
(kind 1). Its own step changes, a popped height alignment, and opposite step changes
spanning its height can all change its candidate. The opposite steps are queried by
height range in either direction. This handles changes at the current top contact,
including those Section 4.5 delegates to another rotation. The corner conditions
remain those of 3.10.

Beyond maintaining the staircases, a batch costs O((r + h + p + c) log n), with r changed
steps, h contacts returned by the range queries (including repeats), p popped pairs,
and c condition events. The sweep uses O(n) active B2 candidates and O(n) queue space.
The tree and queue updates and the height lookups can cost O(log n) per regenerated
candidate, so this does not give the O(1) work per candidate change target.

The default `test_type_b2` compares the full maxima exactly on 22 rotations and matches
all nine brute-force maxima. With condition events disabled, the two modes disagree on
polygon 1, mirrored, u = 2, and a brute-force maximum is missed (2 failed checks).

### B3

A midpoint is anchored to its low oblique step, and a vertex corner to its low extremal
vertex. Each is paired with a step ending at a right tip. When a step or corner becomes
available, the sweep pairs that item with the current opposite items. It removes pairs
incident to a lost or changed item. The conditions of 3.11 already contain the height
alignments, so the condition queue handles them without re-pairing at popped alignments.

One changed item can require an O(n) scan and O(n) pair registrations. With O(n^2)
step changes over the rotation, this gives an O(n^3 log n) upper bound per top contact
and O(n^2) live pairs, excluding output storage. The paper's Section 4.6 instead
examines each determining set directly and uses the event map to test relevant
orientations in O(log n).

The default `test_type_b3` compares the two modes exactly on 14 rotations and matches
all 20 brute-force maxima. Suppressing new vertex-corner pairs gives five exact
disagreements and misses one brute-force maximum.

### C

Every family depends on the last step of the right staircase. Otherwise, C1 to C3 on
the low staircase are regenerated only for changed oblique steps and extremal vertices.
For C3 with the right bottom contact, a low step changing at that contact's height or a
popped alignment with a low extremal vertex can change which low step supplies the oblique
edge. The conditions of 3.12 are unchanged.

A change to the last right step can require O(n) family registrations. Section 5.1
delegates some of these to other rotations. Handling all of them with u on top gives
O(n^3 log n) per top contact as an upper bound, with O(n) active candidates.

On the three default polygons, the exact modes agree across 22 rotations, and all 61
reported configurations pass the independent feasibility check. Ignoring changes to the
last right step produces exact disagreements and false rectangles (44 failed checks).

### D

D uses only the first low step and last right step, as in 3.12. A change to either
regenerates the constant number of candidates. The conditions also give the tip
height alignments as roots, so these alignments need no separate regeneration.
Beyond staircase maintenance, a batch takes O(r) to inspect r changed steps and
O(1) per regenerated candidate or condition event. The D candidate state has
constant size.

On the three default polygons, the exact modes agree on 45 maxima, all verified
independently as rectangles in P. Ignoring first low step changes causes 23 failed
checks, including exact mode disagreements.

### E

Each E family is anchored to its two staircase items: two oblique steps, or one
oblique step and one extremal vertex. A changed item is paired with the current
items on the other staircase. A pair touched on both sides is regenerated once.
The corner conditions of 3.13 give the exact crossing angles from the pair itself,
including the paper's case (2) events. They are queued locally at u.

Both modes now enumerate each extremal vertex as the lower end of its incoming
step. The previous recompute generator visited each vertex twice, which sent
duplicate intervals to the merge routine and created artificial endpoints at
staircase events inside feasible intervals. The old code reported 1,029 maxima on
the three default polygons. One old-only E1 endpoint is on polygon 0 at u = 2,
id {51, 1, 5, 14}, chart 1, t about 5.68354. The corrected modes both report 202
maxima, verified independently as rectangles in P. All 11 rotations agree
exactly. Suppressing pairing from changed right items breaks all 11 comparisons.

There can be O(n) pair registrations per changed item and O(n^2) live pairs.
The incremental scan and queue operations give an O(n^3 log n) upper bound per
top contact, excluding output storage. Section 6 attains its smaller bound by
enumerating intersecting oblique segments through routed events.

**Combined verification.** All 16 CTest targets passed in one serial run (502 s).
The ProjectMIR comparison passed all 23 cases with records, including the five
stored type F optima. The printed per-type areas across all 25 in-scope rings
agree with the type F merge baseline. The output-file timestamps span about
447 s for the final corpus run and 141 s for the baseline run.

## 3.17 Assembly measurements and irrelevant alignments

`experiment_assembly <rings.txt> both` profiles the same 25 in-scope rings and
reports original and mirror passes separately. Its timers use `steady_clock`.
The event count includes popped staircase candidates and alignment candidates in
B through E. F reports its accepted events and counts its boundary-condition
roots and feasibility checks. The low, right and pair columns count distinct contacts
marked per batch for B1/B2 and families generated by each source for B3/C/D/E.
Sources can overlap. Fan-out counts distinct supports invalidated by their anchors
in one batch. Queue cuts include chart joins. Root counts precede chart filtering.
The complete per-type counts and phase timings are in [assembly_profile.csv](assembly_profile.csv).

Both full profiles used a Release build with MSYS2 MinGW and ran serially. Times are in seconds.

| Type | Original incremental | Original recompute | Patched incremental | Patched recompute |
|---|---:|---:|---:|---:|
| A | 0.01 | 0.01 | 0.01 | 0.04 |
| B1 | 1.31 | 1.22 | 2.70 | 3.29 |
| B2 | 1.43 | 1.34 | 2.99 | 3.52 |
| B2 mirror | 1.38 | 1.30 | 2.87 | 3.38 |
| B3 | 1.71 | 2.36 | 3.92 | 6.01 |
| B3 mirror | 1.71 | 2.34 | 4.05 | 5.78 |
| C | 2.16 | 2.80 | 4.62 | 7.01 |
| C mirror | 2.15 | 2.81 | 4.52 | 7.08 |
| D | 1.70 | 1.80 | 3.63 | 4.86 |
| E | 3.90 | 6.28 | 9.05 | 14.92 |
| F | 86.12 | 81.66 | 129.06 | 212.40 |
| Shared setup | 7.48 | 7.31 | 18.96 | 19.38 |
| All 25 rings | 111.07 | 111.23 | 186.40 | 287.65 |

A and F use the same solver in both passes. F took 129.06 s and 212.40 s in the
two patched passes with the same 16,175 determining sets, 308,076 boundary-root
isolations, and 202,292 feasibility checks. The shared setup also varied between
profiles. The 447 s vs 141 s timestamp estimates did not reproduce in the first
direct measurements. A PowerShell stopwatch around `experiment_largest` measured
112.83 s on merge baseline `94b6e3c` in a detached temporary worktree and 106.79 s
on the original incremental build `72f63dd`, with identical corpus output. A later
unpinned run of the patched production executable took 470.17 s. Two unchanged
test binaries also slowed across sessions. `test_event_catalogue` went from 61.00 s
to 250.16 s and `test_maintained_staircase` from 59.74 s to 283.57 s.

In the first profile, B1 and B2 spent about 0.09 s more per pass in incremental
mode. B3, C, D, and E already saved work. E isolated 15,970 condition polynomials
incrementally and 38,110 in recompute mode. At a fixed staircase, an alignment can
affect an opposite height lookup only when both vertices are extremal on opposite
sides. The sweep now skips candidate updates when the batch has neither that
alignment nor any step change. Condition roots due at the orientation still run.
B1 uses its incoming-step index before doing a height lookup. B2 checks eligibility
before looking up the opposite step.

B1 pair marks fell from 1,532 to 21 and total candidate checks from 1,904 to 397.
B2 pair marks fell from 347 to 85 across both passes, and root isolations fell from
283 to 246. Back-to-back original/patched/patched/original type-only runs put
B1 incremental at 1.22 to 1.25 s before and 1.21 to 1.22 s after. B2 incremental
was 2.60 to 2.61 s before and 2.60 to 2.70 s after across both passes. Its 1,432
step-triggered marks remain. B2 showed fewer evaluations without a reproducible
wall-time improvement on this corpus. Across B1 through E including mirrors, the
patched sweeps took 38.35 s incrementally and 55.82 s with full recomputation.

A final production control pinned each process to logical CPU 8, a performance core,
and timed `experiment_largest` on the same ring file with a stopwatch. In run order,
the saved original took 226.79 s, the patch 106.04 s, and the saved merge baseline
113.61 s. All printed per-type results agreed on all 25 rings. The patch met the
141 s target in this control. The original executable itself spanned 106.79 to
226.79 s, so these timings cannot attribute the historical 306 s gap to a source
in the sweep. The B3, C and E complexity gaps from 3.16 remain open.

All 16 default CTest targets passed serially in 1,085.99 s. The corpus comparison
matched all 23 recorded cases, including all five F optima. Local mutations
suppressed one update source each for B1, B2, B3, C, D and E. The unchanged tests detected
5, 1, 2, 8, 4 and 4 exact mode disagreements respectively.

## 3.18 Journal bounds and work per rotation

Page and lemma numbers here refer to Choi, Lee and Ahn, *Maximum-area and
maximum-perimeter rectangles in polygons*, Computational Geometry 94 (2021),
101710. The inventory in spec/02 uses the arXiv numbering. Let n be the vertex
count and k the reflex vertex count. A determining set (DS) specifies contacts.
A breaking configuration (BC) adds a contact. The paper classifies BCs up to
symmetry and duplication (p. 5, Lemma 3 and Fig. 2). The exact mode tests also
compare the contacts, orientation, area and endpoint flag for each fixed top u.

| Type | Work the journal counts | Argument and location |
|---|---|---|
| B3 | For fixed u, at most n(k−1) edge/other-reflex-vertex pairs and O(1) candidate orientations per pair. Two searches bracketing a local maximum and a constant number of boundary tests cost O(log n) per pair. | §4.6, p. 11, Lemma 14. The bottom-left corner is the midpoint of the two line intersections, clamped to the edge. The text argues that this gives O(1) extrema. It searches C(u,v) for top-right containment, then checks the entire boundary. There is no per-staircase-event update rule for B3 in this section. |
| C | O(n²) events per u. Cases 1, 3 and 4 yield O(1) DSs/BCs per event. Case 2 allows O(n) steps at each of O(n) rightward ray events. Each DS/BC yields O(1) candidates, with O(log n) including feasibility. | §5.1, pp. 11–12 and Lemmas 15–16, p. 13. Case 3 uses the low step at the height of the right tip. The text assigns the other O(n) potentially affected low steps to rotations at p or q. It gives the geometric correspondence but no procedure for returning their records under the original top u. |
| D | The same O(n²) events per u and O(log n) per DS/BC. Only the two end steps, their feet and tip alignments enter the enumeration. | §5.2, p. 13, Lemmas 15–16. The text assigns the D1 breaking configuration with the extra bottom-right corner contact to E3. |
| E | O(1) local maxima per event, O(log n) for its possible interval and containment. Case 2 has O(kn²) events **over all tops**. | §6, pp. 13–14, Lemmas 17–18. Case 1 uses the opposite oblique segment reached by a tip's horizontal ray. Case 2 corresponds to a step event at another reflex vertex, rotated by a quarter turn. The paper inserts it into the receiving queue and searches the sorted L lists for interval limits. It states the aggregate insertion bound without specifying the lookup that identifies the receiving top(s). |

Lemmas 7–10 (pp. 8–9) count O(n²) staircase events per top, including O(n)
ray events. One ray event can account for O(n) individual shifts. Lemma 11
(p. 10) includes the double staircase and its queue. The published bound for
B3, C, D and E is O(kn² log n) time and O(kn²) space. Section 8 (p. 16) combines
this with type F. Theorem 1 (p. 17) gives O(n³ log n) time and O(kn² + n)
space for one largest rectangle. These claims concern operation counts.

### B3 endpoint missing from the published search

`experiment_type_bounds star 12 201 witness` reproduces an endpoint on the
second default polygon of `test_type_b3`, in its original orientation. The
top is vertex 3, the right contact is vertex 0, and the bottom-left midpoint
is strictly inside edge 9. At chart 0, t ≈ 0.784204768064571, the bottom-right
corner reaches edge 10. The exact area is approximately 0.276649657834557.
The recompute solver and the independent polygon-boundary reference agree on
the exact angle, area and endpoint flag. The experiment uses exact predicates
for each of the following observations.

* The angle lies inside the tangent interval, the area derivative is positive,
  and the midpoint stays on edge 9 in a neighbourhood of the angle.
* The rectangle is feasible and its top-right corner is strictly interior.
  Neither ordered C list for vertices 3 and 0 has this angle, even allowing
  quarter-turn shifts. The two staircases have no queued event at the angle.

So the angle is neither a local extremum of the unconstrained shape area
nor an endpoint of top-right containment, and the paper's B3 search does not
return it.

**Reading: a hand-over to E2, not a gap.** At that angle the rectangle has a
fourth contact: the bottom-right corner on edge 10. Its contacts (top side u,
right side v, bottom-left corner on edge 9, bottom-right corner on edge 10) are
a determining set of type E2 (3.13). This is a breaking configuration of B3
(Lemma 3): if the rectangle at that angle were the largest in P, it would also be
a local maximum of the E2 family through it, since the E2 rectangles near it are
rectangles in P. So type E reports it, and B3 need not. The paper's binary search
on C(u, v) only handles the end of the B3 interval caused by B3's own moving
corner (top-right); the ends caused by the other corners are left to the types
with those extra contacts. This is the same delegation as the B1 pinwheel ends
(3.9). The exact per-DS comparison in `test_type_b3` is stricter than the paper
needs: it asks B3 to report every one-sided end of its own interval.

Check: `TypeE` at u = 3 on this polygon reports the E2 family with the same four
contacts (id 52 1 0 9 10: right side 0, corners on edges 9 and 10) with its
largest rectangle at chart 0, t ~ 1.18599542566582, area ~ 0.462961063290545,
larger than the witness's 0.276649657834557. So the witness is not the largest
rectangle with these contacts.

Confirmed by the C/D/E reference (spec/07 7.3, `check_e2_witness`): it finds this E2
family feasible in chart 0 on the open interval t in (0.60661, 1.18600), which contains
the witness angle, and on no other chart; its only local maximum is that interval's end,
matching TypeE. At a rational t rounding 0.784204768064571 both the reference and its
independent check accept the E2 rectangle, with area 0.276649657834556 against the B3
endpoint's 0.276649657834557 (the difference is from rounding t). So the B3 end at the
witness angle is the E2 rectangle, and the hand-over reading holds for this case.

**Measured work** (`experiment_type_bounds star N 201 all`, every eligible top u,
per-top averages; "pairs" counts pairing attempts at structural updates, "peak"
the largest batch at one angle):

| n | k | B3 pairs | B3 peak | E pairs | E peak | C full rescans at ray events / at other events |
|---|---|---|---|---|---|---|
| 16 | 5 | 59 | 14 | 97 | 20 | 13 / 15 (all tops) |
| 32 | 12 | 111 | 16 | 108 | 17 | 48 / 51 |
| 64 | 29 | 177 | 35 | 175 | 38 | 143 / 175 |

On these inputs the totals are far below the paper's per-top bounds (n(k-1) =
1792 B3 pairs at n = 64). The worst case is not: one structural change can pair
with O(n) opposite items, at each of O(n^2) events, so O(n^3) per top for B3 and
E. C's full rescans at ray events are allowed by the paper (case 2, O(n) at each
of O(n) ray events). Its rescans at other changes of the last right step (case
3) are not: the paper takes O(1) DSs there and leaves the other O(n) to the
rotations at p or q.

## 3.19 Type B3 by the paper's per-pair procedure (2026-11-27)

`include/choi/type_b3.hpp` (`TypeB3`) now follows Section 4.6 and Lemma 14 literally; the
earlier sweep (3.11, 3.15, 3.16) is kept as `TypeB3Sweep` in `type_b.hpp` for measurements
and cross-checks. `largest_by_type` uses `TypeB3`. For the fixed top u and every pair (e, v),
v a reflex vertex seen from u:

1. **Theta_Z.** Gamma_theta(Z) has its bottom-left corner at the midpoint of pq, clamped to
   e. Its area is piecewise (midpoint, first endpoint, second endpoint). At a switch the
   corner is on both pieces, and the largest value of a quadratic over a segment changes
   continuously with a continuous derivative, so the local maxima in I are the critical
   points of the active piece where the derivative goes from positive to negative (taken
   from the piece active just before and just after the point).
2. **The top-right corner.** If (v_x, u_y) is contained at theta_Z (the top side from u and
   the right side from v reach it: two ray shots), theta_Z is kept. Otherwise the paper's
   theta_1 <= theta_Z <= theta_2, the closest orientations at which the corner meets the
   boundary, by binary search on the event map. The corner of (u, v) is the step corner of
   C(v, u) a half turn later. Checked on `star(12, 201, 0.05)`: for u = 3, v = 0 the corner
   meets edge 2 at theta ~ 1.04442 by direct computation, and C(0, 3) lists edge 2 at
   4.18601 = 1.04442 + pi. For v = 9 the edge 11 crossing at 5.90556 is C(9, 3)'s 2.76396 + pi.
   The direct computation also finds edge 0 at 6.0578, which C(9, 3) does not list. Before
   it, C(9, 3) has the vertex entry 0 at 2.84097 + pi = 5.98256, where the right side from v
   stops reaching the corner. So the list holds the changes of the corner's containment.
3. **Containment.** Each kept orientation is checked exactly: positive sides, the side
   contacts strictly inside their sides, then six shots with coordinates in Q(t)
   (`prs::FieldRayShooter`): from u along the top side both ways, from v along the right
   side both ways, from c along the bottom and left sides. P is simple, so a rectangle whose
   boundary lies in P lies in P.

Work per top: at most n k pairs, O(1) fixed-degree root isolations per pair and chart, at
most three checks per theta_Z, each O(log n) shots. This is Lemma 14's O(nk log n) per top.

**What it reports, and the test.** The procedure reports the local maxima of the clamped
area function and the corner ends theta_1, theta_2. It does not report ends caused by the
other corners or by the side contacts: those are breaking configurations of other types
(3.18). `test_type_b3` now requires every interior reference maximum of the clamped
function (the midpoint shape, or an endpoint shape where the midpoint lies off e beyond
that endpoint), and counts the rest:

| Polygons | Reference maxima | Required | Required found | Ends also found | Ends not reported | Endpoint-shape maxima off the clamped function | Corner ends beyond the reference | Failures |
|---|---|---|---|---|---|---|---|---|
| 2 (default) | 20 | 3 | 3 | 2 | 15 | 0 | 0 | 0 |
| 8 | 255 | 41 | 41 | 13 | 198 | 3 | 8 | 0 |

Every reported rectangle's area is checked against the reference's area function at its
orientation. A reported rectangle not in the reference must be a corner end; all 8 are.
On the 8 polygons: 8,480 pairs, 3,847 theta_Z, 2,535 corner searches, 2,729 containment
checks, 6,920 shots, at most 16 triangles crossed by one shot.

**Cross-check with the sweep** (12 more polygons: stars with 10 to 18 points and notched
squares, no reference): of 71 interior vertex-corner maxima of `TypeB3Sweep`, `TypeB3`
reports 67. In the other 4 the midpoint is not off e beyond the corner vertex for either of
its edges, so the corner can slide along e to a larger rectangle: not LMRs.

**Not covered.** No polygon in either set has an interior maximum of the midpoint shape:
they occur only as interval ends. So a fault confined to the midpoint piece of step 1 would
not be caught by these tests. Disabling the endpoint pieces is caught (3 required maxima
missed on the default polygons).

**Why no interior midpoint maximum appears (review 3).** Codex's review 3 gave a derivation
that an interior stationary point of the midpoint piece, with both side contacts strictly
inside their sides, is a strict minimum. Translate the bottom-left corner to the origin and
scale the width to 1; let the height be r > 0 and the contacts u = (a, r), v = (1, b) with
0 < a < 1 and 0 < b < r. With t = tan(theta - theta_0) the midpoint area is
N(t)^2 / (4 (1 - rt)(r + t)(1 + t^2)), N(t) = (1 + bt)(-r - t) - (r - at)(1 - rt). The
derivative of log area at t = 0 is (br - a)/r, so stationarity forces a = br, and then the
second derivative of log area is 2b(r + 1/r) + (r - 1/r)^2 / 2 > 0. The algebra from the
formula on was checked with SymPy (2026-11-28); the setup is the review's. So the midpoint
piece contributes only interval ends and switches between pieces, which the tests cover, and
the "Not covered" gap above is not a gap in the maxima. The ends where a second vertex
reaches the top or right side are reported since 3.31.

**Midpoint maxima, searched for (evidence, not a proof).** 22 more polygons (stars with 8 to
16 points and varying spikiness, combs, spirals, notched squares; lattices and histograms
skipped, they have collinear vertices), both placements, sweep solver: 0 interior midpoint
maxima, 158 midpoint interval ends. `tools/b3_midpoint_search.py` drops the polygon
entirely: u = (0, 1), a random right contact v and a random line l, 20,000 configurations at
4000 orientations each. With u and v strictly inside their sides (the contact conditions)
it finds no interior maximum. Without those two conditions it finds them (for example
v ~ (0.286, -0.754), l through (-0.099, -1.198) with direction (-0.132, 0.991), maximum at
theta ~ 5.686). So the contact conditions appear to exclude interior maxima of the midpoint
shape, as the pinwheel argument does for B1 (3.9). If that holds, the midpoint piece only
ever matters at interval ends, and there is no interior case for a test to miss. It is not
proved here.

**Assembly.** `tools/compare_projectmir_results.py`: 23 cases compared, 0 failing (the
corpus run took 136 s).

## 3.20 Type C: the paper's possibly feasible intervals and a containment check (2026-11-27)

`TypeC` (`type_cd.hpp`) followed 3.12 with one extra condition per family: the right half
(the bottom-right corner and the right side below lambda-bar(u)) checked against the last
step of S_{theta+pi/2}(u). So every family depended on that step, and every change of it
regenerated all O(n) families (3.18: 175 such rescans at n = 64, besides the 143 at ray
events).

The paper (Section 5.1) instead takes for each DS a possibly feasible interval and checks
each candidate in O(log n) (Lemmas 15 and 16); at a step event of the step incident to
lambda-bar(u) (its case (3)) it considers O(1) DSs. Now:
- the families' conditions are those of the bottom-left corner on S_theta(u) only;
- every reported maximum is checked exactly by `RectangleContainment`
  (`include/choi/containment.hpp`): five ray shots in Q(t) along the four sides, from u,
  from lambda-bar(u) on its edge and from the bottom-left corner on its edge or vertex;
- at a ray event (the edge holding lambda-bar(u) changes) all families are regenerated, as
  the paper allows; at any other change of the last right step only C3 with the bottom
  contact v (that step's lower end) is regenerated.

An interval end caused by the right half is no longer reported: the rectangle there has an
extra contact (the bottom-right corner or the bottom side on the right staircase), a
breaking configuration of another type, as for B3 (3.19).

**Evidence.**
- `experiment_type_bounds star N 201 all`, C, totals over every top: full rescans at ray
  events / at other changes: n = 16: 13 / 0, n = 32: 48 / 0, n = 64: 143 / 0 (before: 13 / 15,
  48 / 51, 143 / 175).
- `test_cde_vs_reference` (3 polygons): 134 reference rectangles, 130 reported, all matched
  exactly; the 4 others are reference interval ends of C1 with an extra contact (a vertex
  or an edge), counted as hand-overs; no production end outside the reference; no misses.
- `test_type_cd`: 0 failures (incremental and recomputed modes equal).
- Mutations: skipping the O(1) regeneration at a last-step change gives 2 mode
  disagreements in `test_type_cd` (the reference comparison does not see it: E reports the
  same rectangles); skipping the containment check gives 279 failures in `test_type_cd` and
  108 production ends outside the reference in `test_cde_vs_reference`.
- Corpus: 23 cases compared, 0 failing. Per polygon, C's own best area is unchanged on 6
  cases, lower on 4 and absent on 4 (ends now left to other types; the overall largest is
  unchanged), and higher on 1, G3-L20 (no recorded result): 464.28 against 460.90. That
  rectangle, from the mirror pass at theta = pi, is [1.9, 33.7] x [0, 14.6] in P's
  coordinates, which lies in the closed polygon (checked against its vertices by hand; its
  top-left corner is the vertex (1.9, 14.6)). It is an interval end the earlier condition
  excluded. G3-L20's largest rectangle (508.95, B2 and E) is unchanged.

## 3.21 The rectangle in the result, and a benchmark harness (2026-11-27)

`largest_rectangles_by_type(P, seconds)` and `largest_rectangle(P)` (`largest.hpp`) return a
`Rectangle`: the type, the exact area and the four corners in P's coordinates, exact and
counterclockwise. Each solver's maximum carries its box [L, R] x [B, T] in the rotated axes
(field values at the maximum's angle). The corners are mapped back by x = (X - tY)/(1 + t^2),
y = (Y + tX)/(1 + t^2), then the quarter turns; a rectangle from the mirror pass maps x to -x
and swaps corners 1 and 3 to stay counterclockwise. Corners are computed only for a new best.
With `seconds`, the time per type and for the shared setup is added to the map.

**Evidence.**
- `test_largest` checks each type's best rectangle in floating point, independently of the
  solvers: perpendicular sides, equal opposite sides, counterclockwise order, the reported
  area, the centre inside P, and no edge of P meeting the rectangle shrunk by 1e-7. 4
  polygons (notched, star, comb, spiral): 148 checks, 0 failures; the suite runs 2 (102
  checks, 0 failures).
- Mutation: dropping the corner swap for mirrored rectangles gives 4 failures.
- After the change: `test_b_reference` and `test_type_f` 0 failures; the corpus comparison
  23 cases, 0 failing.

**Benchmark.** `choi_benchmark <rings> [repeats]` (not in the suite) writes one CSV row per
polygon and part (a type, "setup", "total"), with the minimum time over the repeats and the
rectangle. `tools/benchmark.py` generates random star polygons (one vertex in each of n
equal sectors, so simple), runs the benchmark, summarises medians per family and n, and
joins the totals with the recorded corpus results. On the 23 recorded cases, every area
agrees to 1e-12 relative. Type F takes most of the time: 1.41 of 1.75 s at n = 8, 24.9 of
36.4 s at n = 20 (G3-L20; one run, timings on this machine vary by up to 4x).

## 3.22 largest() on several threads (issue #7, 2026-11-28)

`largest(P, stats, threads)` (largest.hpp, with `parallel.hpp`) runs the pruned solver of
spec/08 on `threads` threads (default 1; 0: all hardware threads). The design is
spec/parallelisation_design.md.

**What runs in parallel.**
- The event maps of P and of its mirror image: each map's visibility polygons, C lists
  and L lists are built per vertex (or vertex pair) on all threads (`EventMap(P,
  threads)`).
- Types A to E: one task per pass, top vertex u and kind (B1; the shared rotation of B2,
  C, D and E; B3), on a pool with dynamic scheduling. With several threads the shared
  rotations start first. Type F's DSs are generated as one more task meanwhile.
- Type F's best-first evaluation (`TypeF::run_parallel`), and the DS bounds it sorts by.

**Why the answer does not depend on the threads.**
- Each task stores what it finds under its own index. The results are combined afterwards
  in the serial order, with the serial rule (a larger area, or an equal area of an
  earlier type, replaces the best); F's candidates come back in its serial loop's order.
- Pruning reads a per-thread copy of the running best (`Incumbent`, the per-thread
  `area_floor()`). A copy may be lower than a serial run's, so a thread may prune less,
  never more. Pruning removes only areas strictly below an area already found, so every
  rectangle of the final area survives in every schedule, and the serial combination picks
  the same one.
- Shared state: the roots memo (algebraic.hpp) is locked, holding only a pointer under the
  lock; F's counters and rectangle cache are per worker. `RealRoot` copies are deep, and
  FLINT reads its `const` inputs only, so shared roots and field records are read safely.
  No other mutable static state was found in this library or in pedestrian-ray-shooting.
- One thread runs the tasks in the serial order with the serial pruning; only
  `LargestStats` (how much F evaluated and pruned) may differ between thread counts.

**Evidence.**
- Full suite: 21 of 21 tests pass (569 s serially); corpus comparison 23 cases, 0 failing;
  `CHOI_LARGEST_MODE=check` with 6 threads gives the same area, type and corners as
  `largest_rectangle` on all 25 rings.
- `test_parallel` (in the suite): on 8 polygons (notched, star, comb, spiral), 1, 3 and 6
  threads (6 twice) give the same type, exact area and exact corners, and the area and
  type equal `largest_rectangle`'s: 72 checks, 0 failures. Also with 8 threads on 4
  polygons: 36 checks, 0 failures.
- Corpus (25 rings, `experiment_largest` with `CHOI_LARGEST_MODE=fast`): the output with 4,
  6 and 8 threads is byte-identical to 1 thread's.
- `choi_benchmark <rings> 1 <threads>` on the 23 recorded corpus cases: every rectangle
  column identical between 1 and 6 threads; all 23 agree with the recorded results.

**Times** (i7-1280P laptop: 6 performance cores with 2 threads each, 8 efficiency cores;
one run each):
- Corpus, sum over the 25 rings: 21.7 s with 1 thread, 11.0 s with 4, 9.9 s with 6, 9.7 s
  with 8 (2.2x). Many corpus rings are small, so setup and the serial combination weigh.
- G3-L20 (n = 20): 7.7 s with 1 thread, 2.3 s with 4.
- On G3-L20 the A-to-E tasks add up to 4.5 s run serially, 4.3 s with 2 threads, 5.3 s
  with 4 and 11.6 s with 8: each task runs slower when more run at once. That is the
  hardware (the efficiency cores, and a lower clock when all cores are busy), not a lock:
  with 2 threads there is no slowdown. So the best thread count on this machine is about
  4 to 6, and a desktop or server processor should scale further.

**Not parallel.** The full solver (`largest_rectangles_by_type`, used by the tests and for
per-type results) still runs serially; parallelising it would speed up the suite (#8).

## 3.23 Exact ties: every largest rectangle, in a canonical order (issue #6, 2026-11-28)

When several rectangles have exactly the largest area, the result no longer depends on the
order in which they are found.
- `largest_rectangles(P)` (full solver) and `largest_all(P, stats, threads)` (pruned) return
  every largest rectangle, each once, in canonical order. `largest_rectangle(P)` and
  `largest(P, ...)` return the first. `largest_rectangles_by_type_all` gives every largest
  rectangle of each type, and `largest_rectangles_by_type` the first of each.
- **Canonical form:** the corners counterclockwise from the lowest corner (of two lowest, the
  left one, when the sides are axis-parallel). **Canonical order:** lexicographic in the
  canonical corners (x0, y0, ..., x3, y3). Both use exact comparisons only, no arithmetic.
  Sorting by orientation first, as the issue proposed, would need exact products of corner
  coordinates; the corners alone already give a total order.
- **One rectangle, several reports.** The same rectangle is often reported more than once: by
  several types at a breaking configuration, by the labellings of an F2 rectangle, by the
  mirror pass, or several times by one type (B1 reported one rectangle four times on
  `mirror_star(6, 805)`). Reports with equal canonical corners are merged, keeping the
  earliest type in the order A, B1, ..., F. This replaces the earlier rule (the first type,
  in that order, among those that reach the largest area): the type is now that of the first
  rectangle in canonical order.
- **Why pruning keeps every tie.** The pruned solver removes only areas strictly below an area
  already found (spec/08 8.7), so every rectangle of the final area survives, whatever the
  order or the number of threads.
- **Caveat.** "Every" means every reported optimal configuration. A rectangle that could slide
  without changing its area (excluded by general position) would be reported at the ends of
  the slide only.

**Evidence.**
- `test_ties` (in the suite): 6 polygons symmetric about the x-axis (`mirror_star`, dyadic
  coordinates so that the mirror image is exact). Two have two tied largest rectangles (types
  F and F, and C and C), each the other's mirror image. On all 6: the list is of one area,
  strictly increasing in canonical order, in canonical form, closed under the mirror image,
  and equal (types, areas, corners) for the full solver and the pruned one with 1 and 4
  threads; `largest_rectangle` and `largest` are its first entry. 57 checks, 0 failures.
- Mutation: without the merging of equal corners, 20 failures (duplicates, for example B1's
  four reports of one rectangle).
- Full suite: 22 of 22 tests pass; corpus comparison 23 cases, 0 failing;
  `CHOI_LARGEST_MODE=check` with 6 threads: the same area, type and corners as
  `largest_rectangle` on all 25 rings.

## 3.24 B1 on the shared rotation (issue #5, 2026-11-28)

The paper detects B1, B2, C, D and E at the events of one queue per reflex vertex u
(Sections 4.2 to 6). `FamilyEngine::run_shared` already ran B2, C, D and E on one rotation
of u's double staircase (spec/08 8.6); B1 still drove a rotation of its own. Now B1 listens
to the shared rotation, keeping its own procedure (spec/03 3.9):
- `TypeB1`'s sweep is split into hooks (`RotationListener`, families.hpp): start, its
  earliest pending corner cut, the cuts at one orientation, the structural events at one
  orientation (after they are processed and before the change logs are cleared), and the
  end. `TypeB1(M, u)` drives its own rotation with the same hooks, so its behaviour is
  unchanged.
- `run_shared(M, u, parts, listeners)` interleaves the listeners' cuts with the family
  sweeps' cuts in angle order, with the same rule as before: a cut strictly before the next
  structural event is processed first.
- `largest_all` runs B1 in the shared task of each top vertex of P; the separate B1 task is
  gone. The full solver (`largest_rectangles_by_type_all`) still runs `TypeB1(M, u)`, as the
  reference.

**Evidence.**
- `test_shared_families`: B1 from the shared rotation equals `TypeB1(M, u)` exactly (contacts,
  orientation, area, endpoint flag, in order) on all 64 top vertices of 6 polygons, P and
  mirror image (84 B1 maxima), as do B2 to E: 320 checks, 0 failures. Mutation: not calling
  B1's structural hook gives 49 failures.
- Corpus with `CHOI_LARGEST_MODE=fast`: output byte-identical to before, with 1 and 6
  threads. Time 21.2 s with 1 thread and 9.5 s with 6, against 21.7 s and 9.9 s before (one
  run each, so within noise): the saving is small, as the issue expected; the change is
  mainly for faithfulness to the paper's single queue per vertex.
- Full suite: 22 of 22 tests pass; corpus comparison 23 cases, 0 failing; check mode with 6
  threads equal to the full solver on all 25 rings.

## 3.25 Wider validation (issue #4, 2026-11-28)

Every reference test was run beyond its suite default, and the public result was checked on
the corpus and on generated polygons. All runs at commit 59ba283 plus the test changes
below, one run each, on this machine.

| Test (what it compares) | Suite default | Wider run | Result |
|---|---|---|---|
| `test_cde_vs_reference` (C, D, E against the brute-force reference) | 3 polygons | 11 polygons (added comb, spiral, spiky and mild stars) | 1 failure, below; otherwise every production maximum is a reference maximum and every reference maximum is found or a hand-over |
| `test_type_b3` (B3 against the B reference) | 2 | 12 | 232 checks, 0 failures |
| `test_type_b2` | 3 | 10 | 321 checks, 0 failures |
| `test_type_cd` (incremental against recomputed, exact) | 3 | 10 | 52,598 checks, 0 failures |
| `test_type_b1` | 9 | 30 | 252 checks, 0 failures |
| `test_b_reference` (the B reference itself) | 3 | 8 | 28,951,930 checks, 0 failures (65 min) |
| `test_type_f` (F against brute force over every F1 and F2 set) | polygon 3 of 7 | all 12 | 21,734 checks, 0 failures |
| `test_ties` | 6 | 18 | 173 checks, 0 failures; 7 polygons with ties |
| `test_largest` on the 25 corpus rings | | 25 | 660 checks, 0 failures |
| `test_largest` on generated polygons (`tools/benchmark.py rings`, families star, spiky, mild; n 8, 12, 16; 3 seeds) | | 27 | 1,130 checks, 0 failures |

`test_largest` now also checks that the pruned solver on 4 threads returns exactly
`largest_rectangle`'s rectangle, and reads rings files (`test_largest <rings file>`), so
the same independent geometric checks run on any polygons.

**C, D, E on the new polygons.** Polygons 3 to 10: 223 reference maxima, 214 matched, 9
hand-overs (reference interval ends with an extra contact, as in 3.20), and 1 production
interval end not in the reference, on polygon 5 (`star(12, 505, 0.05)`). That end is a
spurious C candidate at a ray event: feasible at its orientation but not a local maximum,
because the family it starts is infeasible just after it and the neighbouring feasible
rectangles are larger (issue #9 has the scan). It cannot affect the largest rectangle: it
is strictly smaller than feasible rectangles next to it. No real misses.

**Coverage that is still thin.** D2 occurs only on the hand-made `d2_polygon`; no test
polygon has an interior maximum of B3's midpoint shape (3.19). All test polygons have at
most 20 vertices: the brute-force references grow too fast for larger ones.
- Full suite after these test changes: 22 of 22 tests pass.

## 3.26 Type E: pairing by height overlap (issue #2, first step, 2026-11-28)

An E rectangle's bottom side lies at one height on both of its staircase items (two oblique
segments, or a segment and an extremal vertex), so only pairs whose height ranges overlap
can hold one. Before, a changed item was paired with every item of the other staircase
(3.16), and the corner conditions found that most pairs never hold a rectangle.

Now, in the incremental mode (`TypeE`, type_cd.hpp):
- a changed item is paired only with the items of the other staircase whose height range
  (in C_theta, at the sample after the event) overlaps its own;
- a pair can start to overlap later, with neither item changing, only when an endpoint of
  one reaches the height of an endpoint of the other. Both endpoints are then extremal
  vertices on opposite staircases (the feet are at the shared top, u's height, and the
  shared bottom, delta-bar(u)), so this is a cross alignment, which the double staircase
  pops. There, the items at the two aligned vertices are paired if they overlap;
- `live_` holds the registered pairs, so that none is registered twice; a pair stays
  registered until one of its items changes (the engine then drops its families).
The recompute mode still pairs every item in each window, and stays the exact reference.

**Evidence.**
- `test_type_cd`: incremental and recomputed E equal exactly, on the 3 default polygons
  (4,851 checks) and on 10 (52,598 checks), 0 failures. Mutation: without the pairing at
  cross alignments, 10 failures.
- `test_cde_vs_reference` on 11 polygons: as before (344 of 357 matched, 13 hand-overs, the
  one C case of issue #9, no misses); `test_shared_families`: 0 failures.
- `experiment_type_bounds star N 201 all`, E over all tops, before / after: n = 16: 724 /
  433 families generated, peak live 24 / 10; n = 32: 1,606 / 745, peak 20 / 8. The same
  maxima (81 and 252).
- Corpus with `CHOI_LARGEST_MODE=fast`: output identical; 20.9 s with 1 thread (21.2 s
  before; E is a small share of the time, so the saving is small).

**Not yet the paper's bound.** Finding a changed item's overlapping items still scans the
other staircase, O(n) per changed item (the staircase tree can answer these height range
queries in O(log n + k)). More importantly, a changed item still yields one family per
overlapping item, k of them, because families are anchored to staircase steps: a step
change that keeps its oblique edge invalidates and re-pairs them. The paper keys E's
families by edge pair (Section 6, case 1, pairing by the tip's horizontal ray) and counts
O(1) per event. Matching it needs edge-keyed anchors in the family engine for E.
- Full suite: 22 of 22 tests pass; corpus comparison 23 cases, 0 failing; check mode with 6
  threads equal to the full solver on all 25 rings.

## 3.27 Collinear vertices: checked and rejected (issue #3, 2026-11-28)

> **Superseded by 3.39** (PR #98): the public entry points now accept non-consecutive
> collinear vertices. This section records the v1 rule and why it was introduced.

The paper assumes general position, and so does this library (spec/01 D1). The README said
polygons with three collinear vertices are rejected, but only three consecutive ones were:
pedestrian-ray-shooting refuses a vertex collinear with its neighbours when the polygon is
built, while collinear vertices that are not consecutive reached the solvers. On the two
corpus floor plans of that kind (four corners on one wall line), the solvers happened to fail
loudly, inside a visibility computation ("RIGHT: no stack edge found"); nothing guaranteed
that every such input would fail rather than give a wrong answer.

**Decision** (the issue's option 1, made enforceable, plus option 2 as a helper):
- `require_general_position(P)` (general_position.hpp) runs at every entry point of
  largest.hpp and throws `GeneralPositionError` naming a collinear triple. It sorts, for each
  vertex, the directions to the later vertices by exact cross products: O(n^2 log n), small
  next to the solver.
- `without_straight_angles(ring)` removes vertices strictly between their neighbours on a
  line. They do not change the polygon as a set, so the largest rectangle is unchanged; the
  polygon class rejects such rings, so the helper is needed to use them.
- Supporting other collinear vertices (symbolic perturbation, or handling every coincidence
  the paper excludes) stays out of scope, as decided in D1.

**Evidence** (`test_general_position`, in the suite, 20 checks, 0 failures):
- the two corpus floor plans: a collinear triple is found, and `largest_rectangle`,
  `largest`, `largest_all` and `largest_rectangles_by_type` all throw
  `GeneralPositionError`;
- a six-vertex polygon with a collinear triple that is not consecutive (vertices 2, 4, 5 on
  y = 2): found and rejected. (A first version of this polygon had a second collinear
  triple, (6, 0), (4, 1), (2, 2), unnoticed until the check reported it.)
- three random stars: accepted;
- a star with the midpoint of every edge added: the polygon class rejects it,
  `without_straight_angles` gives back the star exactly, and the largest rectangle is the
  same.
- Full suite: 23 of 23 tests pass; corpus comparison 23 cases, 0 failing; check mode with 6
  threads equal to the full solver on all 25 rings; `test_largest` on the 27 generated
  polygons: 1,130 checks, 0 failures, none rejected by the new check.

## 3.28 A faster test suite and build (issue #8, 2026-11-28)

Measured on the development laptop (i7-1280P: 6 performance cores with 2 threads each and 8
efficiency cores; 16 GB), one run each.

**Running.** A test needs little memory at run time (peak working set 31 to 184 MB for the
five heaviest), so ctest can run many at once; only compiling needs about 3 GB per job.
- The heaviest tests are registered as one ctest entry per polygon (test_b_reference,
  test_pattern_reference, test_parallel, test_shared_families, test_largest) or in two halves
  (test_ties, each half with a polygon that has ties). The entries' checks add up to one run
  of the old default: for example 754,539 against 754,491 for test_b_reference, the
  difference being per-run bookkeeping checks; no polygon is dropped.
- `COST` starts the longest entries first; a `quick` label marks 12 tests of a few seconds
  (`ctest -L quick`).
- Whole suite: about 700 s serially; 288 s with `-j 4`, 235 s with `-j 8`, 197 s with
  `-j 12`. Each test runs about twice as slowly when 8 run at once (the laptop's clock and its
  efficiency cores), so the speedup is about 3.5 times, not 12; the longest entry
  (test_pattern_reference polygon 0, about 80 s alone) now bounds it.

**Building.**
- Experiments, the references beyond the suite and the benchmark are no longer in the
  default build (`EXCLUDE_FROM_ALL`; `--target experiments` builds them): 23 programs instead
  of 34.
- `CHOI_FAST_TESTS=ON` compiles the suite at `-O1`. One test (test_type_cd) compiles in 12.3 s
  at `-O1` against 18.9 s at `-O3` (17.2 s at `-O2`); only 2.8 s of it is parsing and template
  instantiation (`-fsyntax-only`), so precompiled headers would save little and were not
  used. Run time hardly changes, since most of it is in FLINT and GMP: test_b_reference
  polygon 0 takes 51.3 s against 47.5 s, test_type_cd 11.5 s against 11.7 s. The experiments
  and the benchmark keep `-O3`.
- Clean build of the suite, one compile at a time: 323 s by default, 205 s with
  `CHOI_FAST_TESTS=ON`. With memory for more jobs, `-j` divides these further.
- CI builds with `CHOI_FAST_TESTS=ON`; the CMake policy warning about FindBoost is gone
  (CMP0167 set to NEW: Boost's own CMake config).
- Checks: the split suite (36 entries) passes in the default and the fast builds; corpus
  comparison 23 cases, 0 failing.

**CI on Linux (2026-11-28).** Every Ubuntu CI run from 58d5088 to 78ee477 failed one check, and
only that one (8da8bbd, the next run, passed; corrected after review 5): test_pattern_reference's "the written-out regression polygon is
notched(1, 500)". The written-out polygon is MinGW-w64 GCC's: GCC on Linux evaluates the two
draws of the original generator's emplace_back(x + jit(g), y + jit(g)) in the other order, so
its notched(1, 500) differs. The regression itself passed on Linux, since it uses the
written-out polygon. The check now runs on MinGW only, and the comments of notched_ring.hpp
(whose portable generator reproduces MinGW's polygons) say so.

## 3.29 Type C: one-sided feasibility at interval ends (issue #9, 2026-11-28)

**The problem** (found by 3.25). C's families are kept on the intervals where they are
possibly feasible (the bottom-left corner's conditions, 3.20), and each candidate is checked
for containment at its own orientation. At an interval end the rectangle can be contained
while the family is infeasible just inside its interval: on `star(12, 505, 0.05)`, u = 3, the
family (7, -1, 1) starts at the ray event t0 = 0.403070, where u's rightward ray passes vertex
1. The rectangle there (top-right corner at vertex 1) is the limit of the previous family
(corner on edge 0), which is feasible and larger just before t0; just after t0, vertex 1 is
inside the new family's rectangle. The candidate was feasible but not a local maximum, so it
could never be the answer, but it was a spurious entry in C's list.

**The fix** (`TypeC::feasible_inside`, type_cd.hpp). `LocalMaxF` now records, for an endpoint
maximum, on which side its interval lies (`side`), and the family's sides as rational
functions of t in its chart (`sides`). A new crossing of the boundaries of P and of the
rectangle can only start where they touch at the end (generic position: no edge along a
side). So, one-sidedly into the interval, with exact one-sided signs (`sign_after`, or
`sign_before` for an end):
- no vertex of P on the rectangle's boundary moves strictly inside it;
- no corner on an edge moves out of P: to the right of the edge for a corner inside the edge
  or at a convex vertex (of either edge there), of both edges at a reflex vertex.
The family's own contacts hold identically along it (their signs are 0), so they never
reject. This applies to C only: the other family types encode containment in their
conditions.

**Evidence.**
- `test_cde_vs_reference 11`: 344 of 357 reference maxima matched and 13 hand-overs, as
  before, and no production end outside the reference (1 before: the case above); no misses.
- The reference on test_type_cd's polygons (`test_cde_vs_reference 10 s type_cd`), the 16-
  and 12-vertex ones (s = 0, 1, 2, 4, 6, 7, 8): with the fix, matched 75, 54, 77, 75, 79,
  59, 81 and no production end outside the reference; with the fix disabled, the same matches
  and 7 production ends outside the reference (1, 4 and 2 on s = 1, 4, 7). So the check
  removes exactly the spurious ends there and nothing the reference lists.
- `test_type_cd 10`: 0 failures; it checks 1,938 maxima against 1,978 before, all the
  difference in C (C1 308 to 271, C2 39 to 38, C3 104 to 102).
- The same on test_type_cd's 28-vertex notched polygons (s = 3, 5, 9; about 70 s each): matched
  294, 291, 276, with 10, 11, 11 hand-overs, no production end outside the reference and no
  misses. This also extends the C, D, E reference coverage of 3.25 from 20 to 28 vertices.
- Full suite 36 of 36; corpus comparison 23 cases, 0 failing; check mode with 6 threads equal
  to the full solver on all 25 rings.

## 3.30 Review 1: exact arithmetic, bounds and threads (issue #12, 2026-11-28)

An independent read-only review of `algebraic.hpp`, `rotation.hpp`, `infinitesimal.hpp`,
`area_bounds.hpp`, `general_position.hpp` and `parallel.hpp` reported eight findings, each
reproduced or checked against the code before fixing (one issue each, #17 to #24). Verifying
them also turned up a crash in type F (#25).

| Issue | Finding | Fix |
|---|---|---|
| #17 | Wrong result. `area_upper_bound` skipped a finite range of one point and returned 0; B1 then skipped a chart made of t = 0 alone and lost a maximum tied with the floor (reproduced: 1 maximum unpruned, 0 pruned) | Evaluate a one-point range |
| #18 | Crash. Brackets above or below a root went through `approx()` and a machine `long` (32-bit on Windows): `angle_between` near a chart join with t = 2147483650, and `largest_rectangle` on a turned pentagon, threw | `rational_strictly_above` / `below`, exact, from the root's ball enclosure |
| #19 | Crash. A failed `std::thread` launch after earlier ones terminated the process | Run the items on the threads already started |
| #20 | Documentation. The zero-numerator case of `area_upper_bound` | Documented: 0 wherever the quotient is defined |
| #21 | `RealRoot(Rational(2, 4))` compared equal to 1/2 but was not `==` (GMP needs canonical rationals; `mpq_class(a, b)` does not reduce) | Canonicalise at the conversion to FLINT; documented |
| #22 | Threads need FLINT and MPFR built thread-safe | One thread unless `FLINT_USES_TLS` and `mpfr_buildopt_tls_p()`; README; MPFR linked |
| #23 | Worker threads left FLINT's per-thread caches (measured by the reviewer: 28 MB over 50 batches) | `flint_cleanup()` at the end of each worker |
| #24 | `test_area_bounds` compared the exact value in double (GMP truncates) | Exact comparison |
| #25 | Crash (found here). On the pentagon (0,0), (4,0), (4,4), (2,1), (0,4), type F's downward ray from a foot ran along a vertical edge into its endpoint: the angles where a foot's edge is vertical were not events, and the gap sample landed on one (chart 1, t = 3/2) | Those angles are events of the downward pieces |

**Evidence.** `test_regressions` (in the suite, quick tier) reproduces each testable finding:
- the tied B1 endpoint survives pruning;
- the one-point bound is at least the value;
- `angle_between` with t = 2147483650, and the strict brackets around 10^30 + 1/3;
- the turned pentagon: solved, with its area exactly the original's times a^2 + b^2 (`qqbar`
  scaling), by both solvers; the original pentagon, which crashed in F, is solved too;
- `RealRoot(2/4) == RealRoot(1/2)`.

Also: pedestrian-ray-shooting is pinned at 6c23f1d (its visibility without assumption V0;
unchanged results for general-position input).
- Full suite 37 of 37 (with `test_regressions`); corpus comparison 23 cases, 0 failing, and the
  corpus output byte-identical to before these fixes; check mode with 6 threads equal on all 25
  rings; `test_type_f 12`: 21,734 checks, 0 failures (the same count as before the F fix).

## 3.31 Reviews 2 to 5: staircases, B3 and C, F, the tests and tools (issues #26 to #44, 2026-11-28)

Independent read-only reviews of the staircases and family engine (review 2, #13), types A
to E (review 3, #14), type F and assembly (review 4, #15) and the tests and tools (review 5,
#16) reported 35 findings. Each was reproduced or checked against the code first. Two changed
the final answer on the reviewers' polygons; triaging them turned up one more crash (#26).

**Wrong final answers (fixed).**

| Issue | Finding | Fix |
|---|---|---|
| #33 | B3 missed the end where a second vertex reaches the top side (the journal's B3 breaking configuration), so on review 3's 14-gon both solvers returned about 1.19921e7 instead of 12000000 | Step 4 of `TypeB3`: at the horizontal alignments of u with the vertices it sees, and the vertical ones of v, where the other vertex is strictly inside the side, the end is checked and reported if the area does not decrease towards it from the feasible side |
| #35 | F skipped a stationary maximum at t = 0 as "measure zero", and its `sign_before` never sampled t < 0: review 4's octagon lost its F2 maximum (16000000) | Roots at t = 0 are candidates; `sign_before` samples below t (a chart's formulas extend to t < 0 as the same family). The test_type_f brute force had the same blind spot and is fixed too |

**Other wrong results and crashes (fixed).**

| Issue | Finding | Fix |
|---|---|---|
| #26 | Crash (found here). On review 3's ring a ray event of u at the same angle as a split left `de_` stale, and `foot_ray_edge` shot from a point outside P | The foot's edge just after the angle comes from its own ray shot from u |
| #31 | B3: an inactive shape's derivative root at the same angle hid the active shape's maximum | Mark a root seen only after the active-shape check |
| #32 | C: the one-sided end check of 3.29 looked only at the touching contacts; a reflex vertex's edges could cut into the rectangle just inside the interval | Exact: the polynomials whose roots can change containment (vertex on a side line, corner on an edge line, side poles), a rational sample before the nearest root on the interval's side, and `segment_inside` on the four sides there. Ball evaluation shows most polynomials root-free on the window; those vanishing at the end, or when it is inconclusive, are isolated exactly |
| #27 | Recompute mode merged only adjacent intervals, so overlapping supports of one family gave an inner endpoint | `Intervals::unioned()` in the engine's recompute path and in B1 |
| #28 | `step_at_height` returned a step for a height above the staircase | Check y <= a_y |
| #29 | The fixed-angle staircase rejected an aligned vertex hidden behind the foot | Only an aligned vertex no farther than the foot is degenerate |
| #36 | Direct `TypeF` on a clockwise ring used the shooter's caller-numbered edges as stored ones | `input_edge` (the solvers were not affected) |
| #37 | F: a negative lower bound reversed the squared comparison; no seed meant a serial F; the pruned count used accumulated evaluations; `Rectangle::angle` rounded corners before subtracting | Clamp to 0; lower bound 0 on the threads; per-run count; exact difference |
| #39 | Tools: the corpus comparison passed with missing cases or conflicting baselines; `inf` matched a finite area and the tolerance was absolute below 1; `test_largest` rings mode counted solver exceptions as skips; the benchmark join dropped error rows; the legacy comparison had F on one side only; check mode used its own tie rule and exited 0 | All fail now; relative tolerance with finite areas; check mode compares the complete tied lists of `largest_rectangles` and `largest_all` |

**Documentation and coverage (fixed).** #30, #34, #38, #40, #41:
- 3.8's reading that general position excludes a feasible singleton was wrong (open: #42).
- `staircase_by_sweep` is O(n^2) at worst (its labelling).
- `MaintainedStaircase` no longer leaks nodes when its constructor throws.
- C's end check is linear per endpoint candidate, not O(log n).
- `SquareA` indices are the stored ring's.
- F's space is Theta(n^2) to O(n^3), not Lemma 22's O(n) (spec/06).
- The F brute force covers t = 0 and runs the octagon.
- `test_cde_vs_reference 3 2` (the D2 witness) is a registered test.
- The seeded `notched` copies are replaced by the portable one (identical on MinGW for 660 seeds).
- The README and spec/07 give the current C, D and E counts, with the hand-overs called a heuristic.
- The CI history in 3.28 is corrected.
- spec/README describes the threads as implemented.
- Review 3's derivation that an interior midpoint stationary point of B3 is a strict minimum is in 3.19.

**Open.**
- #42: rectangles feasible only at an isolated orientation. On both witnesses the answer is right, because another type reports the rectangle, but this is not proved.
- #43: index E's live pairs by anchor.
- #44: references independent of production visibility, and verified hand-overs.

**Evidence.**
- `test_regressions` has each reviewer polygon: the two areas above, both solvers; the B3 root; the C end; the hidden aligned vertex; clockwise F; the triangle; the translated angle (21 checks).
- Suite 38 of 38.
- `test_cde_vs_reference`:
  - 3 polygons: 130 of 134 matched, 4 hand-over ends, 0 misses;
  - 11 polygons: 344 of 357, 13 hand-over ends, 0 misses. This is the same count with the exact root isolation and with the faster version (98 s against 216 s).
- Corpus comparison: 23 cases, 0 failing, 0 missing.
  - The output is identical to main's except one added line: B3 now reports a 172.28 rectangle on G1-11, below that polygon's optimum.
- Check mode with 6 threads: the same tied lists on all 25 rings.

## 3.32 Isolated orientations, verified hand-overs, and E's live pairs (issues #42 to #45, 2026-11-28)

**Singletons (#42).** Rectangles feasible at one orientation only, with infeasible orientations on both sides, need two breakpoints at one angle (or a double root). That coincidence is not excluded by the checked general position (no three collinear vertices); 3.8's reading that it is was wrong (reviews 2 and 5).
- *The references* (`b_reference.hpp`, `pattern_reference.hpp`) now report them. At a breakpoint with infeasible gaps on both sides, the rectangle is tested exactly in Q(t) at the breakpoint (`feasible_at` and `box_in_polygon` are templates over Rational and FieldValue).
  - Filter: the contact conditions hold on a gap next to it. The strict ones hold near it; a closed corner condition fails on one side only, unless two corners reach edge endpoints at the same angle, which is not handled.
  - They are flagged `singleton`. Review 5's B1 witness (area 9000) is now a reference maximum.
- *The family engine* reports a feasible point at a cut where both neighbouring gaps are infeasible and every condition holds exactly at the cut, unless an interval of the same id covers it. It does so in both modes, as an endpoint with side 0, and the type's containment check decides it. `test_regressions` has an engine-level witness: a condition with a double root, reported by both modes. On the constructed polygons below it never fires, and on the corpus it costs no measurable time (110 s against 111 s, pruned, one thread, on a loaded machine).
- *Why the final answer is still right.* A singleton of one determining set has extra contacts, so it also belongs to other sets, and the singletons met so far are interval ends of those (review 2's witness is a B1 singleton and a B2 end).
  - This is checked, not proved: `experiment_singletons` builds polygons around a rectangle with a contact on each side and corners exactly on edges, the construction of review 2's witness. On each it compares the solvers' largest rectangle with the largest over the pattern reference's local maxima (B to E, singletons included) and production A and F.
  - 60 polygons (seeds 11 to 13, 20 each): 2,700 reference singletons, all 60 polygons with some, and the solvers are never below the reference.
  - The general claim stays open.

**Verified hand-overs (#44).** A reference interval end that the type under test does not report used to count as a hand-over to another type, by a contact heuristic. `tests/rect_signature.hpp` (`explain_end`) now checks each such end. It is explained:
- if another production type reports the same rectangle (B1, B2, B3, C, D, E on P and its mirror image, and F); or
- if it is not a local maximum over P's rectangles, shown by one of four checks:
  - a determining set of any reference subtype holding it, whose rectangle stays in P on one side of it with the area growing away. Contacts may be lost there: only containment counts. This is `Reference::classify_at`.
  - a pinned corner that slides along one of its vertex's edges to a larger rectangle in P;
  - a side that moves outwards inside P;
  - a turn about a diagonal of two corner vertices that gives larger rectangles in P.

  The last three are tested exactly at moves of 2^-16 to 2^-40. That is evidence, not a proof.

An end that is a local maximum of some set but explained by none of these fails the test. `test_cde_vs_reference` and `test_type_b3` both check it.

**Production bugs this found (#45).** B3 searched for corner ends only around a stationary point theta_Z of the area (the nearest corner events before and after it). Two kinds of local maxima were missed:
- Where the area still grows up to an end of the interval I, there is no theta_Z on that side. Example: notched(1, 500), top 10, area 1.604981 at t 0.282151.
- Where a local minimum of the area lies between a corner end and the nearest theta_Z, the corner end is a local maximum that is not the event nearest a theta_Z. Example: star(12, 207, 0.05), top 2, area 0.0310719 at chart 3, t 2.171244.

Both were confirmed as local maxima by the checks above. Fix (`type_b3.hpp`):
- the ends of I count as theta_Z where the area grows towards them;
- every corner event of (u, v) in I where the corner's containment changes is a candidate when the area falls into the contained side.

This goes beyond the paper's procedure, which takes the corner ends nearest each theta_Z. Lemma 14's bound becomes O(n k |C| log n) per top, with |C| the length of the C(v, u) lists. Both witnesses are in `test_regressions`.

**Independence of the references (#44).**
- Both references take `prune = false`: every vertex and edge is a candidate contact, with no `prs::visibility_from_vertex`.
- They no longer call production's `corner_on_line`; they have their own copy.
- On comb(3, 600) (n 14), where visibility removes most sets, pruned and unpruned give the same maxima: C, D and E (pattern reference) 24,134 against 123,396 sets, 60 maxima; B (B reference) 558 against 12,960 sets, 8 maxima. Both are in the suite.
- Note: on the notched squares and stars of the tests, the reflex vertices see each other, and pruning removes no set.

**E's live pairs (#43).** `TypeE` indexes its registered pairs by item (`live_by_anchor_`). An invalidation visits only the pairs at the changed items, instead of walking the whole set, and `SweepStats::live_dropped` counts them. `test_type_cd` gives the same results: 268 maxima, 4,836 checks, 0 failures.

**Evidence.**
- `test_cde_vs_reference 11`: 362 reference maxima (5 more than 3.31's 357: singletons), 344 matched, 18 hand-over ends, all 18 verified, 0 misses.
- `test_cde_vs_reference 8 -1 type_cd`: 1,004 matched, 58 hand-over ends, all 58 verified, 0 misses.
- `test_type_b3 8`: 87 matched, 0 required missed; 169 unreported ends and endpoint-shape maxima, all explained (before #45, 25 were not); 439 checks, 0 failures.
- `test_regressions`: 25 checks.
- Suite: 38 of 38.
- Corpus: 23 cases, 0 failing, 0 missing.
  - The output is identical to 3.31's except one added B3 line on G2-radial8 (86.04), below its optimum.
- Check mode with 4 threads: the same on all 25 rings.

## 3.33 Follow-ups to the reviews, and pedestrian-ray-shooting's review (2026-11-28)

Codex re-reviewed the fixes of 3.31 and 3.32 and reviewed pedestrian-ray-shooting (its issue #3).

**Here.**
- *`area_upper_bound` with 0/0* (review 1 follow-up): an identically zero denominator is checked first, so 0/0 fails open as documented.
- *`Rectangle::angle` at extreme scales* (review 4 follow-up): it is computed from the exact ratio of the side's components, folded to magnitude at most 1, so components that overflow or underflow a double no longer lose the direction (regressions at 2^1100 and 2^-1200).
- *A repeated case in the corpus comparison* (review 5 follow-up): a second `POLYGON` section for one case is now an error, instead of resetting the case's record (which could erase an `ERROR`).
- *E's live-pair index* (review 3 follow-up to #43): the index holds a set per item, so dropping a pair also removes it from its other item directly, instead of scanning that item's list.
- *Singletons at structural events* (review 2 follow-up to #42). The engine checks singletons at condition cuts only.
  - Codex pointed out that a family inserted or removed exactly at a structural event, with its conditions holding only there, is not checked.
  - Checking there was tried: at insertion, at removal, and at both window ends in recompute mode. It reported 9 rectangles that are not reference maxima (E3 ends), and the two modes disagreed.
  - The reason: at a structural event a family's conditions refer to the staircase steps, which change there, so their holding at the event marks a hand-over to the next family, not an isolated feasible rectangle. Deciding a true singleton there would need the rectangle's own feasibility on both sides, not the family's.
  - The change was reverted. The final answer's evidence remains `experiment_singletons` (3.32): 60 constructed polygons, never below the reference.
- *Tests.* Two `test_regressions` checks looped over `TypeB3(M, u).maxima()`, a member of a destroyed temporary. They passed on MinGW by chance and failed on Ubuntu CI; reproduced and fixed in an Ubuntu container. The #45 star witness is written out exactly, since `prs_test::star` is not portable.

**pedestrian-ray-shooting** (its issues #4 to #8, merges 45e3afd and fd86323; the pin here moves to fd86323: suite 38 of 38 with it).
- `segment_inside` threw for an outside first endpoint. This matters here: C's end check (3.31) calls it on sample rectangles whose corners can be outside P.
- The Steiner placement's fixed 80 halvings rejected valid polygons with large denominators; the cap is now 80 + 8B for coordinates of B bits.
- The weighting pass skipped an admissible tangent when the first supporting pair on a side was not admissible. This affects only the tree shapes, not answers.
- The walk counter missed a start edge, and the mesh certificate did not compare the polygon's vertices or require connectivity.
- Documentation corrections.

## 3.34 Collinear input, stages 0 and 2 (issue #3, 2026-11-28)

The general position check stays on by default. This records the work towards accepting collinear input.
- *Stage 0.* `AllowCollinearScope` (general_position.hpp) makes `require_general_position` accept every polygon in its scope, for experiments. `experiment_collinear` runs both solvers on collinear polygons and compares them with the perturbation limit. The polygons are the two corpus floor plans, histogram outlines, notched grids and lattice polygons. The limit comes from 9 copies with every vertex moved by eps in a random direction, eps 1e-3 to 1e-7. The largest area is continuous in the vertices.
- *Stage 2.* A ray event whose local update meets several vertices on the ray at once rebuilds the staircase just after the event, from scratch, at an infinitesimal after its rational angle, as the constructor does (`MaintainedStaircase::rebuild_after_now`). These are the three checks that general position never reaches; on collinear input they threw. `Stats::rebuilt` counts the rebuilds; `test_maintained_staircase` and `test_coincident_events` require it to be 0.
- *Result on 42 collinear polygons.* All answer, and 40 agree with the limit, including both floor plans (exactly ProjectMIR's 218.44 and 240). Two do not, and both need stage 3 (the types and the event map; witnesses on issue #3):
  - On lattice 38 the solvers give 7.5 against 8. The reference's 8-rectangle has edges parallel to two sides, and the event map's corner lists for the relevant pair are empty: a hinge along an edge's line gives an identically zero polynomial, so no event.
  - On lattice 26, D reports 18.6, a rectangle not inside P.

## 3.35 Every candidate that could be an answer is checked exactly (issue #3, step 1; 2026-11-28)

B3, C and F already checked containment at their candidates; B1, B2, D and E trusted their conditions. Every candidate that would enter a result list (in the full solver) or that is at least the worker's running best (in the pruned solver) is now tested exactly: `largest_detail::box_in_polygon`, in Q(t), checks that no edge meets the open box and that the centre is inside. A failure is counted (`invalid_candidates`) and the candidate dropped.
- *Collinear input (lattice 26).* D's rectangle outside P (area 18.6) is rejected, and the answer is the perturbation limit's 16.68 (type C), now a regression. The collinear corpus: 41 of 42 agree with the limit.
- *General position.* No candidate fails (`test_largest` requires 0). Suite 38 of 38; the corpus output is identical; check mode is the same on all 25 rings; pruned, one thread: 39.9 s against main's 41.8 s, within noise.
- *Root cause of D's rectangle:* open (spec/collinear_audit.md).

## 3.36 Type E by edge: tried, measured, not merged (issue #2, second step, 2026-11-28)

Issue #2's second step asked for E's families keyed by edge pair, so that a step change keeping
its oblique edge no longer re-pairs the k overlapping items (3.26). It was built and tested on
the branch `experiment/e-edge-keyed` (pushed, not merged): the design of C (3.20), families
with conditions that do not refer to staircase steps, anchors on the edges, contacts and feet,
and every candidate checked by `RectangleContainment` and the one-sided end check.

**What exactness required.**
- *u on the top side.* The shots from u test the top side, not that u lies on it; a separate
  check is needed (10 polygons: 5 rectangles with u outside the side were reported without it).
- *No overlap filter for a vertex and a segment.* Where such a pair starts or stops overlapping,
  a corner sits at the segment's end, which is generic. Any filter then gives the incremental
  and recompute modes different interval ends (test_type_cd: the modes differed at 2 tops
  of the 10 polygons).
  Two segments can keep the filter, since a rectangle at their overlap boundary needs B at a
  vertex height.
- *The foot conditions.* Without them, an end where a corner reaches a foot (an E3
  configuration) is also the end of the E3 family there; both families run past it, and
  nobody reports it. `test_cde_vs_reference 10 -1 type_cd` found 3 such local maxima, unexplained
  hand-overs, on polygons 3, 5 and 7. With the foot conditions (which refer to the foot edges
  only) and anchors that record a step's foot flags, all hand-overs there are verified
  (290, 282 and 59 matched; 17, 24 and 10 hand-overs, all verified; no misses).

**Result: more work, not less.** E families generated (`experiment_type_bounds star N 201 all`,
all tops), main / edge-keyed: n = 16: 433 / 520; n = 32: 745 / 1,139. `test_type_cd 10 E`:
111 s / 193 s, under the same load. The families on vertex pairs, now unfiltered, and the
re-pairing when a step's foot flags change outweigh the saved re-pairings. Before the foot
conditions the counts were lower (289 at n = 16), but that version lost maxima.

**Decision.** E keeps 3.26's step anchors. Reaching the paper's O(1) per event needs the
interval J of Section 6 computed ahead from the L lists, so that the ends where a corner
leaves its segment are known without per-step conditions. That is the derivation issue #2
marks as open (G5 among it), and with E a small share of the run time it is not worth it now.
The bound statement stays as it is (3.16, 3.18): above the paper's for E.

**Kept: a fix to the one-sided end check.** `TypeC::feasible_inside` (a private member of
`TypeC`; sharing it from `cd_detail` was deferred) (C, 3.29 and 3.31)
widened its window a whole unit past t0 (`rational_strictly_below` and `_above`), so the
window held most polynomials' other roots, almost every ball test failed, and each one fell
through 24 halvings, with growing rationals, to an exact isolation. It now uses tight
rational bounds on t0 (`rational_below`, `rational_above`, 64 bits). The answer cannot change:
the window still contains t0 and ts. Measured on `test_type_cd 10 C`: 411 maxima with either
window, 53 s against 334 s.
- Full suite: 38 of 38 pass (one serial run, 1,785 s). Corpus comparison: 23 cases compared,
  0 failing, 0 missing.

## 3.37 Staircases exact after coincident changes; collinear input, step 2 (issue #3, 2026-11-29)

**A general-position bug.** The polygon (2,1) (0,1) (-2,3) (-2,2) (-4,0) (-1,-3) (0,-2) (3,-1) has integer coordinates and no three collinear vertices.
- At t = 2 in chart 2 for top 6, a merge event and a downward ray event coincide, and both change the staircase. Afterwards the last step had lost its oblique edge (edge 3), and no check failed.
- 3.6's reading, that coincident events can be processed one by one in any order, holds when each handler writes the state just after the event from its own view. Here two changes interact.
- Random test polygons rarely have such coincidences; lattice and grid polygons, and floor plans, have many.

**The fix.** After the last candidate at an orientation where two or more events changed the staircase, it is rebuilt exactly for the gap that follows. The rebuild is an infinitesimal after a rational angle, or a rational sample inside the gap for an irrational one, as at the start.
- A single event keeps the local rules.
- The polygon above is a regression: every gap of every maintained staircase is compared with the staircase built exactly there.

**Collinear input** (behind `AllowCollinearScope`, issue #3):
- every orientation with two or more candidates is rebuilt;
- so is every ray from u through a vertex collinear with u and another vertex;
- a failed handler check there recovers by rebuilding instead of throwing (`Stats::recovered`, required to be 0 on input in general position).

This removes the wrong staircases behind lattice 26 (D's rectangle outside P) and lattice 38 (the missed 8-rectangle). Both now agree with the perturbation limit.

**`experiment_collinear`** (#60):
- counts each solver's answers and its agreement with the limit;
- requires the two solvers to be exactly equal;
- checks every staircase gap against the exact staircase, for every reflex u;
- exits nonzero on any failure.

## 3.38 A B2 singleton at a structural boundary (issue #85)

The engine omission from 3.33 reproduces on the five-vertex regression ring in
general position. The synthetic family has area 1 and one closed condition,
`-(t-r)^2 >= 0`. A reported point must have that exact area and be marked as an
endpoint with side 0.

| Cut and support | Incremental | Recompute |
| --- | --- | --- |
| Ordinary cut at chart 3, t = 3/4 | point | point |
| Step change at chart 3, t = 2, support retained | point | absent |
| Same step change, support inserted | absent | absent |
| Same step change, support invalidated | absent | absent |
| Rotation start at chart 3, t = 2/3 | absent | absent |

For the real B2 witness from review #13, the independent pattern reference
reports the box `[0,27/4] x [0,6]` as a singleton of the determining set
`top=8, right=4, bottom=2, BL edge=0`. The angle is also a step change at top 8.
Neither direct B2 mode reports those corners. Calling the B2 generator on
both adjacent windows finds no support with those contacts, so changing the
engine's handling of cuts on existing families would not recover this case.
The full and pruned public solvers both return those exact corners and area `81/2`. The same checks pass after
applying `(x,y) -> (3x-2y,2x+3y)`, with area `1053/2`.

### Why C recovers this witness

In chart 0, the local coordinates are `X=x+t*y`, `Y=y-t*x`. For the B2 family,
`R=X(v)` and `T=Y(u)` with `v=4` and `u=8`. Transforming the corner
`(R,T)` back to world coordinates gives velocity `(-171/50,891/400)` at
`t=0`. Its signed cross product with the directed edge into that corner
(edge 5) is positive, and with the directed edge out (edge 6) is negative. Thus
edge 5 rules out the B2 continuation just before the angle, and edge 6 rules it
out just after it. The obstruction is at the top-right corner.

C3 at the same top retains the top and bottom vertex contacts and the
bottom-left edge contact. It trades the right side contact at vertex 4 for a corner
contact, setting `R` to the right ray's foot on edge 5 before the event and on
edge 6 after it. Both exact candidates reach the box at their one-sided ends.
The production sweep reports IDs `{33,2,0,5}` with side -1 and
`{33,2,0,6}` with side +1. Other choices of top also give matching C2 and C3
candidates. The same C3 IDs occur at `t=2/3` in the rotated copy.

Locally, if both incident edges at the top-right contact have strictly positive
outward normal components in the rectangle's frame, moving its right side
inward to the first intersection at height `T` makes the whole box respect
both edge half-planes. This explains the recovery when the rest of the B2
continuation stays inside and the top and bottom side contacts stay strict.
It does not cover a simultaneous obstruction at the top-left corner or a
staircase support that never emits the replacement family.

The area derivative at the cut is `107541/37600` for the edge-5 C3 branch
and `-31077/800` for the edge-6 branch. To obtain it, write `s` for
the slope of the edge through TR and `q` for the bottom contact. At `t=0`,
`R' = H + (W - u.x)/s`, `L' = -q.x/s_BL`,
and `(T-B)' = q.x-u.x`. The area factor `1/(1+t^2)` has zero derivative
there. The feasible branches therefore attain a one-sided maximum at 0.

### Additional corner contacts

One variation places TL on an edge of slope 2 and BR on an edge of slope
1/2. It preserves general position, the B2 contact pattern and the exact
rectangle. For the same-top C3 branch the signed outward rate at TL
is `531/400`, so both edge choices cross the TL edge for positive
`t`. At BR, using the edge-5 C3 branch, the outward rate is
`-67827/61100`, so it crosses the BR edge for negative `t`.
The engine therefore needs another contact set to recover this box. The variation tests that situation
without enumerating all determining sets.
Production C2 still reports the exact rectangle. In the original ring, its
top is vertex 2 at chart 2 and its ID is `{32,5,7,0}`. In the frame of the
original B2 description, it retains the bottom and right contacts and the
bottom-left edge, and trades the original top contact for the top-right edge.
It starts at the cut on the positive side. The mirror sweep reports a matching
C2 candidate as well.

Steepening the TL contact to slope 3 also obstructs that particular C2
continuation. The top-right edge has slope `-1/10`, so the C2 top ordinate
satisfies `T' = (-1/10)*(v.y-H)-W = -801/125`. The outward rate at TL
on the positive side is then `2367/1000`. On the negative side the
unchanged right and bottom contacts give a BR outward rate of `-1077/400`.
This construction tests recovery beyond the two specific C3 and C2 contact
choices above.

The slope-3 variant still returns the exact target, now from Type D. No
direct C candidate matches that rectangle in either pass. A plausible D2
continuation at the original top keeps the top and bottom contacts and
moves both lateral sides to the top ray feet. For positive `t`, the TL
foot has `L' = H-u.x/3 = 1797/400`, inward relative to the B2
`L' = 123/40`. This removes the remaining TL obstruction. The probe
checks the public Type D winner. Its exact D subtype was not traced.

A tempting construction puts polygon vertices at both TL and TR, with
their wedges cutting both sides of the angle. The resulting ring lies
outside general position: its original top side contact and the two
top corners are collinear. Edge-interior corner contacts avoid that
restriction.

### Reproduction and limits

Build and run the opt-in experiment with the pinned ray-shooting v0.2.0
revision `6f3314ac`:

```text
cmake --build build --target experiment_singletons -j1
experiment_singletons --structural 5
```

The experiment passed on both sets below. Every singleton occurs at a
step change, and neither direct B2 mode reports it.

| Inputs | B2 supports on either side | Exact target recovered by C | Public winner D at exact target | Public area below target or disagreement |
| --- | ---: | ---: | ---: | ---: |
| Axis-aligned target, 6 cases | 0 | 5 | 1 | 0 |
| Rotated target, 6 cases | 0 | 5 | 1 | 0 |

A positive variation count also perturbs the overhangs at TR and adds exact
corner contacts at TL and BR. Each reported B2 case is checked by the reference at
the target angle and by both direct B2 modes. The public comparison detects a
result smaller than the known feasible rectangle, or disagreement between the
two public areas. Matching this rectangle does not prove that every orientation
or every tied optimum is covered. Structural-boundary singleton completeness
and completeness for all determining sets remain separate from the focused checks below.

### Certified boundary points

The sweep now considers exact condition roots of supports that arrive at a
structural boundary, stay active through it, or are about to be invalidated.
It also considers condition roots at the two rotation limits. Recompute tests
the endpoints of each structural window. All paths require the closed
conditions to hold at the cut and to fail on both sides when continued with the
same formula. The first nonzero derivative of each vanishing condition gives
both one-sided signs. An ordinary cut keeps its existing interval treatment.

The resulting box must also pass exact containment at the cut and fail
geometric containment on both sides. Reuse the one-sided containment check
from Type C. A root-free open neighbourhood is found using the poles of the
four sides, the width and height zeros, vertex-on-side-line equations and
corner-on-edge-line equations. Inside that neighbourhood the positive box
and boundary incidences stay constant; exact rational segment-containment
queries decide the two sides. Chart coordinates extend across the cut,
including a negative parameter at a chart start. A box that remains feasible
on either side is an interval case. Feasible intervals of the same family ID
also take precedence over point output.

The registered regression exercises a box touching an interior boundary
edge and moving outside the polygon on both sides. It covers the ordinary
cut, the retained, inserted and invalidated supports at a step change, and
both rotation limits in incremental, recompute and shared sweeps. A second
box has the same algebraic conditions but stays inside near the event. The
inserted and invalidated cases must be rejected as singleton candidates. A third
box lies outside the polygon at the cut and is rejected by the exact point check.

These checks apply to a family generated in an adjacent window. In the B2
examples above there is no such B2 support, and the exact rectangle is
reported by another family. General completeness for determining sets absent
from both windows remains open. The collinear-input completeness work in #83
covers that question for its supported scope.

## 3.39 Collinear vertices: completeness proof, public support, and output contract (issues #3, #82, #83)

### Input scope and public API

All public entry points in `largest.hpp` (`largest_rectangle`, `largest`,
`largest_rectangles`, `largest_all`, `largest_rectangle_full`,
`largest_rectangles_by_type`, `largest_rectangles_by_type_all`,
`largest_by_type`) now accept every simple polygon accepted by
`prs::SimplePolygon`, including polygons with non-consecutive collinear
vertices (rectilinear floor plans, rebates, setbacks, histograms, lattice
polygons, and oblique collinear walls). Straight-angle vertices (three
consecutive collinear vertices, rejected by `prs::SimplePolygon`) can be
stripped with `choi::without_straight_angles(ring)`, which leaves the polygon
and its largest rectangle unchanged.

`largest.hpp` calls `collinear_triple(P)` once to set `has_collinear` and passes
it to `EventMap` and `TypeF`, so general-position inputs pay none of the
collinear rebuild or fallback costs. `choi::collinear_triple(P)`,
`choi::require_general_position(P)` (throwing `choi::GeneralPositionError`), and
`choi::AllowCollinearScope` remain available in `general_position.hpp` for
callers and tests that want an explicit general-position check.

### Completeness across regular intervals, persistent degeneracies, and isolated structural boundaries

Let `P` be any simple polygon accepted by `prs::SimplePolygon`, and let
`R* <= P` be any isolated globally largest rectangle of `P` at orientation
`theta*` with area `A* > 0`.

1. **Regular orientation intervals (open gaps between events).** In
   `MaintainedStaircase`, every input—including general-position polygons—
   triggers an exact rebuild after any orientation where two or more events
   changed the staircase (`applied_here_ >= 2`, required by the
   general-position lattice regression in 3.36). When `has_collinear_triple()`
   is true, `MaintainedStaircase` additionally rebuilds after any orientation
   with two or more candidates (`same_angle_ > 0`), after any ray event whose
   ray from `u` passes through another vertex, or when a handler guard fires
   (`recover(e)`). Single non-coincident events keep the local O(log n) rules.
   Every open orientation gap between consecutive events therefore has an exact
   double staircase for every reflex vertex `u`.
2. **Persistent degeneracies (`spec/collinear_audit.md`, #82).** Every candidate
   type A–F and `EventMap`'s `C`/`L` lists were audited for persistent
   degeneracies (identically zero polynomials, collinear/parallel edges, and
   flush-wall contacts):
   - `EventMap::build_C` and `build_L`, and `TypeB1::cut_poly` / `TypeB2` kind 0
     evaluate `corner_on_line` for a corner moving on a positive-diameter
     circle `D(ab)`, `D(tp)`, or `D(vq)`; a circle of positive diameter cannot
     contain a straight line, so these polynomials are never identically zero.
   - `TypeA`, `TypeB3`, `TypeC`, and `TypeF` check exact closed containment by
     ray shooting or exact scan; `TypeB1`, `TypeB2`, `TypeD`, and `TypeE` are
     guarded by exact `containment_detail::box_in_polygon` in `largest.hpp`.
   - Persistent collinear/parallel edge formulas (`E1`, `E2`, `E3`, `D1`, `B2`
     kinds 1–2, `C2`, `C3`, `F`) either produce zero area (skipped), reduce to
     an existing vertex/endpoint family, or evaluate an identically zero
     closed inequality (`0 >= 0`) guarded by exact containment.
3. **Isolated orientations at structural changes (Local Continuity &
   Adjacent-Window Recovery Theorem).** Even when `R*`'s own determining set at
   `theta*` is absent from both adjacent structural windows (as in the B2
   singleton witnesses of 3.38 and pinched flush-edge collinear optima such as
   Lattice 38), `R*` is recovered as the exact closed-endpoint limit of the
   fixed-angle local maxima on the adjacent non-event open gaps:
   - *Local continuity:* Because `R*` is an isolated global optimum, there is a
     Hausdorff ball `B_r(R*)` around `R*` with
     `sup_{R in dB_r(R*), R <= P} area(R) <= A* - c` for some `c > 0`. Because
     `P` is simple (`int(R*) <= int(P)`), shrinking `R*` about its center by
     `(1 - delta)` yields a compact rectangle `R_delta <= int(P) cap B_{r/2}(R*)`
     with `area(R_delta) > A* - c/2`. Rotating `R_delta` by any
     `|theta - theta*| < eps(delta)` stays inside `int(P) cap B_{r/2}(R*)`.
     Hence on both non-event open gaps `(theta*, theta* + eps_0)` and
     `(theta* - eps_0, theta*)`, the maximizers `R_+(theta)` and `R_-(theta)`
     over `P cap B_r(R*)` lie strictly in `int(B_r(R*))`—so they are genuine
     **fixed-angle local maxima** of `P`—and converge to `R*` with
     `area(R_+(theta)) <= A*` (`A'_+(theta*+) <= 0`) and
     `area(R_-(theta)) <= A*` (`A'_-(theta*-) >= 0`). By semi-algebraicity,
     shrinking `eps_0 > 0` fixes a single determining set `Z_+` on
     `(theta*, theta* + eps_0)` and `Z_-` on `(theta* - eps_0, theta*)`.
   - *Exhaustive classification of `Z_+` at non-event `theta`:* On a non-event
     open gap, no edge is axis-parallel and no two vertices share `X` or `Y`,
     so each side of `R_+(theta)` has at most one interior reflex side contact
     (`s in {0, 1, 2, 3, 4}`):
     - `s = 4` (`TypeB1`): a CCW pinwheel (`q_x > u_x` and `v_y > p_y`) has
       `A'(theta) = W (q_x - u_x) + H (v_y - p_y) > 0` strictly, contradicting
       `A'_+(theta*+) <= 0`. Thus `Z_+` is never a CCW pinwheel, is generated
       by `TypeB1` on `P`, and `TypeB1::maxima_on` evaluates its left endpoint
       `theta*` (`sign_after(g, theta*) <= 0`).
     - `s = 3` (`TypeB2`), `s = 2` opposite (`TypeD2`, `TypeC3`), `s = 2`
       adjacent with two corners (`TypeC2`), `s = 1` (`TypeC1`, `TypeD1`,
       `TypeE1`/`E2`/`E3`): all run in `FamilyEngine` over exact open-gap
       staircases. `FamilyEngine::sides()` cancels any removable `0/0` pole via
       `reduced()` (a rational side with finite limit `R*` has only removable
       poles at `theta*`), `FamilyEngine::maxima_on` evaluates the closed left
       endpoint `theta*` whenever `sign_after(g, theta*) <= 0`, and
       `TypeC::feasible_inside` passes because `Z_+` is feasible on
       `(theta*, theta* + eps_0)`.
     - `s = 2` adjacent with one corner (`TypeB3`): `TypeB3` covers interior
       maxima, top-right corner ends `C(v, u)`, and `top_ends_`/`right_ends`.
       Two gaps uncovered during this proof were closed directly in
       `include/choi/type_b3.hpp`: (i) `end_of_I` previously skipped checking
       `theta*` whenever `corner_contained(v, theta*)` held, which missed a
       double flush-edge B3 optimum where both top and right edges turn
       axis-parallel at `theta*` (even in general position; regression added in
       `test_regressions.cpp`, exact area 81 vs 80.5193 before the fix);
       `end_of_I` now calls `check(e, v, th, true, k)` directly; and
       (ii) `contact_end`, `end_of_I`, and `corners` now pass the active
       one-sided shape (`EndA`/`EndB`) to `check` so endpoint shapes are not
       dropped at poles of `s` when `e` turns horizontal or vertical. Any
       remaining `B3` boundary (bottom/left contact or TL/BR corner cut) forces
       `Z_-` on `(theta* - eps_0, theta*)` into `B1`/`B2`/`C`/`D`/`E`, which
       reports `R*` at `theta*`.
     - `s = 0` (`TypeF1`, `TypeF2`, `TypeA`): a two-opposite-vertex rectangle
       `R_{vw}(theta)` has area `(|w - v|^2 / 2) sin(2(alpha - theta))`, whose
       only unconstrained maximum is at 45° (`TypeA`); at any other angle
       `theta*` its area strictly grows on one side, so it must be blocked on
       that side, forcing `Z_+` or `Z_-` on the blocked side to acquire a third
       contact (`s >= 1` or `F1`/`F2`). For `F1`/`F2`, `TypeF::generate` now
       closes two collinear event-generation gaps when `has_collinear` is true:
       Case (1) and Case (2) fall back to exact ray visibility when an
       intermediate collinear vertex intercepts both perturbed rays, and
       `down_from` retains boundary Case (2) candidates on `[a, b]` when a
       Case (2) alignment coincides with a horizontal alignment of `u`. At
       `theta*`, `TypeF::evaluate` checks all stationary maxima, all edge
       endpoint breaking configurations (`bc_polys`), and F1 flush-edge ends;
       a smooth interior F1/F2 handover has equal derivatives by the envelope
       theorem (`dA/ds = 0`) so one of F1 or F2 has `g` turning `+ -> -` at
       `theta*`, and any side contact on `F` puts `Z_-` into `s >= 1`.
   - Note that the local continuity argument applies independently inside a
     small neighborhood `B_r(R*)` of **each** isolated global optimum, so it
     recovers every distinct tied global optimum as well (not just one winner).

### Output contract for ties and sliding optima

- **Discrete ties:** Across the full supported scope (every simple polygon
  accepted by `prs::SimplePolygon`), `largest_rectangles(P)` and
  `largest_all(P)` return every distinct globally largest rectangle in
  canonical order (deduplicated by exact canonical corners; earliest type in
  `A, B1, ..., F` kept). `largest_rectangle` and `largest` return the first
  rectangle in that canonical order, deterministically across thread counts and
  vertex winding orders.
- **Sliding optima:** A simple polygon cannot have a 1D translation continuum
  of globally largest rectangles. Proof: if `R(s) = R_0 + s v` (`s in [0, d]`,
  `d > 0`, `v != 0`) lies in `P` with width `W`, height `H`, and area `W H`,
  then `P` contains `U = union_{s in [0, d]} R(s)`. If `v` is parallel to a
  side of `R_0`, `U` is a larger rectangle of area `(W + d |v|) H` or
  `W (H + d |v|)`. Otherwise rotate `R_0` so `R_0 = [0, W] x [0, H]` and
  `v_x, v_y > 0`; at `R(d/2)` the top-right and bottom-left corners are
  strictly inside `U`, while the bottom-right corner lies on the slanted edge
  `v_y x - v_x y = v_y W`. Rotating `R(d/2)` about its center by a small angle
  `theta` gives signed boundary function
  `f(theta) = f(0) cos(theta) + f'(0) sin(theta)` with `f(0) > 0` and
  `f''(0) = -f(0) < 0`, so choosing small `theta != 0` with
  `theta f'(0) <= 0` moves both slanted-edge corners strictly into `U`. Thus
  all four corners lie strictly inside `U <= P` and the rotated rectangle can
  be strictly enlarged. If any algebraic family ever has constant area over an
  orientation interval, `FamilyEngine::maxima_on` reports its closed endpoint
  placements.

### Verification

- **Independent exact references:** On `G3-01-rebate-collinear` (`21844/100`),
  `G3-02-setbacks-same-line` (`240`), `lattice-26` (`417/25`), `lattice-38`
  (`8`), their exact `3-4-5` rational rotations, oblique collinear wall,
  H-shape ties (`20`, 2 ties), pinched flush-edge box (`60`, + `3-4-5`
  rotation), and two-room isolated pinched tie (`60`, 2 ties), the full and
  pruned (1 and 2+ threads) public solvers agree exactly on canonical tie lists
  and areas, report `invalid_candidates == 0`, match brute-force `F1`/`F2`
  enumeration and `TypeF::set_reference_generation(true)`, and are never
  exceeded by `pattern_reference.hpp`.
- **Perturbation limits:** `experiment_collinear 40 1` confirmed 42/42 polygons
  consistent with `1e-5`/`1e-7` general-position perturbation limits, 42/42
  exact full/pruned area agreement, and 2,285/2,285 exact staircase gaps.
- **Registered regressions and downstream entry points:**
  - `test_general_position` verifies direct public solving (without
    `AllowCollinearScope`) on all collinear fixtures above alongside
    `collinear_triple`, `require_general_position`, and
    `without_straight_angles`.
  - `test_regressions` includes the double flush-edge `TypeB3::end_of_I`
    regression (exact area `81`).
  - `examples/largest_rectangle` solves the non-consecutive collinear polygon
    directly and verifies rejection of degenerate (`bowtie`) and 180-degree
    (`straight angle`) rings.
  - `tools/general_corpus.py` promotes `g1-collinear` to an accepted smoke
    fixture while keeping `reject-g1-bowtie` and `reject-g1-straight` as
    rejected `prs::SimplePolygon` fixtures.
