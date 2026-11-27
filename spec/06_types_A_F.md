# 6. Types A and F: readings and evidence

Section numbers are the journal's (CGTA 94, 2021) unless marked arXiv. Points that belong
in spec/03 are collected at the end of this file instead of editing it.

## 6.1 Type A (Section 3, Lemmas 2, 4 and 5)

`include/choi/type_a.hpp`, tested by `tests/test_type_a.cpp`.

**What the paper says.** A DS of type A is exactly two corner contacts at opposite
corners, on convex vertices (Lemma 2). Every LMR of type A is a square (Lemma 4).
Lemma 5's proof:
- build the ray-shooting structure;
- for each convex vertex v, compute the list L of vertices visible from v using V(v);
- for each convex v' in L, check the square with diagonal vv' side by side, with one
  ray-shooting query per side from an endpoint along it. The side is in P exactly when
  the ray is at least |vv'|/sqrt 2 long.
- If all four sides are in P, the square is in P, because P is a simple closed curve.
  Return a square of maximum area.

**Implementation.** As written, with these details:
- **Queries.** Every side of the square has v or v' as an endpoint, so all four queries
  start at a polygon vertex (`shoot_from_vertex`, no point location). The direction is
  the vector to the side's other end, so "at least |vv'|/sqrt 2" becomes "foot parameter
  t >= 1", exactly.
- **Coordinates stay rational.** The other two corners are m +- (-d_y, d_x), with m the
  midpoint and d half the diagonal.
- **Visibility.** V(v) is Joe and Simpson's (`prs::visibility_from_vertex`), as in
  spec/03 3.5.

**Readings.**
- **A1. Pairs.** The proof iterates over v and then v' in L(v), so each unordered pair
  is visited twice with the same square. We check each pair once (v < v'). This
  changes nothing in the output.
- **A2. L(v).** We take L(v) to be the vertices on the boundary chain of V(v), including
  v's two neighbours at the chain's ends. A square whose diagonal is an edge of P has a
  corner on each side of that edge, so one corner is outside P and the ray test rejects
  it. Including the neighbours changes nothing either.
- **A3. Output.** All squares in P are returned, with the maximum area. Not every such
  square needs to be an LMR (another contact may allow a larger nearby rectangle). The
  lemma only needs the largest, and the largest square in P is a largest type-A LMR by
  Lemmas 2 and 4.
- **A4. Boundary contact.** The polygon is closed. A square touching the boundary along
  a side, or at another vertex, counts as inside. This matches the ray semantics
  ("grazing a reflex vertex continues", "a ray along an edge stays inside").

**Evidence.** The brute force takes every pair of convex vertices, with no visibility
pruning and no ray shooting. It tests containment exactly: the closed square is in the
closed polygon exactly when no edge meets its open interior and its centre is inside.
Results:
- **Default run (60 polygons):** 9 squares in 9 polygons; 2,312 convex visible pairs
  checked with 2,905 queries; the same set of squares and the same maximum in every
  polygon; 0 failures.
- **300 polygons:** 37 squares; 0 failures.
- **By hand:** in the unit square, both diagonals give the polygon itself, with area 1.

The polygons are nearly circular stars (radii in [0.9, 1]), nearly convex stars, spiky
stars, combs and spirals. On a circle, the square on any chord has its other two
corners on the circle, so the nearly circular stars give many squares that are only
just inside or just outside.

## 6.2 Type F (Section 7, Lemmas 19 to 22)

`include/choi/type_f.hpp`, tested by `tests/test_type_f.cpp`.

**What the paper says.**
- **DSs.** F1 is Z = {e1, el, e2}: ccs on three corners. F2 is {e1, el, er, e2}: ccs on
  all four corners.
- **Gamma_theta(Z) for F1.** The top-left corner is at the midpoint c of wt, or at the
  endpoint of e1 closest to it. Here w and t are the intersections of the line of e1
  with the lines of el and e2.
- **Alignment.** An edge pair is h-aligned (v-aligned) when a horizontal (vertical)
  segment in P joins them. A triplet (e1, el, e2) is t-aligned when a point x of e1 has
  lambda-bar(x) on e2 and delta-bar(x) on el, at theta or one of its quarter-turn shifts.
- **Lemma 20.** A triplet becomes t-misaligned only when (e1, e2) or (e1, el) becomes
  h- or v-misaligned, or when delta-bar(eta-bar(u)) meets p.
- **Events.** Case (1): two vertices aligned horizontally or vertically. Case (2):
  delta-bar(eta-bar(u)) meets p.
- **What happens at an event.** It gives O(1) DSs, found by ray shooting. For each DS we
  compute Theta_Z (the orientations of locally maximal area) and the BCs with a cc on an
  end vertex of an edge in Z, and check them for feasibility.

**Readings.**
- **F1. Orientations and roles (G1).** We take theta over the full turn, with fixed
  roles: the middle corner of F1 is top-left. A vertical-alignment event is a horizontal
  one a quarter turn away, and the quarter-turn shifts of case (2) are the four charts.
  So case (1) is every horizontal alignment over the full turn, with the chord as the
  top side.
  - An F2 rectangle has four labellings a quarter turn apart. At chart q+1, the new
    top-left corner is the old bottom-left: (e1, e2, el, er) becomes (el, e1, er, e2).
    The test compares DSs in a canonical labelling.
  - F1 has a single labelling: the middle corner is unique.
- **F2. Theta_Z over the full turn.** For each DS found, its local maxima are computed
  over all orientations, not only near the event.
- **F3. F1 shapes.** The paper's rule (midpoint, else closest endpoint) is piecewise. We
  compute each piece (midpoint, start of e1, end of e1) and keep a critical point only
  where its piece is the one in force. The switch between pieces happens where the
  midpoint passes an endpoint of e1, which is the BC "c on an end vertex of e1".
- **F4. Corners at vertices.** If the leftward (rightward) ray from u leaves P at once,
  the corner is u itself, and e1 (e2) is one of the two edges at u; both are tried. The
  downward ray then starts at u. This is the situation of the paper's convex case
  (Section 9, rays from the corner vertex), which Section 7 does not spell out.
- **F5. Which side of an event.** Lemma 21 detects a DS at the event where it first
  becomes misaligned, so we take the edges just before the event. Also taking those just
  after (`CHOI_F_BOTH_SIDES=1`) found nothing more on the first test polygon.
- **F6. Case (1) validity.** u and v count as an event when the segment uv is in P: the
  rightward ray from u reaches v just before or just after, or uv is an edge of P.
- **F7. Degenerate interval ends.** Where a feasible interval ends because the rectangle
  shrinks to a segment (for example, two corners meeting at a convex vertex), there is
  no rectangle, and no BC is counted.

**Case-(2) events: our method (gap G3).**
- **Candidates.** For each vertex u, the leftward foot eta-bar(u) stays on one edge
  between consecutive horizontal alignments of u with other vertices. Those are O(n)
  intervals, each with one ray shot at a rational orientation. On such an interval the
  foot is the intersection of the horizontal line through u with the line of that edge,
  so its x is a rational function of t. The foot's vertical line passes a vertex p at
  the roots of a polynomial of degree at most 2. That gives O(n^2) candidates (u, p).
- **Sorting.** The candidates of u are sorted, together with the foot's edge changes.
- **Ray shots.** The edge hit by the downward ray from the foot changes only at a
  candidate, or when the foot changes edge. So one ray shot per gap, from the foot at a
  rational orientation, gives that edge everywhere.
- **The test.** A candidate (u, p) is an event exactly when the edge hit just before or
  just after is incident to p. Just before or after, the downward ray passes next to p,
  and on at least one side it ends on an edge at p.
- **Cost.** O(n^2) candidates and shots per u, so O(n^3 log n) in total, as Lemma 22
  requires. The rightward foot lambda-bar(u) is handled the same way, for the edge er.

**Departure.** Lemma 22 checks feasibility by ray shooting in O(log n). The O(1)
orientations per DS are algebraic, and pedestrian-ray-shooting takes rational
coordinates only. So `TypeF::feasible` decides it exactly in the number field of that
orientation: corners on their closed edges, no edge meeting the open rectangle, and the
centre inside. That costs O(n). The output is the same; only the bound differs. Ray
shooting with algebraic coordinates would need a change to pedestrian-ray-shooting, which
is shared, so it is left as a question for the user. All event-related ray shooting
happens at rational orientations.

**Evidence.** (Filled in after the test run.)

## 6.3 For spec/03

- G3: answered by the case-(2) method in 6.2.
- G1 for type F: full turn with fixed roles (reading F1).
