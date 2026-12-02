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
- **F8. The corner at u itself, on either edge at u.** At a case (1) event (u and v
  aligned horizontally, segment uv in P), the paper finds the pair (e1, e2) that becomes
  h-misaligned "using ray-shooting queries with eta(u) and lambda(v)". Those rays give
  the edges beyond u and v. But just before or after the event, a horizontal chord near
  u ends on an edge at u on one side of the event (always, if u is convex and the ray
  leaves P at once). So the pair that becomes misaligned can include an edge at u
  (or v). We therefore take as e1 the foot of eta(u) when it exists, and also each of
  the two edges at u; likewise for e2 at v.
  - The corner is then at u, and the downward ray starts at u. If that ray leaves P at
    once, the side below the corner is, near the event, a short chord at u between its
    two edges. So el (er) is the other edge at u.
  - This is O(1) more DSs per event, so the bound is unchanged.
  - Evidence: on `comb(1, 405)` (polygon 5 of `test_type_f`), Z = {e1 0, e2 5, el 1},
    with edges meeting pairwise at the convex vertices 0 and 1, is feasible in chart 1
    for t in about (0.598, 1.718). It has BCs at areas 1.09068 and 1.09845, which
    `evaluate(Z)` finds. Without F8, `run()` never builds Z: no event even tries the pair
    (0, 5). With F8 it is built at the event where edge 0 turns horizontal (u = 1,
    v = 0), and polygon 5 passes.
- **F9. "A cc on an end vertex" exactly.** The BC orientations, where a corner is at an
  end w of its edge e, are the roots of (corner - w) . (direction of e). For a corner on
  the line of e this vanishes only at w. Our first version compared one coordinate
  (for example T = w_y for the top-right corner). That also vanishes all along e when e
  is horizontal, so the brute force took an interval end where e turns horizontal for a
  BC. Evidence: `star(7, 404, 0.3)` (polygon 4), Z = {0, 5, 2, 3} at chart 2,
  t = 3.329: edge 0 turns horizontal there, and no corner is at a vertex. The same
  rectangle under its other labellings shows no BC there.
- **F11. A side flush with an edge of Z.** Section 7 lists the BCs of F1 as Z1 + {u}
  (types D2 or E3), Z1 + {er} (type F2), and a cc on an end vertex. We read "Z1 + {er}"
  as allowing er to be an edge already in Z. The free bottom-right corner can reach el
  itself, when el is horizontal and the bottom side lies along el, or e2, when e2 is
  vertical. These orientations are isolated (el horizontal, or e2 vertical), so they are
  BCs. An F2 DS with four distinct edges never contains them.
  - Evidence: on ProjectMIR's corpus case G2-random5-s101 (a convex pentagon), every
    F1 and F2 DS with distinct edges gives at most 23.959080618438. ProjectMIR's
    recorded type-F optimum is 24.16007555247858.
  - That optimum is F1 Z = {2, 0, 4} at the orientation where edge 4 is horizontal
    (chart 1, t = 0.577278): 24.160075552479.
  - Likewise G2-random5-s102: 7.370086 without F11, 7.391549297891 with it; recorded
    7.391549297890926.
  - In a convex polygon, the largest rectangle often has a side on an edge, so these
    configurations are common there.
- **F10. Sides in lowest terms.** The sides of Gamma_theta(Z) are built as compositions
  of rational functions. Without cancelling common factors (degree 28 for F2), they read
  0/0 at common roots, and a real rectangle looked degenerate. Sides and areas are now
  reduced by the polynomial gcd. Evidence: polygon 6, three F2 DSs whose maximum is at
  such a point. Main's families.hpp found the same thing for types B to E (spec/03
  3.14, commit 60873a8).

- **F12. A corner pinned at a vertex of el or e2 (issue #127).** Gamma's rule only clamps
  c to the ends of e1. At a fixed orientation the area is W(s) H(s), with s the position of
  c on e1. Its largest value on the segments is at the midpoint, clamped to the interval of s
  where all three corners are on their closed edges. So the clamp can also stop at s where
  the bottom-left corner is at an end of el, or the top-right corner at an end of e2. That
  holds over a whole range of orientations, not only at a BC. The area of that pinned family
  has its own local maxima, which are neither Gamma's critical points nor its BCs.
  - Four more F1 shapes are evaluated for every F1 DS: ElA and ElB (bottom-left at the start
    or end of el) and E2A and E2B (top-right at the start or end of e2). With the corner at w,
    the left (right) side is the vertical line through w. c is on the line of e1 there, and
    the remaining corner is on the line of e2 (el). Feasibility alone decides, with no
    in-force test as for Mid, EndA and EndB. A feasible pinned rectangle is a rectangle in P,
    so extra candidates cannot raise the maximum above the true one.
  - The BCs of a pinned shape are c at an end of e1, the other corner at an end of its edge,
    and the F11 flush orientations. The pinned corner has no BC condition.
  - **Deduplication.** The rectangle depends on the vertex only, so the end of edge k and the
    start of edge k + 1 give the same DS. Each is kept once, as the start of the edge leaving
    the vertex (`TypeF::canonical`), unless that edge is already in Z.
  - **Chart filter (`TypeF::pin_fits`, exact).** The pinned corner's quarter-turn wedge must
    lie in P's angle at w, and c must be reached from w along the wedge's side towards e1.
    The chart is skipped when the arcs of orientations allowed by these conditions and the
    chart's own arc do not meet pairwise. This is why the bounds use the vertex (not the
    whole edge) for a pinned corner.
  - **Evidence.**
    - `S8-valtr16-000` (local corpus, §9.7): 43.647953198246782 before, 43.648342843845228
      after, the value ProjectMIR recorded. The optimum has its bottom-left corner pinned at a
      vertex, c on one edge and the top-right on another, at an interior critical point of
      the pinned family.
    - 300 random convex polygons with integer vertices in [-20, 20]^2 (6 to 10 vertices):
      58 got a larger area, all type F, and one that had returned no rectangle now returns
      one. An independent numerical reference solves a concave program per orientation and
      maximises over the orientation. It matches the new area on all 300 polygons (relative
      difference at most 3e-11); the old areas were below it on those 59.
    - Regression: `test_regressions`, issue #127. A convex heptagon has exact optimum
      361152/625 with rational corners (538.8966 before), and its mirror image is checked
      too. Both use the full and the pruned solver.
  - **Cost.** On `S8-valtr16-000`, pruned mode evaluates 756 DSs instead of 475. It takes
    about 1.3 times as long, and so does full mode.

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
- **Space (a departure from Lemma 22, review 4).** Lemma 22 uses O(n) space. `generate()`
  keeps the full-turn left and right foot partitions of every vertex at once (2(n - 1)
  horizontal alignments per vertex in general position, so Theta(n^2) breakpoints), and
  holds every vertex's case-(2) candidates and the determining sets together, O(n^3) at
  most. This buys the parallel evaluation (each vertex is independent); processing one
  vertex at a time would restore O(n^2) or less, at the cost of that structure.

**Feasibility by ray shooting, O(log n) (revised 2026-11-27).** Lemma 22 checks
feasibility by ray shooting in O(log n). The O(1) orientations per DS are algebraic, so
the shots have coordinates in Q(t*).
- **Our first version** decided feasibility by an O(n) scan in Q(t*), because
  pedestrian-ray-shooting took rational coordinates only. The scan checks that no edge
  meets the open rectangle and that the centre is inside.
- **Now:** pedestrian-ray-shooting has `FieldRayShooter<FT>` (c89407d, branch
  `field-ray-shooting`). It shoots from a known edge or vertex, with coordinates in any
  exact field. It needs no point location, and a query is the existing walk of O(log n)
  triangles.
- **`TypeF::feasible`:**
  1. O(1) checks: nondegenerate sides, R > L and T > B, and each corner on its closed
     edge.
  2. Four shots along the sides: from the top-left corner (on e1) rightward and downward,
     from the top-right (on e2) downward, and from the bottom-left (on el) rightward.
     Each shot must reach the next corner (t* >= 1).
- **Why four shots suffice:** P is simple, so a closed curve in P bounds a region in P.
  So the closed rectangle is in P exactly when its four sides are.
- **Other ray shooting:** the event-related shots stay at rational orientations.
- **The scan is kept** as `feasible_by_scan`:
  - `set_cross_check(true)` runs both at every check and counts disagreements;
  - `CHOI_F_FEASIBILITY_SCAN=1` makes `feasible` use the scan alone, for comparisons.

Evidence:
- **`test_type_f`, polygons 0 to 6,** with the cross-check on: 0 failures. Of the
  feasibility calls made by run() and the brute force, 568,106 were compared with the
  scan, with 0 disagreements. In run(), 45,484 checks made 3,251 shots; most checks end
  at the O(1) stage. The shots crossed 1.8 to 3.1 triangles on average, at most 7. The
  cross-check roughly doubles the test's time (polygon 3: 108 s, against 41 s before).
- **Corpus:** `experiment_largest` gives byte-identical output with ray shooting and with
  `CHOI_F_FEASIBILITY_SCAN=1`. That is 89 per-type results on 25 rings, 25 of them type F.
  The comparison with ProjectMIR stays at 23 compared, 0 failing. Wall time is unchanged
  (98 s and 95 s), since feasibility is a small part of F's cost on these small polygons.
- **Scaling** (`experiment_f_feasibility`, 200 shots per polygon from points of random
  edges with parameters in Q(t*), along a local axis, quadratic t*):

| Polygon | n | Triangles per shot (mean) | Largest | us per shot | us per O(n) scan |
|---|---|---|---|---|---|
| star | 16 | 2.50 | 12 | 43 | 788 |
| star | 128 | 3.56 | 32 | 65 | 6,138 |
| star | 1,024 | 2.58 | 46 | 56 | 49,430 |
| star | 2,048 | 2.64 | 50 | 59 | 99,760 |
| comb | 18 | 2.40 | 9 | 44 | 854 |
| comb | 130 | 4.39 | 27 | 73 | 6,350 |
| comb | 1,026 | 4.84 | 40 | 87 | 49,022 |
| comb | 2,050 | 6.88 | 44 | 121 | 100,474 |

  From n = 16 to 2,048 the scan's time grows 127 times, linearly. A shot's mean grows at
  most about 3 times, and its largest grows by about 5 triangles per doubling of n,
  consistent with O(log n).

**Evidence.** `test_type_f` takes its polygons one at a time (`test_type_f 7 P` runs
polygon P). Each run compares with a brute force over every F1 and F2 DS, which
canonicalises F2 labellings (reading F1):
- run()'s maximal configurations equal the brute force's, exactly;
- every brute-force BC is among run()'s;
- feasibility agrees with ray shooting at rational samples.

| Polygon | Shape | DSs (feasible) | MCs | BCs | Time | Result |
|---|---|---|---|---|---|---|
| 0 | star(6, 400, 0.8) | 720 (51) | 0 | 27 | 153 s | 0 failures |
| 1 | star(8, 401, 0.3) | 2,688 (30) | 0 | 26 | 348 s | 0 failures |
| 2 | comb(1, 402) | 720 (14) | 0 | 9 | 48 s | 0 failures |
| 3 | star(6, 403, 0.8) | 720 (40) | 0 | 21 | 36 s | 0 failures |
| 4 | star(7, 404, 0.3) | 1,470 (76) | 2 | 46 | 93 s | 0 failures |
| 5 | comb(1, 405) | 720 (14) | 0 | 9 | 37 s | 0 failures |
| 6 | star(6, 406, 0.8) | 720 (45) | 0 | 30 | 39 s | 0 failures |

How the failures were resolved:
- polygon 6 by F10;
- polygon 5 by F8;
- polygon 4 by F9 (the brute force was at fault there, sharing `bc_polys` with the
  algorithm).

**Coverage.** Maximal configurations (interior critical points) are rare on these
polygons: 2 in all. Almost every F optimum here is a BC.

**Run time.** A whole default run (8 polygons) takes over 25 minutes, so the test is
run one polygon at a time.

**Corpus.** `experiment_largest_f` (main's `largest_by_type` plus type F) against
ProjectMIR's recorded exact results (`tools/compare_projectmir_results.py`): 23 cases
compared, 0 failing. All five cases whose recorded optimum is type F match to double
precision:
- G1-01-taper 146.01;
- G1-02-chamfer 197.12;
- G2-triangle64 6;
- G2-random5-s101 24.16007555247858;
- G2-random5-s102 7.391549297890926.

The last two needed F11.

## 6.3 For spec/03

- G3: answered by the case-(2) method in 6.2.
- G1 for type F: full turn with fixed roles (reading F1).
