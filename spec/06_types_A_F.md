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

## 6.2 Type F

(Next.)

## 6.3 For spec/03

- G3 (type F case-(2) events): see 6.2 when done.
