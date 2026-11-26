# 4. Library 1: ray shooting in a simple polygon

## 4.1 Contract required by the paper

O(n) space, O(log n) query, any point of P as source, any direction (arXiv Lemma 8,
Sec. 1). Preprocessing O(n) in the paper; O(n log n) accepted (U2).

## 4.2 Semantics (exact, closed polygon)

P is the closed region bounded by the polygon. For source s in P and direction d != 0,
the ray is r(t) = s + t d, t >= 0.

- **Foot parameter:** t* = sup { t >= 0 : r([0, t]) is a subset of P }. This is the
  paper's "until it escapes P for the first time".
- **Foot:** r(t*).
- **Consequences, all required:**
  - A ray running along an edge stays inside P (the edge is in P).
  - A ray that grazes a reflex vertex continues (side contacts are exactly this).
  - A ray from a vertex or an edge point into the exterior has t* = 0.
- **Answer:** t*, the foot, and the feature hit:
  - an edge, plus whether the foot is interior to it;
  - or a vertex, with the incident edge through which the ray escapes.
- **Length query:** `reaches(s, d, L)` returns whether t* |d| >= L. This is the test
  used in Lemma 8 and in every rectangle-side feasibility check. Exact, with no
  tolerance.

Open semantic point: at a vertex hit the ray may continue (grazing) or escape. The
decision depends on the two incident edges' sides relative to the ray. Specify it
as an exact orientation predicate and test every case: convex vertex, reflex vertex
grazing on each side, and reflex vertex entering the exterior.

## 4.3 Number model

- **Kernel template** `K` with ring operations and an exact sign.
- **Instantiations:**
  - `double`, for development only, never trusted;
  - `Rational` (input coordinates are binary64, so exact rationals);
  - ProjectMIR's algebraic kernel, for sources and directions defined by algebraic
    angles and feet.
- **Predicates needed:** orientation of (point, point, point), and the side of a
  ray relative to a point. Each one is a polynomial sign of bounded degree.
- **Requirement:** predicates are the only geometric decisions, and every one is
  exact.

## 4.4 Algorithm

The paper names Hershberger and Suri, "A pedestrian approach to ray shooting: shoot
a ray, take a walk" (J. Algorithms 18(3), 1995). From memory (to verify by reading
the paper before coding):

- It builds a triangulation of P, with Steiner points, such that any segment in P
  crosses O(log n) triangles.
- A query is a point location followed by a walk along the ray.

Alternatives that meet the same contract, also to verify before use:
- Chazelle and Guibas (1989), visibility and intersection problems in plane geometry;
- Chazelle, Edelsbrunner, Grigni, Guibas, Hershberger, Sharir and Snoeyink (1994),
  ray shooting via geodesic triangulations.

Plan:
1. **Read [12] in full.** Write its construction as pseudocode in this folder,
   with every predicate it uses listed.
2. **Base triangulation:** O(n log n), by monotone decomposition or similar. Our
   own code, not copied from any library.
3. **Low-stabbing-number structure:** per [12].
4. **Point location for the start triangle:**
   - Sources are often vertices or points on a known edge (see 02, Sec. 2.4).
   - Provide `shoot_from_vertex(v, d)` and `shoot_from_edge(e, s, d)`, which find
     the start triangle by an angular search around v, or the triangle on e. These
     need no general point location.
   - General `shoot(s, d)` uses a point-location structure, O(log n).
5. **The walk:** each crossing decided by exact predicates; it handles passing
   through a triangle vertex exactly.

## 4.5 API sketch

```cpp
template <class K> class RayShooter {
 public:
  explicit RayShooter(const SimplePolygon<K>& polygon);   // O(n log n), O(n) space
  RayHit<K> shoot(const Point<K>& s, const Vector<K>& d) const;
  RayHit<K> shoot_from_vertex(VertexId v, const Vector<K>& d) const;
  RayHit<K> shoot_from_edge(EdgeId e, const Point<K>& s, const Vector<K>& d) const;
  bool reaches(const Point<K>& s, const Vector<K>& d, const K& length) const;
  QueryStats last_stats() const;   // triangles visited, for the O(log n) check
};
```

Input checks, failing loudly:
- the polygon is simple;
- no three vertices are collinear, under D1(a);
- the source is in P.

## 4.6 Tests

| Kind | What |
|---|---|
| Oracle | O(n) brute force with the same exact semantics on every query. ProjectMIR `paper_rays.hpp` as a second oracle for axis rays at algebraic angles. |
| Semantics | Hand cases for every item in 4.2: along an edge, grazing reflex vertex on each side, hitting a convex vertex, source on a vertex / on an edge / inside, ray immediately outside. |
| Random | Random simple polygons (the corpus generators: star, spiky, two-opt), random sources and directions, including directions through vertices. |
| Invariance | Mirror, quarter turn, rational rotations (3-4-5, 5-12-13): same features hit. |
| Complexity | Triangles visited per query vs n on growing polygons, including spirals: must grow like log n. Build time and memory vs n. |
| Fuzz | Long randomized runs comparing with the oracle; any disagreement saved as a fixture. |

## 4.7 Done when

- The oracle agrees on every test, the semantics cases pass, and the complexity
  measurements are consistent with O(log n) queries and O(n) space.
- The API is documented.
- The pseudocode from [12] is checked against the code, line by line.
