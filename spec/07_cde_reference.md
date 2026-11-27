# 7. Brute-force references for types C, D and E

Journal Sections 5 and 6, Fig. 1 and 2 (arXiv Sections 5 and 6, Fig. 6 to 8). This file
holds our readings. Points that belong in spec/03 are listed at the end.

## 7.1 The reference

`tests/pattern_reference.hpp`, tested by `tests/test_pattern_reference.cpp`. Like
`b_reference.hpp`, it uses no staircase, event map or queue. It is written once for every
contact pattern, not once per type.

**Patterns.**
- A pattern says which sides carry an sc and which corners carry a cc.
- The canonical subtypes follow the definitions of Section 2.2, drawn with the
  definition's sc on the top side:

| Subtype | Definition (Section 2.2) | Canonical pattern |
|---|---|---|
| C1 | ccs on opposite corners c, c'; an sc on a side e at c | sc T; cc TR, BL |
| C2 | C1 and an sc on the side at c' adjacent to e | sc T, L; cc TR, BL |
| C3 | C1 and an sc on the side opposite to e | sc T, B; cc TR, BL |
| D1 | an sc on a side e, a cc on each end of e, and another cc | sc T; cc TL, TR, BL |
| D2 | an sc on e, a cc on each end of e, an sc on the side opposite to e | sc T, B; cc TL, TR |
| E1 | an sc on a side e, a cc on each end of the opposite side e' | sc T; cc BL, BR |
| E2 | E1 and another sc on a side other than e and e' | sc T, L; cc BL, BR |
| E3 | E1 and another cc on an end of e | sc T; cc TL, BL, BR |
| B1 to B3 | (cross-check with b_reference.hpp) | sc T, R, B, L / sc T, R, B; cc BL / sc T, R; cc BL |

- **Placements.** A placement is an image of the pattern under one of the eight
  symmetries of the square (four turns, with and without a mirror) that has an sc on
  the top side. That sc is u.

**The rectangle.**
- **Unknowns.** In the axes C_theta (chart q, t = tan(theta - q pi/2)) the unknowns are
  the sides T, R, B and L. Each contact is a linear equation in them, with coefficients
  polynomial in t:
  - sc vertex w on the top side: T = w_y (likewise for the other sides);
  - cc at corner (X, Y) on the edge E1 E2: dY X - dX Y = E1x dY - E1y dX.
- **Four contacts.** The sides follow by Cramer's rule, as quotients of polynomial
  determinants.
- **Three contacts** (C1 and E1; B3 in the cross-check). Gamma_theta(Z) is the largest
  axis-aligned rectangle satisfying Z (Section 2.3). Along the free direction the area
  is a quadratic. Its largest value is at the vertex of the quadratic (the paper's
  midpoint rule for B3 and C1), or at a cc on an end vertex of its edge.
  - The reference takes the vertex and each "cc on an end vertex" as separate shapes.
  - So the largest area is the largest over the shapes. A local maximum of one shape
    need not be an LMR.
  - Where the quadratic is convex, its vertex is a minimum. That shape is then still a
    valid rectangle, never the largest.

**Feasibility and maxima.**
- Feasibility is computed as in `b_reference.hpp`:
  - the roots of every polynomial at which it can change: a vertex on the line of a
    side, a corner on the line of an edge, a corner at an end of its edge, a degenerate
    side;
  - one rational sample per gap;
  - a first stage over the contact conditions alone.
- **Local maxima:** critical points and the ends of feasible intervals, joined across
  charts. Ends where the area is 0 (no rectangle) are not reported.
- **Pruning (sound):** the contacts of a rectangle in P see each other through its
  interior, so sc vertices are reflex vertices visible from u and from each other. Each
  cc's edge has a part visible from u.

## 7.2 Placements the paper describes

(Filled in after the run: which placements occur, and which the text and figures show.)

## 7.3 Evidence

(Filled in after the run.)

## 7.4 For spec/03

(Filled in after the run.)
