# Why the O(n) staircase construction is correct on u's visibility polygon

Reading R3 of spec/03, now the construction in `staircase()`; tested against the sweep by `test_staircase_construction`. Section 4.1 of Choi, Lee and Ahn (CGTA 94, 2021).

## Setting

Work in the local axes C_theta, where the staircase hangs from u into the closed lower-left
quadrant Q = {p : p_x <= u_x, p_y <= u_y}. Here u is a reflex vertex, theta is in the interval I of
Section 4.3, and a small neighbourhood of u in Q lies in P. The interval I is also what makes
our quadrant check pass. R(u, p) is the closed axis-aligned rectangle with diagonal up. The
paper's definition: p is in S(u) when R(u, p) lies in P, but R(u, q) does not lie in P for any
q in P with q_x < p_x and q_y < p_y.

Order points of Q by **angle at u**, measured from the leftward direction (angle 0) to the
downward direction (angle pi/2). For p in Q write p - u = (-a, -b) with a, b >= 0. The angle is
atan(b/a). Say q **dominates** p when q_x > p_x and q_y > p_y: q is strictly closer to u in both
coordinates, so R(u, p) contains q in its interior.

## Lemma A: only the visible part of the boundary matters

R(u, p) lies in P if and only if R(u, p) lies in V(u).

Proof. V(u) is contained in P, which gives "if". For "only if": R(u, p) is convex and contains
u. So for every x in R(u, p), the segment ux lies in R(u, p), hence in P, so x is in V(u). ∎

So S(u) computed in P equals S(u) computed in V(u). Test evidence: the sweep run on the
visibility polygon gave the same staircase on all 22,200 tested cases.

## Lemma B: in V(u), the chain from the left foot to the down foot runs in angular order

V(u) is star-shaped with u in its kernel. Walking its boundary counterclockwise moves
monotonically in angle around u. The walk goes along edges, and along windows, which are
radial segments at a constant angle. The left foot (on the leftward ray from u) has angle 0
and the down foot has angle pi/2. So the counterclockwise chain between them lies in Q, and its
angle never decreases. ∎

This is the property the raw boundary of P lacks. A spike or dip hidden from u makes the raw
chain go backwards in angle. That is exactly where the end-only rules failed.

## Lemma C: the staircase is in angular order

Take two staircase points s before s' (s'_x > s_x and s'_y < s_y). Then a' < a and b' > b, so
b'/a' > b/a: s' has the larger angle. ∎

## Lemma D: adding a point with the largest angle so far

Let T be the staircase of a set of points, all with angle at most that of a new point c, and let
t be T's last point.

1. If c_x < t_x, then t dominates c (or the two lie on one ray at the same angle, where the
   nearer one dominates). So c changes nothing, and the paper's rule "if v_x < t_x, ignore v"
   is correct.
   Proof: otherwise c_y >= t_y with c_x < t_x. That gives a_c > a_t and b_c <= b_t, so c has a
   smaller angle than t. Contradiction.
2. If c is dominated by any point of T, it is dominated by t, and c_x < t_x. So case 1 catches
   every point that should be ignored.
   Proof: take s in T dominating c. If s = t we are done. Otherwise t comes after s, so
   t_x > s_x > c_x. If t_y <= c_y, then a_t < a_c and b_t >= b_c, so t's angle exceeds c's.
   Contradiction.
3. The points of T that c dominates form a **suffix** of T (the paper's "remove the portion
   violated by v", at the end).
   Proof: let c dominate s, and let s' come after s in T. Then s'_y < s_y < c_y. If
   s'_x >= c_x, then a' <= a_c and b' > b_c, so s' has a larger angle than c. That
   contradicts the choice of c. So s'_x < c_x, and c dominates s'. ∎

## Theorem

Walk the boundary of V(u) counterclockwise from the left foot to the down foot and apply the
paper's rules: append, ignore, or pop the dominated end and append, with edge parts appended
as oblique segments. The result is S(u).

Proof. By Lemma B the walk visits the points of the chain in non-decreasing angle; an edge is a
continuum of such points. By Lemma D each new point either changes nothing (and the rule
ignores it), or removes a suffix of the current staircase and is appended. Lemma D applies
pointwise to every point of an edge, so an edge's points remove a union of suffixes, which is
again a suffix. Its undominated part is appended as an oblique segment. By induction the
result is the staircase of the whole chain. By Lemma A that is S(u). ∎

Windows add nothing. A window starts at a reflex vertex w and goes radially outward, and w
dominates every point of the window beyond it. The two rays from u are the one exception, and
our input check excludes them as degenerate.

## Running time

Joe and Simpson's algorithm builds V(u) in O(n), and V(u) has O(n) size. Each chain point or
edge piece is appended at most once and popped at most once, and each step is O(1) in exact
arithmetic. The paper notes the same: "each vertex or each edge appear on the staircase at
most once". So the total is O(n).

## Why this is what the paper means

- Lemma 7's proof says "a ray event occurs only if eta(u) or delta(u) meets a vertex of V(u)".
- The event map (Lemma 8) precomputes V(p) for every vertex p, in angular order.
- At a ray event, Lemma 9 constructs S(q) for the new tip q. With V(q) already in the event
  map, that construction is a single O(n) walk.

## Notes for the code

- Reading R1 (clip to the band) becomes unnecessary: by Lemma B the chain already lies in Q.
  Clipping below the down foot is harmless and can stay as a guard.
- Reading R2's special handling for edges that come back into view is never needed on V(u).
  Points arrive in angular order, so the plain rules are enough.
