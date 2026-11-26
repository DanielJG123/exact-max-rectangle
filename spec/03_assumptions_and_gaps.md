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
- **The O(n) construction in §4.1 is under-specified, not shown wrong.** Read literally
  at the level of vertices ("if v_x < t_x, ignore v"), it would drop staircase vertices.
  - Example: the chain enters the band to the right of and below a vertex v0 that is on
    the final staircase, then climbs to v0. 401 such points arose in the corpus.
  - The paper's companion rules repair this: append the incident edge's oblique part
    together with v, and remove the portion violated by v. Traced by hand on two of
    these cases, they give the correct staircase.
  - The sketch is plausibly correct under the reading "merge each chain edge at the end
    of the staircase: remove the dominated suffix, then append the edge's visible part".
    It does not say how to clip the chain to the band between the feet; points below
    δ̄(u) must not enter the staircase.
  - It has no proof. We have not implemented this reading yet.
- **Current implementation.** `staircase.hpp` uses an exact slab sweep over the same
  chain, O(n²) worst case, within the O(kn² log n) budget.
  - Every staircase equals the definition evaluated over the whole boundary. This
    confirms the premise that only the chain from η̄(u) to δ̄(u) matters.
  - Next: implement the edge-merge reading of the O(n) traversal and compare it with the
    definition on the same corpus. If it always agrees, switch to it.
- **Visibility regions (Lemma 11)** are computed with Joe and Simpson's Algorithm 1
  (pedestrian-ray-shooting `visibility.hpp`). This closes G2.
