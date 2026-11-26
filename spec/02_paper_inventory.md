# 2. Inventory of the paper's structures and procedures

arXiv numbering. "Source" is the work the paper cites for that piece, or "none" when
it gives no citation.

## 2.1 Data structures

| Structure | Where | Definition (paraphrased) | Size / build | Source |
|---|---|---|---|---|
| Ray-shooting structure | Lemma 8, Sec. 7, 8 | Given a point in P and a direction, return the foot of the ray (first point where it escapes P) | O(n) space, O(n) build, O(log n) query | Hershberger and Suri [12], "such as" (any structure with these bounds qualifies) |
| Visibility region V(p) | Sec. 1, Lemma 8, 11 | Points of P visible from p; for reflex p, its segments sorted in angular order | O(n) per vertex, O(n) time | none |
| C(p, q) | Sec. 4.2 | Vertices and segments of V({p,q}) intersected with D(pq) (the smallest disk containing segment pq), sorted in angular order w.r.t. p and q; for every pair of reflex vertices (Lemma 11's proof says each reflex p and each vertex q) | O(n) each, O(n) time, by cutting V(p) intersect V(q) with D(pq) | none |
| L(p, e) | Sec. 4.2 | Sorted angles at which a ray from a foot of p meets a vertex while that foot of p lies on edge e; each angle stores its vertex (exact ray symbols were lost in text extraction: re-read Sec. 4.2 in the PDF) | O(n) each, O(n log n) by sorting, computed from e intersect boundary of D(tp) for each vertex t | none |
| Event map | Lemma 11 | V(p) for each vertex + all C(p,q) + all L(p,e) | O(kn^2) space, O(kn^2 log n) time | none |
| Event queue Q(u) | Sec. 4.2, 4.3 | Priority queue of event orientations per reflex vertex u: step, ray, shift events and double-staircase events (two vertices of V(u) aligned horizontally) | O(n^2) per u | Adapted from Bae et al. [4] |
| Balanced BST T(u) | Before Lemma 12 | Extremal vertices and edges of S_theta(u) in order along the staircase | O(n), O(log n) update | none |
| Staircase S_theta(u) | Sec. 4.1 | Defined in Sec. 4.1; built in O(n) by one boundary traversal starting at a ray foot | O(n) | Construction given in the text |
| Double staircase | Sec. 4.3 | S_theta(u) and S_{theta+pi/2}(u), with u as the top side contact | | |
| f(t), g(t) | Sec. 4.4, 4.5 | f(t): upper tip of the step on S_{theta+pi/2}(u) aligned horizontally with tip t, by binary search, not stored. g(t): edge containing a ray foot of t | O(log n) query | |
| Hole structures | Sec. 8 | Chen and Wang ray shooting; Goswami et al. triangular range counting for emptiness | | [7], [10]; out of scope (S2) |

## 2.2 Events

| Event | Definition | Count | Where |
|---|---|---|---|
| Step events | merge, split, type change (A)/(B), tip disappearance, vertex added or deleted by rho(delta(u)) and rho(delta-bar(u)) | O(n^2) per u (Lemma 10) | Sec. 4.2, Fig. 3(b-d) |
| Ray events | delta(u) or delta-bar(u) meets a vertex of P: discontinuous change | O(n) per u | Fig. 3(e-f) |
| Shift events | step appearing/disappearing at a ray event | O(n) per ray event | Sec. 4.2 |
| Double-staircase events | two vertices of V(u) aligned horizontally | O(n^2) per u | Sec. 4.3 |
| E case (2) events | delta(q) meets delta(v) on an edge, routed from v's staircase to u's queue | O(kn^2) total | Sec. 6 |
| F case (1) | two vertices aligned horizontally or vertically | O(n^2) | Sec. 7 |
| F case (2) | rho(delta(u)) meets p, at theta and its three quarter-turn shifts | O(n^3) | Sec. 7, Lemma 23 |

## 2.3 Procedures per type

| Type | Procedure | Lemma (bound) | Uses ray shooting? |
|---|---|---|---|
| A | Squares with diagonal between visible convex vertices (Lemma 7: every type-A LMR is a square); each side checked by one ray-shooting query whose length must reach |vv'|/sqrt 2 | 8: O((n-k)n + (n-k)^2 log n) | Yes, 4 per square |
| B1 | Detect at step/shift events on S_theta(u) and double-staircase events; area formula in Sec. 4.4; interval J from last appearance times | 14, 15: O(kn^2 log n) | |
| B2 | As B1 plus changes of g(q); boundary containment check because e may not be on S(u) | 16 | Yes ("checking if the boundary of the rectangles are in P") |
| B3 | For each top sc u, each edge e and reflex v: O(1) maximizing angles, binary search on C(u,v), then boundary check | 17 | Yes |
| C | Four event cases (1)-(4), Sec. 5.1; area formulas Fig. 6 | 18, 19 | Yes, O(log n) feasibility |
| D | As C with base {u, e', e}; Fig. 7 | 18, 19 | Yes |
| E | Cases (1)-(2), Sec. 6; Fig. 8 | 20, 21 | Yes |
| F | Events of case (1) and (2); t-alignment; Fig. 9; only structure used is ray shooting | 22-25: O(n^3 log n), O(n) space | Yes, heavily |
| BCs | Fig. 10 (journal Fig. 2): 27 panels per ProjectMIR's inventory | | |

## 2.4 Ray-shooting query sites (input to library 1)

| Site | Source point | Direction | What is compared |
|---|---|---|---|
| Lemma 8 (A) | Convex vertex (corner of square) | Along a side of the square | Ray length vs |vv'|/sqrt 2 |
| B2, B3, C, D, E feasibility | Rectangle corner (algebraic point, may lie on an edge) | Along each side | Ray length vs side length |
| F case (1) | Vertex u or v | Axis direction of C_theta at an alignment angle | Edge hit (identity of e1, e2) and its foot |
| F case (1), second shot | Foot rho(u) (point on a known edge) | Axis direction | Edge hit (el, er) |
| F case (2) | Vertices u, p, and feet | Axis directions | Edge hits |
| Staircase construction at theta_0 | Reflex vertex u | Leftward and downward axis directions | Foot (start of traversal) |

Consequences for library 1: sources include vertices, points on edges and points
inside P; directions are given by algebraic angles; answers need the edge hit,
an exact foot, and exact comparison of the ray length with a given length.
