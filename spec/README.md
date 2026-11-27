# ChoiExact: step-zero specification notes

Working notes for a from-scratch implementation of Choi, Lee and Ahn's algorithm,
following the paper's own structures (event map, event queues, ray shooting) instead
of ProjectMIR's locally certified substitutes. These are planning notes, not a
published document, and this folder is not under version control yet. It is meant
to become the root of the new repository later.

## Sources

| Short name | Document | Local copy |
|---|---|---|
| arXiv | Choi, Lee, Ahn. *Maximum-Area Rectangles in a Simple Polygon*. arXiv:1910.08686v1, 19 Oct 2019, 19 pp. | `ProjectMIR/docs/1910.08686v1 (1).pdf` (gitignored there) |
| journal | Choi, Lee, Ahn. *Maximum-area and maximum-perimeter rectangles in polygons*. Computational Geometry 94 (2021), doi:10.1016/j.comgeo.2020.101710 | `ProjectMIR/docs/Maximum-area-and-maximum-perimeter-rectangles-in-po_2021_Computational-Geome.pdf` |

Section, lemma and figure numbers in these notes use the **arXiv** version, as
ProjectMIR's docs do. The journal lemmas checked so far are the arXiv numbers
minus 3 (event map: arXiv Lemma 11, journal Lemma 8; F: arXiv Lemmas 22 and 24,
journal 19 and 21). Check any other lemma before relying on that offset.

## Files

1. [01_scope_and_decisions.md](01_scope_and_decisions.md): what "as Choi intended"
   means here, the decisions taken, and the ones still open.
2. [02_paper_inventory.md](02_paper_inventory.md): every data structure, procedure
   and lemma the algorithm relies on, with the paper's cited source and complexity.
3. [03_assumptions_and_gaps.md](03_assumptions_and_gaps.md): stated and unstated
   assumptions, places where the paper is silent or ambiguous, and what each one
   forces us to decide.
4. [04_lib1_ray_shooting.md](04_lib1_ray_shooting.md): the specification of the
   first library, ray shooting in a simple polygon.
5. [05_staircase_construction.md](05_staircase_construction.md): why the paper's O(n)
   staircase construction is correct when it traverses the boundary of V(u).

## Prior analysis to reuse (in ProjectMIR)

ProjectMIR already contains a close reading of the paper. Read these before
re-deriving anything:

- `docs/paper-to-code.md`: section-by-section map of the paper.
- `docs/staircase-specification.md` section 9: open questions Q1 to Q10 (B2
  `g(q)` scheduling, the delta-bar(t) vs delta-bar(v) inconsistency in E, the suspected
  "convex" wording error in B3/C1, the BC inventory, and others).
- `docs/candidate-coverage.md`: inventory of the journal's 27 illustrated breaking
  configurations (journal Fig. 2, arXiv Fig. 10).
- `docs/paper-generators.md`: how C, D, E, F were read and where interpretation
  was needed.
- `cpp/src/exact_number.hpp`, `exact_polynomial.hpp`, `event_angle.hpp`,
  `quadratic_value.hpp`: the exact number layer (our own GPL-3.0 code, reusable).
- `cpp/src/paper_rays.hpp`, `exact_visibility.hpp`: existing exact ray feet and
  visibility, usable as brute-force test oracles.

## Status

- 2026-11-27: step zero written: paper read in full (arXiv), the journal checked for
  the points that matter to library 1. Decision D1 (degeneracy policy) awaits the
  author.
- 2026-11-27: library 1 built as its own repository,
  `Desktop/pedestrian-ray-shooting` (local commit cf2e8cd, not pushed). It follows the
  original paper (DIMACS TR 93-56, read in full), supports collinear vertices, and
  passes all 9 test programs against exact brute-force references. Its own
  `docs/implementation-notes.md` supersedes the plan in 04_lib1_ray_shooting.md where
  they differ: point location is a trapezoidal map of the polygon's edges plus a walk;
  the paper's Hershberger–Suri citation was confirmed.
