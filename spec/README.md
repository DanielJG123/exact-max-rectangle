# Specification notes

Working notes for this implementation of Choi, Lee and Ahn's algorithm. It follows the
paper's own structures (event map, event queues, ray shooting) rather than the
substitutes of ProjectMIR, an earlier exact solver by the same author (not public). The
notes record the plan, the paper inventory and every reading of or departure from the
paper, with its evidence. They are working documents, written as the work went along,
not a polished paper.

## Sources

| Short name | Document |
|---|---|
| arXiv | Yujin Choi, Seungjun Lee, Hee-Kap Ahn. *Maximum-Area Rectangles in a Simple Polygon*. arXiv:1910.08686v1, 19 Oct 2019. |
| journal | Yujin Choi, Seungjun Lee, Hee-Kap Ahn. *Maximum-area and maximum-perimeter rectangles in polygons*. Computational Geometry 94 (2021) 101710, doi:10.1016/j.comgeo.2020.101710. |

Section, lemma and figure numbers in these notes use the **arXiv** version unless they say
otherwise. The journal lemmas checked so far are the arXiv numbers minus 3 (event map:
arXiv Lemma 11, journal Lemma 8; F: arXiv Lemmas 22 and 24, journal 19 and 21). Check any
other lemma before relying on that offset.

## Files

1. [01_scope_and_decisions.md](01_scope_and_decisions.md): what following the paper
   means here, the decisions taken, and the ones still open.
2. [02_paper_inventory.md](02_paper_inventory.md): every data structure, procedure
   and lemma the algorithm relies on, with the paper's cited source and complexity.
3. [03_assumptions_and_gaps.md](03_assumptions_and_gaps.md): stated and unstated
   assumptions, places where the paper is silent or ambiguous, what each one forces us
   to decide, and the evidence for each implementation step.
4. [04_lib1_ray_shooting.md](04_lib1_ray_shooting.md): the original specification of
   the ray-shooting library. It is now its own repository,
   [pedestrian-ray-shooting](https://github.com/DanielJG123/pedestrian-ray-shooting),
   whose `docs/implementation-notes.md` supersedes this plan where they differ.
5. [05_staircase_construction.md](05_staircase_construction.md): why the paper's O(n)
   staircase construction is correct when it traverses the boundary of V(u).
6. [06_types_A_F.md](06_types_A_F.md): the rectangle types A to F, and the readings of
   type F.
7. [07_cde_reference.md](07_cde_reference.md): the brute-force reference for types C, D
   and E.
8. [08_speed_plan.md](08_speed_plan.md): the filter-bound-certify optimization plan and
   completed pruning work.
9. [09_speed_profile.md](09_speed_profile.md): consolidated reproducible speed profile
   (issue #10) — stage breakdowns, per-type timings, scaling exponents, steady operation
   counters, thread scaling, hotspots, and corpus summaries, backed by the CSVs in
   `spec/profile/`.
10. [parallelisation_design.md](parallelisation_design.md): the design for running the
    solver on several threads. Its first stages are implemented: `largest(P, stats,
    threads)` (spec/03 3.22 to 3.24, tested by `test_parallel`).

`assembly_profile.csv` holds the measurements behind spec/03 3.17.
