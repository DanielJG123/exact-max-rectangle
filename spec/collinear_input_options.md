# Collinear input: the problem and the options (issue #3, 2026-11-28)

> **Historical (2026-11-28).** Collinear input is now supported: see spec/03 3.39, the audit in
> `spec/collinear_audit.md`, and PR #98. This note records the options as they stood before.

This note is self-contained. It explains why exact-max-rectangle cannot yet accept polygons with
three or more collinear vertices, what has been tried, and three ways forward with their costs
and risks.

## Background

The library computes, exactly, the maximum-area rectangle of any orientation inside a simple
polygon P. It implements Choi, Lee and Ahn (CGTA 2021). The algorithm, briefly:

- **Contacts.** A largest rectangle, as a locally maximal rectangle (LMR), touches the boundary of
  P in a few contacts: a vertex of P on one of its sides (a *side contact*), or a corner of the
  rectangle on an edge of P (a *corner contact*).
- **Determining sets and families.** The rectangle's type (A, B1, B2, B3, C, D, E, F) is the
  pattern of its contacts. For a fixed set of contacts (a *determining set*), the rectangle is a
  function of the orientation theta: a *family*.
- **The sweep.** For each reflex vertex u, the algorithm rotates theta through an interval and
  maintains two *staircases*. These are the boundary of the region reachable by rectangles that
  hang from u, the rectangles with u on their top side. The staircases change only at finitely
  many *events*: alignments of vertices with u or with each other, feet of rays moving onto
  another edge, and so on.
- **What is reported.** Within each family, the candidates are the orientations where the area is
  locally maximal: interior critical points, and the ends of the family's feasible interval.
  These are checked exactly for containment.

Everything is exact: algebraic numbers, from FLINT's `qqbar`, and rational arithmetic.

The paper assumes **general position**: no three vertices of P are collinear. The library
enforces this. Every entry point throws `GeneralPositionError` for collinear input.

The motivation for lifting this: real floor plans are full of collinear vertices. Walls line up,
rebates and setbacks put several corners on one line, and walls are often exactly parallel or
perpendicular. The usability study would like to include such inputs.

## What has been done (merged, the check still on by default)

- **A switch for experiments.** `AllowCollinearScope` skips the check.
- **A collinear corpus with an independent check.** The corpus has 42 polygons: two real floor
  plans, histogram outlines, notched grids and lattice polygons. For each, the solver's answer is
  compared with the *perturbation limit*. Every vertex is moved by a tiny eps in a random
  direction, which restores general position, and the perturbed polygon is solved (9 copies, eps
  from 1e-3 to 1e-7). The largest area is continuous in the vertices, so the exact answer for P
  must equal the limit of the perturbed answers.
- **The first layer fixed.** The visibility polygons, in the other library, now handle viewpoints
  collinear with other vertices. When a rotating ray from u passes several collinear vertices at
  once, the staircase is rebuilt exactly just after that angle. Before, it threw.

**Current result.** All 42 polygons are answered, and 40 agree with the perturbation limit. That
includes both floor plans, which give exactly the areas recorded by an independent solver
(218.44 and 240). Two do not agree.

## The two failures, and what they show

**1. A largest rectangle that exists at one orientation only (lattice 38).**
- The polygon: (1,0) (1,3) (0,5) (-1,4) (-1,1) (-4,2) (-3,0) (-1,-2) (0,-1) (2,-4) (2,-2) (3,-1).
- The solver says 7.5; the true answer is 8, the axis-parallel rectangle [-1,1] x [-1,3]. A
  brute-force reference finds it.
- That rectangle's right side lies exactly along the polygon edge from (1,0) to (1,3), and its
  left side passes through (-1,1). The edges at those vertices are vertical, the same direction
  as the sides.
- Turn the rectangle by any small angle, either way, and an end of one of those edges cuts into
  it. So this rectangle is feasible at exactly one orientation, theta = 0, and at no other
  orientation near it. It is an isolated feasible orientation (a *singleton*).
- What happens in the sweep (top vertex 8): just before theta = 0, edge 0 is a nearly vertical
  *oblique* step of the staircase. Just after, the step is gone. Exactly at theta = 0 the step has
  degenerated to a vertical segment flush with the rectangle's side. The family that holds the
  8-rectangle (left contact at vertex 0, corner on edge 1) is valid only in that degenerate state,
  at the event's angle itself.
- The sweep's families are created and removed at events, and represent what is true just before
  or just after each event. A family valid only *at* an event is never created. In general
  position this cannot matter. Here it is the optimum.
- In the perturbed polygon, edge 0 is not exactly vertical, so the family lives on a tiny
  interval, and the perturbed solver finds about 8.

**2. A rectangle that is not inside P (lattice 26).**
- The polygon: (5,1) (2,2) (0,1) (0,3) (-3,4) (-4,1) (-2,-1) (0,-2) (1,-4) (3,-2) (3,0).
- It has three vertices on the line y = 1 and a vertical edge on x = 0. With the check off, type D
  reports area 18.6, above the perturbation limit of 16.68. The rectangle has a corner at about
  (-4.64, 1.48), outside P.
- Type D, unlike C, trusts its family conditions and does not run a separate exact containment
  check at the candidate. Its conditions were derived assuming general position, and with
  collinear input they are no longer sufficient.

**Why this is hard to fix locally.** An earlier attempt checked families for singletons at events.
At an event, a family's conditions refer to the staircase steps, and those steps change at that
very angle. So "all conditions hold exactly at the event" usually just marks the hand-over from
one family to the next, not an isolated rectangle. Checking there reported many rectangles that
are not local maxima, and broke the agreement between the code's two computation modes. To decide
correctly, one needs the rectangle's own feasibility on both sides of the event, not the family's.

## The three options

### Option 1: a special-angle pass (recommended)

Keep the rotating solver as it is, and add three things, used only when P has collinear vertices.
1. **Validate every candidate.** Before accepting any rectangle, check exactly that it lies in P,
   with exact segment containment by ray shooting in an algebraic field, as types B3 and C
   already do. If the best candidate fails, take the next. This removes failure 2's kind of wrong
   answer.
2. **Find the special orientations.** Take every line that contains three or more vertices of P,
   or an edge and another vertex. Its direction gives the orientation theta* (modulo a quarter
   turn) at which a side of the rectangle can lie along that line. There are finitely many,
   usually few: one per wall direction in a floor plan. They are rational when the coordinates
   are, so exact arithmetic is cheap.
3. **Solve each special orientation exactly as a fixed-angle problem.** Find the largest rectangle
   with sides parallel to that orientation, using the staircases built exactly at theta* (the
   degenerate state included, rather than just before or after). Then take the best of the
   rotating solver and all special orientations.

*For:*
- It is exact.
- It targets precisely where collinearity changes the answer. Degenerate configurations (a side
  along a line of several vertices, a ray through several vertices) only occur when such a line
  is parallel to a side or to a ray. The ray case is handled already.
- It changes nothing for inputs in general position: there are no special angles, so the path is
  never taken. The validation in step 1 costs little.
- It is testable: the corpus and its perturbation limits, plus the brute-force references, which
  already handle such inputs at given angles.

*Against:*
- **Unproved coverage.** The claim that every optimum the rotating solver misses lies at a
  special orientation has no proof. It rests on the argument above and on experiments. If a
  degenerate optimum can occur at a non-special orientation, this misses it. The experiment would
  show such a case as a disagreement with the perturbation limit.
- **Step 3 is real work.** The fixed-angle problem needs every type's candidates at one exact
  angle, including the degenerate staircase states. Building staircases exactly at an event angle
  needs the existing builder extended, since it currently refuses some degenerate configurations.
- **It departs from the paper.** It is an extra pass, not part of the paper's algorithm.

*Effort:* moderate, a few working sessions.

### Option 2: full native handling

Make every layer handle degenerate configurations as part of the sweep itself: the event map, the
staircases, and all eight types' families and conditions. This includes families valid only at an
event, edges along sides, conditions that become identically zero, and several contacts on one
side.

*For:*
- It is the faithful approach: the paper's algorithm, generalised.
- It needs no extra pass and no unproved coverage claim, once it is done and checked.

*Against:*
- **Large and open-ended.** Every type has its own degenerate cases, and each fix risks subtle
  wrong answers in exactly the cases that are hardest to test. The first attempt at one such case
  (singletons at events) had to be reverted.
- **Many sessions,** with no clear end until the corpus stops finding failures.
- **Slow progress meanwhile:** the general-position check must stay on until the whole pipeline
  is validated.

A known alternative inside this option is *symbolic perturbation* (simulation of simplicity). It
perturbs the input by an infinitesimal, so that general-position code applies, and carries the
infinitesimal through every predicate. It is mathematically clean. But it changes every
comparison in the library. And it yields the optimum of the perturbed polygon: recovering the
exact optimum of the original P from it, as a limit, needs extra care.

### Option 3: pause #3 and move on

Keep rejecting collinear input, record the findings, and do the speed profile and the usability
study first.

*For:*
- No risk to correctness, and no time spent now.
- The two remaining planned tasks can go ahead.

*Against:*
- **Floor plans** (the most natural real inputs) stay out of scope, including for the usability
  study.
- **A workaround for users:** `without_straight_angles` removes the trivial case, consecutive
  collinear vertices. For the rest, a user would have to perturb the input themselves and accept
  an approximate answer.

## A cheaper middle ground worth knowing

For collinear input, solve two perturbed polygons: one moved slightly *outwards* (it contains P)
and one moved slightly *inwards* (it is inside P). Each vertex moves along its exterior or
interior bisector by a tiny eps, with generic weights.
- The inner polygon's optimum is a valid rectangle inside P.
- The outer polygon's optimum bounds P's optimum from above.

This gives a *certified* answer: a rectangle in P with an area within a proven, tiny gap of the
true maximum. It is quick to build on the existing solver. But it is not exact, and exactness is
the library's distinguishing property, so it would need to be labelled clearly, for example as an
option for collinear input.

## Summary

| Option | Exact | Effort | Risk | For inputs in general position |
|---|---|---|---|---|
| 1. Special-angle pass | Yes, under a coverage claim tested by experiment | A few sessions | The coverage claim is unproved | Unchanged |
| 2. Full native handling | Yes | Many sessions | Subtle wrong answers along the way | Unchanged when done |
| 3. Pause | (Rejects collinear input) | None | None | Unchanged |
| Middle ground: inner and outer perturbation | No: certified to a tiny gap | Small | Low | Unchanged |
