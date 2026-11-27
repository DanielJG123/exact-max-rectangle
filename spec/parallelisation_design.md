# Parallelisation design (2026-11-27)

Design only; no code has been written.

**Recommendation.** Parallelise type F's per-candidate evaluation first, then the per-top
loop in `largest_rectangles_by_type`, with a thread count defaulting to 1 and results
identical to the serial run.

## 1. Goal, and what the numpy comparison means here

The numpy comparison holds in spirit, not in mechanism. numpy gets its speed by running one
operation over many independent elements in compiled loops (SIMD), and its multithreading
comes mostly from the BLAS or LAPACK library under it. This library works in exact arithmetic
(FLINT rationals and algebraic numbers), which SIMD cannot speed up. What carries over is
the idea: find many independent items doing the same work, and run them side by side. Here
that means threads over independent work units, plus possibly a floating-point filter layer
that does behave like numpy (section 5).

Out of scope:
- changing the paper's algorithms;
- pedestrian-ray-shooting (a separate repository);
- the E rewrite.

## 2. Where the time goes

Type F takes 67% to 81% of the run on the polygons measured, so parallelising everything
else saves at most a third of the time. The figures are seconds from one `choi_benchmark`
run on the corpus (2026-11-27). Timings on this machine vary by up to 4x between runs.

| Polygon         | n  | Total (s) | F (s) | Setup (s) | Other types (s) |
|-----------------|----|-----------|-------|-----------|-----------------|
| G3-01-perturbed | 8  | 1.75      | 1.41  | 0.10      | 0.24            |
| G3-L16          | 16 | 20.28     | 13.59 | 2.01      | 4.68            |
| G3-L20          | 20 | 36.42     | 24.86 | 3.52      | 8.04            |

On G3-L20 the other types split as follows (A is under 0.01 s):

| Type | Seconds |
|------|---------|
| B3   | 2.84    |
| E    | 1.68    |
| C    | 1.39    |
| B2   | 1.04    |
| D    | 0.63    |
| B1   | 0.45    |

If everything except setup ran on 8 cores with perfect scaling, G3-L20 would take about
3.5 + 32.9 / 8, roughly 7.6 s. That is an upper bound on the gain, not a prediction.

Open question: which phase inside F dominates (section 4). This needs timing before any F
work starts.

## 3. Independent work units

`largest_rectangles_by_type` already has the right shape. After a shared, read-only setup,
it runs many solvers that never talk to each other, and only the final "keep the largest"
step joins them.

| Unit | How many | Reads | Notes |
|---|---|---|---|
| Type A | 1 | ray shooter R | under 0.01 s; stays serial |
| Type F | 1 call, many candidates inside | R | the main target (section 4) |
| (pass, top u) for B1, D, E | reflex u with a nonempty interval, original pass only | event map M of P | independent per u |
| (pass, top u) for B2, B3, C | the same u, both passes | M of P or of its mirror | independent per pass and u |

```
  Setup, serial: R, event maps of P and of its mirror, type A
                              |
  +---------------- thread pool, dynamic scheduling ----------------+
  |  Type F               Original pass          Mirror pass        |
  |  phases 1-3 per u     per top u:             per top u:         |
  |  phase 4 per Z        B1 D E B2 B3 C         B2 B3 C            |
  +-----------------------------------------------------------------+
                              |
  Indexed reduction, serial: largest exact area, then smallest serial index
                              |
  Result per type, identical to the serial run
```

Plan for this level:
- Build R, both event maps and the mirror first, serially. Setup is 10% of G3-L20's time and
  a separate question.
- Make a list of all (pass, u) units and run them on a thread pool with dynamic scheduling.
  The cost per u varies a lot, so a static split leaves threads idle.
- Run F's candidate loop on the same pool, so that F and the per-u units fill the cores
  together rather than one after the other.
- Each unit writes its maxima into its own slot. The reduction (section 6) runs after all
  units finish.

The risk at small n is granularity. With 2 or 3 reflex vertices there are only a handful of
units, so the per-u level alone gives little. That is another reason F comes first.

## 4. Type F

`TypeF::run` is not one long sweep. It is four batch phases, each a loop over independent
items:

1. **Foot pieces.** For each vertex u: the alignment angles, and a leftward and a rightward
   ray shot per gap. Independent per u.
2. **Downward pieces.** `down_from(u, left[u])`, `down_from(u, right[u])` and the downward
   pieces from each vertex. Independent per (u, side).
3. **Candidate events.** Case (1) over pairs (u, v) and case (2) over u, each adding double
   staircases (FDS) to one `std::set`. Independent per u, if each thread fills its own set
   and the sets are merged afterwards.
4. **Evaluation.** `evaluate(Z)` for each FDS in the set. It is `const` and each Z is
   independent, so this is the natural `parallel for`.

Each phase needs the previous one's results, so there are three barriers, not a pipeline.
Each phase has O(n) or O(n^2) items, so even at n = 8 there are enough to fill a few cores.

The only shared writes in F are its statistics counters: `mutable Stats stats_`, incremented
in `evaluate` and in the shooting helpers. These become per-thread counters, summed
afterwards. F keeps no state across angles beyond its per-vertex pieces, so it does not have
to be split by angle range, as a rotation sweep would.

## 5. Data parallelism, the numpy-like part (speculative)

SIMD does not help exact arithmetic directly, but a floating-point filter in front of the
exact code would behave like numpy.

- **Why SIMD does not apply as is.** FLINT rationals and algebraic numbers are
  variable-length, heap-allocated values, with branches in every operation. There is no
  fixed-width lane to vectorise.
- **A filter.** Many exact questions are signs: is this candidate inside the interval, is
  this root in this quadrant, which edge does the ray hit. Each could first be answered in
  rounding-safe interval arithmetic, and passed to the exact code only when the interval
  contains 0.
  - The batches of such tests (all p in the case (2) loop, all w in the alignment loops) are
    uniform arrays of small polynomials evaluated at one angle.
  - That is the kind of work numpy-style code does well.
- **Exactness is kept** if the filter only ever answers "certainly positive", "certainly
  negative" or "don't know".
- **FLINT's own threads.** FLINT can use several threads inside large polynomial products.
  This library's polynomials are small, so this probably gains little. Untested.

Open question: how much of F's and C's time goes on sign tests that a filter could settle.
Count the filter-decidable calls before writing a filter.

The filter changes the arithmetic layer that every argument in spec/03 relies on. It is a
larger change than threads and should come after them.

## 6. Thread safety

A quick read of the headers found no global mutable state in this library or in
pedestrian-ray-shooting, only per-object counters and caches. Each item below still needs
checking before any threads run.

| Item | What it is | Risk | Fix |
|---|---|---|---|
| `Best::offer`, the `seconds` map | shared result and timing maps | data race | per-unit results, merged afterwards; per-thread timers |
| `TypeF::stats_`, `SweepStats*` | counters written during const calls | data race (counts only) | per-thread copies, summed afterwards |
| `TypeC::foot_edge_`, `MaintainedStaircase::eval_` | `mutable` members | none, if each thread owns its solver object | one solver object per unit |
| `FieldValue` and its `shared_ptr<Field>` | FLINT values sharing one field record | reference counts are atomic; the field is only read | check that no FLINT call writes the shared modulus |
| `RealRoot` sign and approximation | FLINT qqbar enclosure refinement | unknown: refinement may write to the root being read | read FLINT's documentation; test under threads |
| `prs::RayShooter`, `EventMap` | shared, built once | no `mutable` members found | confirm the queries have no lazy caches |
| `getenv` flags (`static const bool`) | function-local statics | none: C++11 initialises them thread-safely | none |

The FLINT question is the one real unknown. FLINT objects are safe to use from several
threads when each thread has its own objects. A `RealRoot` shared between solvers through
the event map may not be; if it is not, each thread can copy the roots it reads.

ThreadSanitizer is not available with MinGW, so a race check needs a Linux build (WSL or CI).

## 7. Exact and deterministic results

A parallel run must return exactly what the serial run returns: the same type, area and
corners for every type. The areas are exact, so there is no reduction-order problem as there
is with floating-point sums in numpy. The only risk is ties.

- **Ties.** `Best::offer` keeps the first rectangle of the largest area, in loop order. In
  parallel, "first" depends on timing. The fix:
  - store each unit's maxima under its serial index (pass, u, then position);
  - reduce by largest area, then smallest index.

  This reproduces the serial choice exactly.
- **F's candidate set** is a `std::set`, ordered by the FDS comparison, not by thread timing.
- **Statistics** summed from per-thread counters equal the serial totals, because each item
  is counted once.
- **Timing.** With threads, the per-type seconds become thread time summed over units, which
  can exceed the wall time. The benchmark should report wall time for "total" and label the
  per-type times as summed thread time.

Tests:
- `test_largest` and the corpus comparison, run with 1 thread and with 4 or more, give
  identical output (a byte-for-byte diff of `experiment_largest`'s `RECT` lines).
- A stress run repeats one polygon many times with many threads, to catch rare races.
- A Linux ThreadSanitizer build of `test_largest`.

## 8. Plan

Each step ends with the identical-output tests of section 7 before the next starts.

1. **Profile F's phases.** Add timers to the four phases of `TypeF::run` and run the corpus
   once. This decides whether phase 4 alone is enough.
2. **Thread-safety audit.** Work through the section 6 table, starting with FLINT's
   `RealRoot` refinement. Read only; no changes to pedestrian-ray-shooting.
3. **API.** Add an options argument, `largest_rectangles_by_type(P, options)`, with
   `threads` (default 1). The serial path stays the default, and existing results stay
   reproducible.
4. **Parallel F.** Phase 4 first, then phases 1 to 3 if step 1 shows they matter.
5. **Parallel per-(pass, u) units** on the same pool, with the indexed reduction.
6. **Benchmark.** Add a `--threads` option to `choi_benchmark`, and report the speedup for 1,
   2, 4 and 8 threads on the star families and the corpus.

**Threading library.** Use a small `std::thread` pool in the library rather than OpenMP.
This library is header-only, so OpenMP would make every user compile with `-fopenmp`. OpenMP
is simpler to write, so it is the fallback if the pool proves fiddly.

**Interaction with the planned pruning.** The pruning design (separate work in progress) is a
branch and bound: it skips a contact set whose area upper bound is below the incumbent, the best area
found so far.
- In parallel the incumbent is shared between threads. Reading it under a lock, or keeping a
  per-thread bound that is refreshed now and then, keeps the results exact.
- The amount of work skipped will then vary from run to run.
- Parallelising after pruning lands avoids building the reduction twice.

**Risks.**
- FLINT's shared-root refinement is unsafe, so per-thread root copies cost memory and time.
- Small polygons have too few units for threads to pay off, and the pool's start-up cost
  could make them slower.
- Memory: each thread holds its own solver objects and FLINT scratch space. Peak memory per
  thread has not been measured.
- Timing noise on this machine (up to 4x) hides small speedups, so speedup claims need
  repeats and medians.
