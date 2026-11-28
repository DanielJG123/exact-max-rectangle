# Parallelisation design (2026-11-27, amended 2026-11-28 after pruning)

**Status (2026-11-28):** implemented for `largest()`; see spec/03 3.22 for what was built and
the evidence. The rest of this document is the design as written before the implementation.

**What changed since the first version.** Branch `speed-plan` (spec/08) added:
- exact-arithmetic speedups;
- pruning by a running best area, the incumbent, in `largest()`;
- one shared double-staircase rotation per top vertex for B2, C, D and E.

That changes where the time goes, what the work units are, what is shared between threads,
and how ties must be handled. This version replaces sections 2 to 8; section 1 is unchanged
in substance.

**Recommendation.** Two entry points with different contracts:
- `largest_rectangles_by_type` (every type's largest rectangle, no pruning): parallelise as
  first designed, with results identical to the serial run.
- `largest` (the single largest rectangle, pruned): parallelise with a shared incumbent. The
  area stays exact and identical, while the amount of work skipped varies between runs.

In both, the thread count defaults to 1. The order of work: first make the new shared state
thread-safe, then run threads over (pass, u) units and F's candidates, on one pool.

## 1. Goal, and what the numpy comparison means here

The numpy comparison holds in spirit, not in mechanism. numpy gets its speed by running one
operation over many independent elements in compiled loops (SIMD), and its multithreading
comes mostly from the BLAS or LAPACK library under it. This library works in exact arithmetic
(FLINT rationals and algebraic numbers), which SIMD cannot speed up. What carries over is
the idea: find many independent items doing the same work, and run them side by side.

Out of scope:
- changing the paper's algorithms;
- pedestrian-ray-shooting (a separate repository);
- the E rewrite.

## 2. Where the time goes now

The first version measured F at 67% to 81% of the run. With the changes of spec/08 that no
longer holds for `largest()`.

`largest()` on the 25 corpus rings, one run, cumulative per type, measured before the shared
rotation:

| Part | Seconds |
|---|---|
| F | 7.5 |
| B3 | 3.5 |
| E | 3.0 |
| C | 2.5 |
| B2 | 1.9 |
| D | 1.2 |
| B1 | 0.9 |
| event maps (setup) | 3.8 |

- **Prunable and unprunable work.** With an impossibly high floor (everything prunable
  pruned), F falls to 3.1 s and B1 to E are unchanged. So B1 to E now cost only their rotation
  and family generation, which pruning cannot reduce but threads can.
- **The shared rotation** then cut `largest()` from 0.36 to 0.41 of `largest_by_type`'s time,
  measured in the same run, to 0.29 (spec/08 8.6).
- **Setup is now a large share.** The event maps of P and of its mirror image are about 15% of
  the pruned run. They are built serially before any unit starts (section 3).
- **Timing noise.** Timings on this machine vary by up to 4x between runs. Speedup claims need
  repeats and medians, on a quiet machine or on CI.

The per-polygon table of the first version (G3-L16, G3-L20) is for `largest_by_type` and still
describes that entry point.

## 3. Independent work units

| Unit | How many | Reads | Notes |
|---|---|---|---|
| Type A | 1 | ray shooter R | under 0.01 s; serial |
| Event maps of P and of its mirror | 2 | P | the two can be built on two threads |
| Shared rotation (pass, u): B2, C, D, E (B2 and C on the mirror) | each reflex u with a nonempty interval, per pass | event map M | one rotation, with four (or two) sweeps inside |
| B1 (u) | the same u, original pass | M of P | its own rotation (issue #5 would fold it into the shared one) |
| B3 (pass, u, pair (e, v)) | up to n k pairs per top | M, R | Lemma 14's procedure is per pair, with no rotation: the finest unit |
| F, phases 1 to 3 | per vertex | R | as in the first version |
| F, evaluation | per determining set Z | R | best-first order, pruned (section 4) |

```
  Setup: R, type A; event maps of P and of its mirror (2 threads)
                              |
  +------------------- thread pool, dynamic scheduling -------------------+
  |  shared rotations (pass, u)   B1 (u)   B3 (pass, u, e, v)   F phases  |
  |  F evaluation: workers take Z from one list in decreasing bound order |
  +-----------------------------------------------------------------------+
           ^  every unit reads, and offers to, the shared incumbent  ^
                              |
  Reduction: largest exact area, then smallest serial index (section 7)
```

- **Granularity.** The shared rotation made the per-u units coarser, since one unit now
  carries four types. On small polygons with 2 or 3 reflex vertices there are only a few such
  units, so B3's per-pair units and F's per-Z units must fill the cores.
- **Order inside the pool.** Units that tend to raise the incumbent should start first: the
  shared rotations and B1, then B3, then F's evaluation, which benefits most from a high
  incumbent. The serial `largest()` already runs F last for the same reason.

## 4. Type F

`TypeF::run` is four batch phases, as in the first version: foot pieces, downward pieces,
candidate events, evaluation. With the pruning in place (spec/08):
- the event phases (1 to 3) take about 3 s on the corpus and are not pruned;
- evaluation takes the rest. In pruned mode it walks the determining sets in decreasing order
  of a rational area bound, and stops at the first bound below the incumbent.

Parallel evaluation in pruned mode:
- workers take the next Z from the sorted list through an atomic index;
- each worker checks its Z's bound against the current incumbent before evaluating. It stops
  when the bound falls below the incumbent: the list is sorted, so no later Z can do better;
- candidates found raise the shared incumbent (section 6).

The set of skipped Z then depends on timing. The answer does not, as long as ties are handled
as in section 7.

## 5. Data parallelism: the numpy-like part

The first version proposed a floating-point filter in front of the exact code. Part of it now
exists, and it needs no threads:
- `FieldValue::exceeds` compares with 64-bit arb balls first, and builds the exact number only
  when the balls overlap;
- `area_bounds.hpp` bounds area functions with arb balls on subdivided pieces.

What remains is the batches of sign tests inside the staircase and event code (spec/08 8.2).
The profile does not point there now, so the filter stays after threads.

## 6. Thread safety

The first version found no global mutable state. The pruning work added some, and each item
below needs fixing before threads run.

| Item | What it is | Risk | Fix |
|---|---|---|---|
| `RealRoot::real_roots` memo | a function-local static `std::map`, written on every miss | data race | `thread_local` memo (simplest: one cache per thread), or a mutex-protected shared one |
| `area_floor()` | a static pointer to the running best `RealRoot` | data race: the pointer and the value are written while others read them | the incumbent object below |
| `TypeF::rect_cache_` | a `mutable` map written in `const` methods | data race if workers share one `TypeF` | per-thread caches, or no cache in parallel evaluation |
| `TypeF::stats_`, `SweepStats*` | counters | data race (counts only) | per-thread copies, summed afterwards |
| `FamilyEngine` sweeps; `TypeB2`, `C`, `D`, `E` objects | owned per unit | none, if each unit owns its objects | one set of objects per unit |
| `FieldValue` and its `shared_ptr<Field>` | as in the first version | the field is only read | check that no FLINT call writes the shared modulus |
| `RealRoot` refinement | FLINT qqbar enclosures | unknown: refinement may write to the root being read | read FLINT's documentation; test under threads; copy shared roots per thread if needed |
| `prs::RayShooter`, `prs::FieldRayShooter`, `EventMap` | shared, built once | no `mutable` members found | confirm they have no lazy caches |

**The incumbent** replaces `area_floor()`:
- **The exact best:** a `RealRoot` best area behind a mutex, together with the type and
  rectangle that attain it (section 7).
- **A lock-free lower bound:** a published `std::atomic<double>` lower bound of it, rounded
  down. The bound-based prunes already compare upper bounds with `lower_double(floor)`, so
  they can read the atomic without taking the lock.
- **Exact comparisons:** `FieldValue::exceeds` takes a snapshot of the exact best under the
  lock.
- **Why it stays sound:** a stale, smaller incumbent is always safe, because it only prunes
  less. A thread must never publish a value that is not the area of a certified feasible
  rectangle, or one rounded up.

ThreadSanitizer is not available with MinGW, so race checks need a Linux build (WSL or CI).

## 7. Exact and deterministic results

**`largest_rectangles_by_type`** (no pruning): unchanged from the first version. Per-unit
results are stored under their serial index, and the reduction takes the largest area, then
the smallest index. The output is identical to the serial run.

**`largest`** (pruned): the area is exact and identical in every run. Equal-area rectangles
(exact ties) are handled by returning them all, in a canonical order:
- **The current problem:** F's `too_small` and the maxima filters of the families and B1 drop a
  candidate whose area does not *exceed* the incumbent. So an equal-area candidate found later
  is dropped. Serially that means "first found wins"; in parallel, "first" depends on timing.
- **The rule (decided 2026-11-28):**
  - Prune only strictly smaller areas, so every candidate equal to the best survives. Only
    exact ties survive, so the extra work is small.
  - Collect the distinct optimal rectangles, deduplicated by exact geometry (the same four
    corners), not by type or contact set. The same rectangle is often reported several times:
    by several types at a breaking configuration, by the four labellings of an F2, and by the
    mirror pass.
  - Sort them in a canonical order: by exact orientation, then by exact corners.
  - API: `largest(P)` returns the first in that order (the default). An option, or a separate
    `largest_all(P)`, returns all of them.
- **Why this rule:** the result is the same with any thread count, and no arbitrary or
  geometric preference is imposed on the user. A preference such as "squarer first" could
  later become the sort key without changing the contract.
- **Caveat to document:** "all" means all reported optimal configurations. If an optimal
  rectangle could slide without changing its area (excluded by the paper's assumption A5, but
  possible in degenerate inputs), the solver returns the configurations at the ends of the
  slide, not every position in between.

Tests:
- 1 thread and 4 or more threads give identical `experiment_largest` output for
  `largest_rectangles_by_type`. For `largest` they give the identical rectangle, and the
  identical canonically ordered list of all optima;
- `CHOI_LARGEST_MODE=check` (pruned against full) under threads;
- a stress run repeating one polygon many times with many threads;
- a Linux ThreadSanitizer build.

## 8. Plan

Each step ends with the tests of section 7.

1. **Merge `speed-plan` into main.** Main's `largest.hpp` now returns rectangles
   (`largest_rectangles_by_type`, `Best::offer`), so `largest()` must return a rectangle too,
   using main's corner construction. `type_b.hpp` and `type_b3.hpp` conflict in small places.
2. **Thread-safe shared state (section 6):** a `thread_local` root memo, the incumbent object
   in place of `area_floor()`, and per-thread F caches and counters. Serial results must not
   change.
3. **API:** an options argument with `threads` (default 1), for both entry points.
4. **Pool and units:** a small `std::thread` pool rather than OpenMP, because the library is
   header-only and OpenMP would make every user compile with `-fopenmp`. Then, in this order:
   - the shared rotations and B1;
   - B3 per pair;
   - F's evaluation, from one sorted list;
   - F's phases 1 to 3, if they still matter.
5. **Ties (section 7):** keep equal-area candidates, deduplicate optima by exact corners, and
   sort them canonically. `largest(P)` returns the first, and the all-optima option returns
   all of them. This needs no threads, so it can be done serially before step 4. Test it on
   symmetric polygons, which have exact ties, with 1 and with 4 or more threads.
6. **Benchmark:** `--threads` in `choi_benchmark`, with 1, 2, 4 and 8 threads on the star
   families and the corpus, using repeats and medians. Report `largest` and
   `largest_rectangles_by_type` separately.

**Risks.**
- **FLINT:** root refinement may not be thread-safe. Per-thread root copies would then cost
  memory and time.
- **Noisier timing for `largest`:** with a shared incumbent, the skipped work varies between
  runs, so its timing is noisier than `largest_rectangles_by_type`'s.
- **Small polygons:** they may have too few units for threads to pay off, and the pool's
  start-up cost could make them slower.
- **Memory:** per-thread memos and caches multiply memory use. Peak memory per thread has not
  been measured.
- **Machine noise:** timing noise on this machine (up to 4x) hides small speedups.
