# Measured function-level hot spots (#121)

Sampling profiles taken with Linux `perf` on the two slowest single-thread cases named in
#121. They replace inference with measurement for the hot spots in the speed profile
(`spec/09_speed_profile.md` §9.6, PR #99, which derived them from stage timers and code
inspection) and give a function-level baseline for the `perf/issue-100..105` work.

Each case was profiled at two solver revisions:

- **`3aed523`**: `v0.1.0`, the revision §9.6 describes.
- **`50785c8`**: `main` after #100 (B3 bounds and cached chart data), #101/#110 (TypeF
  generation, convex fast path), #103 (FLINT algebra in `TypeF::evaluate`) and #104 (setup
  overhead).

Hosted run [46600305189](https://github.com/DanielJG123/exact-max-rectangle/actions/runs/46600305189)
(workflow `perf-hotspots.yml`): `ubuntu-24.04` (image `20261122.23.1`), 4 vCPU, g++ 13.3.0,
FLINT 3.0.1, GMP 6.3.0, MPFR 4.2.1, perf 7.0.14. Reports for each run:

| Case | `3aed523` | `50785c8` |
| --- | --- | --- |
| `star-n32-s1` (B1 optimum, area 0.546166) | [`runs/3aed523/perf-star-n32-s1-t1-run46600305189/hotspots.md`](runs/3aed523/perf-star-n32-s1-t1-run46600305189/hotspots.md) | [`runs/50785c8/perf-star-n32-s1-t1-run46600305189/hotspots.md`](runs/50785c8/perf-star-n32-s1-t1-run46600305189/hotspots.md) |
| `g2-convex-n128-s0` (F optimum, area 1.999913) | [`runs/3aed523/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md`](runs/3aed523/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md) | [`runs/50785c8/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md`](runs/50785c8/perf-g2-convex-n128-s0-t1-run46600305189/hotspots.md) |

Each directory holds the case file, the benchmark's own output (time, area, type), the `perf
report` text (self, inclusive, per object) exactly as perf wrote it, `run.json` (binary and
input SHA-256, the exact record command) and the runner's `environment.txt`. `hotspots.md` is
rendered from those reports (`perf_hotspots.py --render-only DIR`, which writes only
`hotspots.md`). The `perf.data` files (3–24 MB) are in the run's artifacts only. All four
directories were written by one command, which downloads the run's four artifacts and
archives each one's text files:

```sh
python3 tools/profile_archive.py archive 46600305189
```

## Method

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCHOI_BUILD_TESTS=ON \
  -DCMAKE_CXX_FLAGS="-fno-omit-frame-pointer -mno-omit-leaf-frame-pointer"
cmake --build build --target choi_benchmark
python3 tools/benchmark.py rings --family star --sizes 32 --seeds 2 > rings.txt
python3 tools/general_corpus.py rings --tier stress --output stress
python3 tools/perf_hotspots.py build/choi_benchmark rings.txt --case star-n32-s1 \
  --threads 1 --out perf-star --solver-rev "$(git rev-parse HEAD)"
python3 tools/perf_hotspots.py build/choi_benchmark stress/general_manifest.json \
  --case g2-convex-n128-s0 --threads 1 --out perf-convex --solver-rev "$(git rev-parse HEAD)"
```

`perf_hotspots.py` runs `perf record -F 999 --call-graph fp -- choi_benchmark <case> 1 1`
(the pruned `largest()` on one thread), then `perf report --stdio --sort dso,symbol` with and
without `--children`. In the Actions UI, the workflow takes the solver revisions as an input,
resolves them to commits (each commit once), and runs both cases for each.

**What the percentages are.** The event is `cpu/cycles/P`. Each sample carries a period, the
cycles since the previous sample, and perf's percentages are shares of the summed periods, not
of the sample count ([perf-report, overhead
calculation](https://man7.org/linux/man-pages/man1/perf-report.1.html#OVERHEAD_CALCULATION)).
So every percentage here is an **estimated share of CPU cycles**. **Inclusive** counts cycles
sampled with the function anywhere on the stack (it and everything it calls); **self** counts
those with the function at the top. Multiplying a share by the report's `Event count
(approx.)` estimates the cycles themselves, which is how the absolute figures below are
derived.

## Results

`largest()` time measured by the benchmark itself under perf:

| Case | `3aed523` | `50785c8` | Speedup |
| --- | ---: | ---: | ---: |
| `star-n32-s1` | 53.45 s | 16.20 s | 3.3× |
| `g2-convex-n128-s0` | 135.02 s | 61.95 s | 2.2× |

Each profile's estimated total, from the report's `Event count (approx.)` (Gcyc = 10⁹ cycles):

| Case | `3aed523` | `50785c8` |
| --- | ---: | ---: |
| `star-n32-s1` | 201.2 Gcyc (53K samples) | 60.8 Gcyc (16K samples) |
| `g2-convex-n128-s0` | 493.2 Gcyc (134K samples) | 231.8 Gcyc (62K samples) |

Inclusive estimated CPU-cycle shares of the main solver functions and library entry points
(percent of the profile's cycles; `<1` means below the 1% reporting cut):

| Function | star-n32 `3aed523` | star-n32 `50785c8` | convex-n128 `3aed523` | convex-n128 `50785c8` |
| --- | ---: | ---: | ---: | ---: |
| `TypeB3::run_pair` | **71.3** | **41.5** | <1 | <1 |
| `TypeB3::contact_end` | 45.4 | 8.3 | <1 | <1 |
| `TypeB3::midpoint` | 39.9 | 4.3 | <1 | <1 |
| `TypeB3::sides` | 24.5 | <1 | <1 | <1 |
| `TypeB3::build_chart` | <1 | 7.4 | <1 | <1 |
| `FamilyEngine::incremental_shared` (C/D/E) | 8.0 | **26.4** | <1 | <1 |
| `EventMap::EventMap` | 10.3 | 9.4 | <1 | <1 |
| `TypeF::run` | 5.1 | 14.2 | **94.7** | **93.2** |
| `TypeF::generate` | <1 | 2.4 | **75.4** | **63.2** |
| `TypeF::evaluate` | 4.2 | 11.4 | 16.6 | 28.1 |
| `RealRoot::real_roots` | 16.0 | **29.4** | **63.9** | **41.2** |
| `operator/` (`FieldValue`) | 2.5 | 7.0 | 6.5 | 13.3 |
| FLINT `qqbar_roots_fmpz_poly` | 11.1 | **23.9** | **48.1** | **28.2** |
| FLINT `fmpq_poly_xgcd` | 1.3 | 4.5 | 5.5 | 11.2 |
| FLINT `fmpz_poly_factor_deflation` | 3.7 | 10.0 | 1.6 | 2.2 |
| GMP `__gmpz_gcd` | 18.6 | 20.1 | 8.2 | 14.0 |
| libc `malloc` | 9.4 | 5.3 | 7.6 | 8.4 |

A share can grow while the cost behind it shrinks, because the total shrank (3.3× on star,
2.1× on convex). The same rows as estimated cycles (share × total, Gcyc):

| Function | star-n32 `3aed523` | star-n32 `50785c8` | convex-n128 `3aed523` | convex-n128 `50785c8` |
| --- | ---: | ---: | ---: | ---: |
| `TypeB3::run_pair` | 143.4 | 25.2 | – | – |
| `FamilyEngine::incremental_shared` (C/D/E) | 16.1 | 16.0 | – | – |
| `EventMap::EventMap` | 20.7 | 5.7 | – | – |
| `TypeF::generate` | <2.0 | 1.5 | 371.9 | 146.5 |
| `TypeF::evaluate` | 8.4 | 6.9 | 81.9 | 65.1 |
| `RealRoot::real_roots` | 32.2 | 17.9 | 315.2 | 95.5 |
| `operator/` (`FieldValue`) | 5.0 | 4.3 | 32.1 | 30.8 |
| FLINT `qqbar_roots_fmpz_poly` | 22.3 | 14.5 | 237.2 | 65.4 |
| FLINT `fmpq_poly_xgcd` | 2.6 | 2.7 | 27.1 | 26.0 |
| GMP `__gmpz_gcd` | 37.4 | 12.2 | 40.4 | 32.5 |
| libc `malloc` | 18.9 | 3.2 | 37.5 | 19.5 |

By object, 93–95% of the estimated cycles land in GMP, FLINT and libc. The solver's own code
takes 3.3–4.5% self. The solver's cost is how often it calls exact arithmetic, and how
expensive those calls are, not its own instructions.

## Findings

1. **§9.6's inferred ranking holds for `v0.1.0`.** On `star-n32-s1`, TypeB3 takes 71% (§9.6:
   "~70% of pruned `largest()`"). On `g2-convex-n128-s0`, `TypeF::generate` takes 75% (§9.6:
   serial generation "77% of 1-thread time"). The measurement adds where the time goes inside
   them:
   - **B3 at `3aed523`:** `contact_end` (45%), and within it `midpoint()` (40%) and `sides()`
     (25%). These are the rational-function constructions that #100 caches per chart. After
     #100 they are down to 8.3%, 4.3% and below 1%, and `build_chart` (7.4%) is the cache's
     cost.
   - **F generation at `3aed523`:** nearly all of it is root isolation. `roots_in_quadrant` →
     `RealRoot::real_roots` takes 64%, and FLINT `qqbar_roots_fmpz_poly` alone takes 48%. The
     latter isolates all complex roots (`_acb_poly_find_roots`, Durand–Kerner, 23%) to return
     the real ones.
2. **Exact root isolation now has the largest share on both cases.** On `50785c8`,
   `real_roots` takes 29% (star) and 41% (convex) of the estimated cycles, mostly inside
   `qqbar_roots_fmpz_poly` (24% and 28%). It enters through `TypeF::fast_nonneg_roots` (42.5%
   on convex) and through B3 and the family engine on star. Its absolute cost fell (convex
   315 → 96 Gcyc, star 32 → 18 Gcyc), but less than the rest, so it is the largest remaining
   target. **#111 targets exactly this.** It isolates positive real roots directly
   (Descartes/Sturm filters and squarefree reduction instead of complex isolation), so its
   effect should be measured against these numbers, in cycles as well as shares.
3. **On non-convex input the share has moved to the C/D/E family engine and to F
   evaluation, whose costs did not fall.** With B3 cut from 143 to 25 Gcyc (71% → 42%),
   `FamilyEngine::incremental_shared` went from 8% to 26% of `star-n32-s1`, at an unchanged
   16 Gcyc. `TypeF::evaluate` went from 4% to 11% (8.4 → 6.9 Gcyc). `EventMap` construction
   stayed near 9–10% of a smaller total (20.7 → 5.7 Gcyc). #115's early family pruning and
   #114's scheduling act on the family engine.
4. **Division in the number field is now a larger share, at about the same cost.**
   `operator/` (`FieldValue`) goes from 6.5% to 13.3% of `g2-convex-n128-s0`, and FLINT
   `fmpq_poly_xgcd` (the inverse modulo the minimal polynomial) from 5.5% to 11.2%. In
   estimated cycles both are flat (`operator/` 32.1 → 30.8 Gcyc, `xgcd` 27.1 → 26.0 Gcyc): the
   work #101/#103 removed was elsewhere, so division did not grow, but it was untouched and is
   now an eighth of the profile. It comes from `TypeF::evaluate` (28%) and `value_at` (16%).
   Avoiding the inverse (comparing `a/b` with `c` by sign of `a − b·c` when the sign of `b` is
   known), or caching inverses of repeated denominators, is a candidate follow-up.
5. **GMP gcd and allocation are steady shares on each case**: `__gmpz_gcd` takes 18.6–20.1%
   on star and 8.2–14.0% on convex, and `malloc` 5.3–9.4% across the four profiles. These come
   from rational canonicalisation (`mpq` after each operation) and `mpq_class` temporaries. In
   cycles, gcd fell with the work removed on star (37.4 → 12.2 Gcyc) and less on convex
   (40.4 → 32.5 Gcyc). Fewer canonical forms in inner loops (keeping numerator and
   denominator unreduced and reducing once) would cut both.

## Caveats

- **One run per profile, sampled at 999 Hz (16K–134K samples).** The shares are of
  estimated cycles, and samples are not equally weighted: each carries the period since the
  previous one, and successive samples on the same call path are correlated. A binomial error
  from the sample count would not apply, so none is given. Run-to-run variation on a shared
  hosted runner is the larger uncertainty in any case. Use the shares to rank functions within
  a profile. Use the cycle estimates, not the shares, to compare a function's cost between
  profiles, and `profile.yml` (§9.1) to time anything.
- **The profiled build adds `-fno-omit-frame-pointer`**, so that `--call-graph fp` can walk
  the stacks, and runs under perf. `star-n32-s1` at `3aed523` took 53.4 s here against the
  40.7 s median of the hosted `scaling-full` run without perf (`spec/profile/scaling_full_summary.csv`,
  PR #99). The two numbers come from different runners and builds, so compare times and
  cycles only within this document.
- **Inclusive shares overlap.** A function and its callees are both counted, recursion can
  count a sample twice under one name, and lambdas inside `generate()` appear as separate
  rows. Read each column top-down, not as a sum.
- Templates are collapsed to `<...>` and parameter lists to `()` in the tables. The
  `perf-*.txt` files are perf's unmodified output and keep the full names.
- The cycle estimates multiply a rounded share by perf's approximate event count, so treat
  them as good to about two significant figures.
