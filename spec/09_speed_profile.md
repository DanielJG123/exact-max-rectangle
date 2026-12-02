# 9. Speed profile (issue #10)

A reproducible, single-place speed profile of `exact-max-rectangle` (`v0.1.0`, commit
`3aed5238628063a8dfb73d2dc490761b0ec39c7a`), replacing the scattered single-run numbers in
`spec/03` (3.17, 3.22, 3.26, 3.28) and `spec/08`. All public benchmark CSVs are committed
under `spec/profile/`.

## 9.1 Method & provenance

Every timed workload builds `choi_benchmark` and `experiment_assembly` in Release (`-O3`,
without `CHOI_FAST_TESTS`) before timing, runs one benchmark process at a time, and
interleaves modes (`full`, `1`, `4`) across three independent repeats per `(case, mode)`.
Reported wall times are medians across repeats, with min/max spread retained in the CSVs.

- **Timed surfaces:**
  - `full`: `largest_rectangles_by_type()` — unpruned per-type reference (`setup`, `A`, `B1`,
    `B2`, `B3`, `C`, `D`, `E`, `F`, `total`).
  - `1`, `4`, …: pruned `largest(P, &stats, threads)` with `LargestStats` stages
    (`setup`, `A-E`, `F generate`, `F evaluate`, `f_evaluated`, `f_pruned`).
    Note: when `threads > 1`, `TypeF::prepare()` (`F generate`) executes concurrently as an
    item in the `A-E` pool, so its wall duration overlaps `A-E` rather than adding to it.
  - `experiment_assembly`: deterministic operation counters (`events`, `generated`,
    `evaluations`, `root_calls`, `roots`, `maxima`, `root_s`, `sign_s`, `maxima_s`).

| Dataset | Environment | Solver SHA | Ray-shooting SHA | Modes × Repeats | Raw Bundles & Summary CSVs |
| --- | --- | --- | --- | --- | --- |
| Hosted `general-smoke` (release `v0.1.0`, run `46304636234`) | GitHub Actions `ubuntu-24.04` (`20261122.23.1`), 4 vCPU x86_64, g++ 13.3.0 (`-O3`), FLINT 3.0.1, GMP 6.3.0, MPFR 4.2.1 | `3aed5238` | `6f3314ac` (`v0.2.0`) | `full, 1, 4` × 3 (timeout 120s) | `spec/profile/runs/3aed523/general-smoke-run46304636234/`, `general_smoke_summary.csv`, `general_smoke_per_type.csv` |
| Hosted `scaling-full` (run `46306929004`) | GitHub Actions `ubuntu-24.04` (`20261122.23.1`), 4 vCPU x86_64, g++ 13.3.0 (`-O3`), FLINT 3.0.1, GMP 6.3.0, MPFR 4.2.1 | `3aed5238` | `6f3314ac` (`v0.2.0`) | `full, 1, 4` × 3 (timeout 300s) | `spec/profile/runs/3aed523/scaling-full-run46306929004/`, `scaling_full_summary.csv`, `scaling_full_per_type.csv`, `scaling_full_exponents.csv` |
| Hosted `general-stress` (run `46306926496`, 6h cap partial) | GitHub Actions `ubuntu-24.04` (`20261122.23.1`), 4 vCPU x86_64, g++ 13.3.0 (`-O3`), FLINT 3.0.1, GMP 6.3.0, MPFR 4.2.1 | `3aed5238` | `6f3314ac` (`v0.2.0`) | `1, 4` × 3 (timeout 300s) | `spec/profile/runs/3aed523/general-stress-run46306926496/`, `general_stress_summary.csv` |
| Local thread sweep & assembly counters | Windows 11, Intel Core i7-1280P (14 cores / 20 logical CPUs), 15.7 GB RAM, MSYS2 MinGW-w64 g++ 16.2.0 (`-O3`), GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0 | `3aed5238` | `6f3314ac` (`v0.2.0`) | `1, 2, 4, 8, 12` × 3 interleaved (`--stats`); `experiment_assembly` `n=8..20` (`incremental`) | `spec/profile/runs/3aed523/thread-sweep-local-star24/`, `thread-sweep-local-convex64/`, `thread_scaling_local.csv`, `assembly_scaling_local.csv` |
| Local dissertation realistic corpus (#11) | Same local Windows 11 / i7-1280P machine, MSYS2 g++ 16.2.0 (`-O3`), GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0; assembler branch `corpus-issue-11` (`3eacd65`, published by #132) | `ac5aab2` (identical `include/` to `3aed5238`) | `6f3314ac` (`v0.2.0`) | `full, 1, 4` × 3 (timeout 120s) | Summary & SHA-256 digests in §9.7; inputs public in `tests/corpus/realistic/` (#132); per-case repeats in the private bundle |

**Archiving policy:**
- **Runs cited by a spec:** commit the raw output bundle (raw `repeats.jsonl`, `summary.csv`, `report.md`, `run.json`, environment log, and input hashes) under `spec/profile/runs/<solver-sha>/` in the same PR so evidence survives GitHub Actions' 90-day artifact expiry.
- **Release-triggered runs:** `profile.yml` runs `general-smoke` on every release; attaching `profile-general-smoke-<version>.tar.gz` + SHA-256 to the GitHub Release is tracked in #120.
- **Scratch / ad-hoc runs:** remain 90-day GitHub Actions artifacts.

Input and binary SHA-256 digests recorded in the runs:
- `choi_benchmark` binary (`ubuntu-24.04` `3aed5238`): `9586460766004cd86121f3e346c831401083599b60dff83310f03b6079e1ec0e`
- `choi_benchmark` binary (local Windows MSYS2 `3aed5238`): `bb22c38e4cbcb3d36da026c24afb346723c3b168ba7b812abccc76c3f00d5ba9`
- `general-smoke` manifest: `b5caa24ea1594352a9baf8efb95f66f0bd6124df75fbfc5ee5bd8d01a00a4556`
- `scaling-full` rings: `4a30123493c9bc629f9b6752d142f7bead2bc93337343a56fb3d867735ee3007`
- `general-stress` manifest: `11108cfdaf3de5f3f5228a9e8a6fac244d979645d126f302305a536d51c2dbfe`
- Local thread sweep `star-n24-s0` ring (`star24.txt`): `f34d8e505838cc5d86080b59b0218b4c9fd85d692b353912f97e38e28ed19add`

## 9.2 Per-stage breakdown of `largest()`

### `scaling-full` (`star`, `spiky`, `mild`; `n ∈ {8, 12, 16, 24, 32}`, 45 cases, 405/405 solved)

| Mode | Solved | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | F Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 45/45 | 539.09 | 57.65 (10.7%) | 395.95 (73.4%) | 6.19 (1.1%) | 78.88 (14.6%) | 44,806 | 134,031 | 74.9% |
| `4` | 45/45 | 245.33 | 28.46 (11.6%) | 185.56 (75.6%) | 10.72 (overlapped) | 31.21 (12.7%) | 44,806 | 134,031 | 74.9% |

Key observations:
- **F-pruning works very well on non-convex `n = 8..32`:** it removes **74.9%** of determining
  sets overall (85.5% on `mild`, 64.7% on `star`, 51.9% on `spiky`), reducing type F's
  single-threaded cost from **434.65 s** (unpruned) to **85.06 s** (5.1× faster).
- **A–E now dominates the pruned solver on non-convex polygons:** after F pruning, **73.4%**
  of single-threaded wall time (`395.95 s / 539.09 s`) is spent in A–E, and §9.3 shows that
  **B3 alone accounts for almost all of it** (`385.38 s` in `full` mode).
- **Setup** (`RayShooter` + `EventMap` on `P` and its mirror) takes **10.7%** (`57.65 s`),
  scaling roughly `2.0×` on 4 threads (`28.46 s`).

### `general-smoke` (8 in-scope general-position cases, 72/72 solved; 11/11 `--check` passed)

| Mode | Solved | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | F Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 8/8 | 2.45 | 0.23 (9.3%) | 1.14 (46.5%) | 0.05 (2.0%) | 1.03 (41.9%) | 1,407 | 783 | 35.8% |
| `4` | 8/8 | 1.13 | 0.13 (11.5%) | 0.53 (47.2%) | 0.08 (overlapped) | 0.46 (40.5%) | 1,407 | 783 | 35.8% |

### `general-stress` (partial 6h hosted run — `convex n = 16..128` + `star n = 16..64`)

On large **convex** polygons (zero reflex vertices, so `A-E` is empty), the stage profile
inverts completely:

| Case (`convex`) | `n` | Mode `1` Wall (s) | Setup (s) | F Generate (s) | F Evaluate (s) | F Pruned (%) | Mode `4` Wall (s) | Speedup (4t/1t) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `g2-convex-n32-s0..s2` (median) | 32 | 4.59 | 0.04 | 1.06 (23%) | 3.44 (75%) | 89.3% | 2.54 | 1.81× |
| `g2-convex-n64-s0..s2` (median) | 64 | 19.48 | 0.18 | 8.87 (46%) | 10.07 (52%) | 92.6% | 13.93 | 1.40× |
| `g2-convex-n128-s0..s2` (median) | 128 | 128.41 | 0.76 | **99.19 (77%)** | 28.23 (22%) | 95.2% | 114.06 | **1.11×** |

By `n = 128` on convex polygons, **F-pruning removes 95.2%** of the ~201,000 determining
sets so `F Evaluate` is only 28.2 s (12.1 s on 4 threads), while **serial `TypeF::generate()`
takes ~99–101 s (77% of 1-thread time and 88% of 4-thread time)**, capping 4-thread speedup
at **1.11×**.

## 9.3 Per-type breakdown (`largest_rectangles_by_type`, full solver)

| Part | `general-smoke` Sum (s) | `general-smoke` Share | `scaling-full` Sum (s) | `scaling-full` Share |
| --- | ---: | ---: | ---: | ---: |
| `setup` | 0.227 | 4.6% | 57.04 | 5.6% |
| `A` | 0.002 | 0.0% | 0.11 | 0.0% |
| `B1` | 0.087 | 1.8% | 14.75 | 1.5% |
| `B2` | 0.185 | 3.8% | 27.59 | 2.7% |
| `B3` | 0.637 | 12.9% | **385.38** | **37.9%** |
| `C` | 0.302 | 6.1% | 46.10 | 4.5% |
| `D` | 0.114 | 2.3% | 16.38 | 1.6% |
| `E` | 0.261 | 5.3% | 34.26 | 3.4% |
| `F` | 3.111 | 63.1% | **434.65** | **42.8%** |
| **Total** | **4.934** | **100.0%** | **1,015.78** | **100.0%** |

At `n = 32` in `scaling-full`, **`B3` surpasses even unpruned `F`** on every non-convex
family (`star-n32-s1`: `B3 = 35.78 s` vs `F = 21.24 s`; `spiky-n32-s1`: `B3 = 29.82 s` vs
`F = 20.12 s`). Meanwhile `A`, `B1`, `B2`, `C`, `D`, and `E` combined account for only
**13.7%** (`139.2 s`) of the full solver and a tiny fraction of pruned `largest()` (where
B1, B2, C, D, and E share a single rotation per top vertex).

## 9.4 Scaling with `n`

### Wall-time scaling (`t ~ n^α`, `spec/profile/scaling_full_exponents.csv` & `general_stress_summary.csv`)

| Family | Mode | `n = 8` | `n = 12` | `n = 16` | `n = 24` | `n = 32` | `n = 64` | `n = 128` | Fitted `α` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `mild` | `1` (pruned) | 0.41 s | 1.12 s | 2.32 s | 11.96 s | 41.73 s | — | — | **3.35** |
| `mild` | `4` (pruned) | 0.20 s | 0.50 s | 1.05 s | 5.58 s | 19.53 s | — | — | **3.34** |
| `mild` | `full` | 1.83 s | 5.51 s | 10.40 s | 33.55 s | 83.73 s | — | — | **2.73** |
| `spiky` | `1` (pruned) | 0.85 s | 1.49 s | 5.92 s | 16.86 s | 34.76 s | — | — | **2.83** |
| `spiky` | `4` (pruned) | 0.37 s | 0.67 s | 2.45 s | 7.67 s | 15.26 s | — | — | **2.83** |
| `spiky` | `full` | 1.71 s | 4.43 s | 8.88 s | 25.95 s | 48.41 s | — | — | **2.44** |
| `star` | `1` (pruned) | 0.72 s | 1.45 s | 5.53 s | 17.61 s | 40.70 s | >300 s (TO) | — | **2.97** |
| `star` | `4` (pruned) | 0.33 s | 0.65 s | 2.47 s | 8.15 s | 18.98 s | 212–236 s | — | **3.00** (3.12 w/ 64) |
| `star` | `full` | 1.95 s | 4.86 s | 10.95 s | 28.22 s | 65.20 s | — | — | **2.53** |
| `convex` | `1` (pruned) | — | — | 1.10 s | — | 4.59 s | 19.48 s | 128.41 s | **2.24** (`n=32..128`: ~2.40) |
| `convex` | `4` (pruned) | — | — | 0.62 s | — | 2.54 s | 13.93 s | 114.06 s | **2.52** |

Notice that pruned `largest()` has a *higher* empirical exponent (`α ≈ 2.83–3.35`) than
`full` (`α ≈ 2.44–2.73`) on `n = 8..32`: at small `n`, constant/low-order `F` overhead
dominates `full`, whereas pruning removes most of `F` and exposes the steeper `O(k^2 n)`–
`O(k^2 n^2)` growth of `B3`. On `convex`, `F generate` grows as `O(n^3)` (`1.06 s → 8.87 s →
99.19 s` for `n = 32 → 64 → 128`, ~`8.4×–11.2×` per doubling!).

### Steady operation counts (`experiment_assembly`, `spec/profile/assembly_scaling_local.csv`)

Measured on `star(n, s=0)` for `n ∈ {8, 12, 16, 20}` (deterministic across machines):

| `n` | B1–E events (per pass) | B3 pairs (orig+mir) | B3 checks (orig+mir) | E families / root calls | F events | F DSs generated | F evaluations | F root calls | F `root_s` / `sign_s` / `wall_s` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 7 | 0 | 0 | 8 / 28 | 70 | 708 | 10,072 | 16,332 | 0.17 / 0.93 / 2.78 s |
| 12 | 237 | 720 | 551 | 174 / 998 | 106 | 1,420 | 20,306 | 32,644 | 0.45 / 2.30 / 6.52 s |
| 16 | 537 | 1,600 | 1,426 | 395 / 1,985 | 196 | 2,500 | 35,562 | 56,728 | 0.77 / 4.02 / 11.26 s |
| 20 | 814 | 1,520 | 2,253 | 551 / 3,224 | 294 | 3,926 | 51,496 | 84,340 | 1.12 / 5.40 / 16.39 s |

## 9.5 Thread scaling

### Hosted 4-vCPU runners (`ubuntu-24.04`)

- **`scaling-full` (`n = 8..32`):** median 4-thread speedup is **`2.21×–2.22×`** across all
  three families (`mild`: `2.209×`, `spiky`: `2.218×`, `star`: `2.221×`; total sum
  `539.09 s → 245.33 s` = **`2.20×`**).
- **`general-stress` `star` (`n = 16..32`):** **`2.25×`** on 4 threads.
- **`general-stress` `convex` (`n = 16..128`):** drops monotonically from **`1.81×`** (`n = 32`)
  to **`1.40×`** (`n = 64`) to **`1.11×`** (`n = 128`) as serial `TypeF::generate()` grows
  to 77% of 1-thread time.

### Local multi-core sweep (`1, 2, 4, 8, 12` threads on i7-1280P, interleaved via `profile_runner.py --stats`, `spec/profile/thread_scaling_local.csv`)

| Case | `1t` (s) | `2t` (s) | `4t` (s) | `8t` (s) | `12t` (s) | Speedup `2t` | Speedup `4t` | Speedup `8t` | Speedup `12t` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `star-n24-s0` | 24.37 | 13.89 | 9.26 | 7.32 | 6.75 | 1.76× | 2.63× | 3.33× | 3.61× |
| `g2-convex-n64-s0` | 26.79 | 21.90 | 19.77 | 18.86 | 17.49 | 1.22× | 1.36× | 1.42× | 1.53× |

**Where scaling stops and why (measured stage breakdowns in `spec/profile/thread_scaling_local.csv`):**
- *Note on `ae_s` at `≥ 2` threads:* when `threads > 1`, `largest_all()` schedules
  `TypeF::prepare()` (`f_gen_s`) inside the parallel A–E phase, so `ae_s` records the wall
  time of that entire phase (including `f_gen_s`). On `g2-convex-n64-s0` (zero reflex
  vertices), `ae_s` is `0.0002 s` at `1t` and `13.4–14.6 s` at `2–12t` (matching `f_gen_s`
  within 3 ms); the two columns overlap and should not be summed.
1. **Serial `TypeF::generate()` (`include/choi/type_f.hpp`):** scheduled as a single task
   (`f_item`) in `largest_all()`, and its `u = 0..n-1` `down_from()` loop runs serially. On
   `g2-convex-n64-s0`, `f_eval_s` drops from `12.84 s` (1t) to `3.85 s` (12t, `3.33×`), while
   `f_gen_s` stays pinned at `13.4–14.6 s` across all thread counts, capping 12-thread speedup
   at `1.53×`.
2. **Serial `RayShooter` construction (`include/choi/largest.hpp`) and coarse `A-E` task
   granularity:** `prs::RayShooter` builds serially (`setup_s` plateaus near `~1.0 s` on
   `star-n24-s0`); in `A-E`, each `(pass, u)` `TypeB3` invocation is a single indivisible task,
   so `ae_s` flattens from `17.42 s` (1t) to `5.23 s` (8t) and `5.10 s` (12t), limiting
   `star-n24-s0` to `3.61×` at 12 threads on a 14-core hybrid CPU.

## 9.6 Hot spots (inferred from stage timers and code inspection)

> **Note:** This section is inferred from `LargestStats` stage timers, per-type medians,
> `experiment_assembly` sub-timers (`root_s`, `sign_s`, `maxima_s`), and code inspection rather
> than a hardware sampling profiler capture. A measured `perf record` / VTune function-level
> capture (`star-n32-s1` at 1 thread and `g2-convex-n128-s0`) is tracked separately in #121.

1. **`TypeB3` (`include/choi/type_b3.hpp`) — #1 hotspot on non-convex polygons (~70% of pruned `largest()` on `n = 8..32`):**
   - For every `(u, v, e)` triple and chart, `run_pair()` computes `midpoint(e, v, c)` and
     `sides(e, v, c, k)` (calling `midpoint()` four times — including for `EndA`/`EndB`,
     where the midpoint is discarded — and running `reduced()` FLINT `fmpq_poly` GCDs)
     *before* checking the area floor.
   - No `O(1)` orientation-free geometric upper bound (e.g., distance/bounding-box bound on
     `{u, v, e}`) filters pairs before polynomial construction.
   - When `area_upper_bound()` returns `nullopt` (pole in chart), `contact_end()` runs in
     an `O(n)` inner loop over `top_ends_` and `right_ends_`, recomputing `midpoint()` and
     `sides()` on every alignment (`O(k^2 n^2)` symbolic work).
   - `check()` runs six exact `FieldRayShooter` ray shots *before* testing the candidate's
     area against `area_floor()`.
2. **Serial `TypeF::generate()` (`include/choi/type_f.hpp`) — #1 hotspot on large convex polygons (77% of `convex n = 128`):**
   - Runs `down_from(u, left[u])` and `down_from(u, right[u])` serially across `u = 0..n-1`,
     performing `O(n^3)` exact rational ray shots and quadratic root isolations on one thread.
   - Even on strictly convex polygons (where ray shooting is a simple `O(log n)` binary search
     and no reflex vertices exist), it runs the full general `RayShooter` and `O(n^3)` sweep.
3. **Exact algebraic evaluation & sign tests in `TypeF` (`include/choi/type_f.hpp`, `algebraic.hpp`):**
   - In `experiment_assembly`, `sign_s` (`FieldValue` / `sign_at` exact sign evaluation) is
     ~5× larger than `root_s` (`5.40 s` vs `1.12 s` at `n = 20`), with the remainder in
     exact `FieldRayShooter` feasibility walks and `fdetail::reduce()` `fmpq_poly` GCDs.
   - `RealRoot::real_roots` still factors into all complex roots via `qqbar_roots_fmpz_poly`
     rather than isolating positive real roots with Arb balls (`spec/08` §8.2).
4. **Setup (`prs::RayShooter` + `EventMap` on `P` and mirror) — ~10–12% of pruned runtime:**
   - `RayShooter` builds serially; `EventMap` runs twice (original and mirror), including full
     construction even when no reflex vertices exist (convex polygons).

## 9.7 Dissertation realistic corpus & office-style workload report (#11)

**Inputs published (#132).** The corpus is now in [`tests/corpus/realistic/`](../tests/corpus/realistic/README.md).
All its polygons are synthetic. Its `corpus.json` is byte-identical to the `corpus-all` input below.
`tools/realistic_corpus.py --committed` reproduces the `corpus-smoke` and `corpus-core` digests too.
The text below is the record as written when the inputs were private. The per-case repeats and
reports remain in the local bundles it names.

Measured locally on the 59-case realistic corpus against solver commit `ac5aab2` (same
`include/` solver sources as `v0.1.0` `3aed5238`; pre-release workflow commits) and the
private local corpus-assembler branch `corpus-issue-11` (`3eacd65`, not pushed to this public
repository). Raw inputs, per-case repeats, and reports are archived privately outside the
public repository in the local bundle `exact-max-rectangle-issue-10/run-2026-11-29/` with the
following SHA-256 provenance digests:

- `choi_benchmark.exe` (`ac5aab2` Release, Windows MSYS2): `636f1e11d4a1a55efb681cabdb3194e125d1e352f79aa5db557d95797530c0bf`
- `corpus-smoke/corpus.json`: `4a274e424ed732cc94e32fe0ce8f0e2d23cc92f4d5e126826110542bc63ca541`
- `corpus-core/corpus.json`: `b7d5606c9bee20bb31123265993f71e1929f37acfd07f8690b466f236fa9135f`
- `corpus-all/corpus.json`: `e217e8cc341db6fc94c4da17f9780a725fb2aca5c73c16a0591e061aee6864e0`
- `smoke-run/repeats.jsonl`: `a7ef02a3dfd55f1f1850c1109e8b1c5be8ac5a73681866afe656894902704413`
- `core-run/repeats.jsonl`: `7360b326a7f088fe49f016324d6140ffa35b8468bfc793a54e2282477d5df2c7`
- `stress-run/repeats.jsonl`: `400ab9944248ce4215dd6023abb3f9eed9bf19482ec8403031389b99384b20d1`
- `core-run/summary.csv`: `a047cc5b35ec19f7e09e5179438c060b6f956b90e2d6b43751b82cda200ce941`
- `RUN-REPORT.md`: `4144895a20058d4bcc6d6d4a72d640799002f4f5112b9800ed78969f09b20e3d`

### Tier outcomes (timeout 120 s per invocation, 3 repeats interleaved)

| Tier | Cases | In general-position scope | Scope rejections (collinear) | Mode `4` solved (3/3) | Mode `1` solved (3/3) | Mode `full` solved (3/3) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `smoke` | 12 | 10 | 2 | 10/10 | 10/10 | 10/10 |
| `core` | 55 | 49 | 6 | **49/49** | 48/49 (+1 partial) | 45/49 (+3 partial, 1 err/TO) |
| `stress` (`n = 32..60`) | 4 | 4 | 0 | 0/4 (+1 partial: `n=36`, 110.0 s) | 0/4 (4 TO) | 0/4 (4 TO) |

### Separate office-style vs non-office latency (`core`, solved in-scope cases)

| Cohort | In-scope cases | Mode `full` median (max) | Mode `1` median (max) | Mode `4` median (max) |
| --- | ---: | ---: | ---: | ---: |
| **Office-style (`office`)** | 28 (`n = 4..28`) | 1.17 s (79.20 s) | 0.43 s (76.22 s) | **0.19 s** (27.82 s) |
| **Non-office & control** | 21 (`n = 8..20`) | 18.65 s | 1.79 s | **0.60 s** |

- **Geometric checks & ProjectMIR reference comparison:**
  - `test_largest` passed (`106 checks, 0 failures`) and `choi_benchmark --check` confirmed
    exact full-vs-pruned agreement (`CHECK same`) on every solved case.
  - Of the 38 ProjectMIR reference entries, 4 were collinear scope rejections (at `ac5aab2`,
    prior to issue #83). Of the **34 in-scope reference cases**, **33 matched ProjectMIR's
    recorded area to relative error `≤ 1e-12`**, and 1 (`S8-valtr16-000`, type `F`) differed
    by `8.93e-6` relative (`43.647953` here vs `43.648343` in ProjectMIR).
  - **Correction (issue #127, fixed in #131):** that difference was a miss by this solver, not
    an overshoot by ProjectMIR. A strictly interior rectangle of area above `43.6483427` exists,
    so `43.647953` was not the maximum in either search mode (full-vs-pruned agreement
    `CHECK same` is not evidence of maximality, since both share candidate generation). Type F
    built its F1 rectangles only with the middle corner at the midpoint or at an end of e1. It
    missed the rectangles whose bottom-left (top-right) corner is pinned at a vertex of el (e2)
    over a range of orientations (spec/06, reading F12). With F12 (#131, `5004e91`), both modes
    return `43.648342843845228` on this case.
- **Observed practical size & scope limits (at `v0.1.0`):**
  - **Input scope:** at `v0.1.0`, any collinear vertex triple raises `GeneralPositionError`
    (6/55 core cases rejected; addressed by issue #83).
  - **Size ceiling:** typical office floor plans (`n ≤ 20`) solve in **0.19 s median** (up to
    ~3.7 s at `n = 20`) on 4 threads; `n = 28` takes ~28 s on 4 threads; `n = 32–36` reaches
    the 120 s single-invocation ceiling (non-convex `n = 64` takes ~212–236 s on 4 threads in
    hosted `general-stress`, and `n = 48–60` traced outlines time out at 120 s).

The tables above are the `v0.1.0` baseline and are kept as recorded. They reproduce with
`profile_runner.py --scope-policy general-position` (10/12 smoke and 49/55 core cases in
scope, the same six out).

### Rerun at `6b288a5` under the current input scope (#128)

Since #98, the public solver accepts non-consecutive collinear vertices. `profile_runner.py`
now expects the input scope of the revision under test (`--scope-policy current`, the
default). Only genuine input rejections are out of scope: straight-angle vertices, cases
marked `rejected`, and cases with an expected diagnostic. A `GeneralPositionError` for a valid
collinear polygon now counts as an error, not an expected rejection. Under this policy all 55
core cases are in scope, including the six the baseline excluded: `G3-01-rebate-collinear`,
`G3-02-setbacks-same-line`, `S7-orth12-000`, `S12-orthL18-000`,
`R11-office-neck20-as-drawn` and `R11-office-bays28-as-drawn`.

- **Revisions and build:** solver `6b288a5` (main after #98/#99, before #131);
  pedestrian-ray-shooting `6f3314ac` (`v0.2.0`, the pin at `6b288a5`); corpus assembler
  `corpus-issue-11` `3eacd65`; the same Windows i7-1280P and MSYS2 g++ 16.2.0 `-O3` toolchain as
  the baseline.
- **Provenance:** private bundle `exact-max-rectangle-issue-10/run-2026-12-01-issue128/`.
  - `choi_benchmark.exe`: `3684ead8a7790f95bca5b977b27199e9b02aa96117013f87f46b6e584acb34ba`
  - `corpus-core/corpus.json` (the same input as the baseline):
    `b7d5606c9bee20bb31123265993f71e1929f37acfd07f8690b466f236fa9135f`
  - `core-check/check-native.csv`: `0dc3a16b6956f3dc12ed82073616691009a0aa2ac3c7023e3eb159873cea0cf5`

**Checked answers (`choi_benchmark --check`, one run per case, timeout 300 s):**

| Core cases | Answered | Errors | Timeouts | Full and pruned agree | Exactly valid | ProjectMIR area matches |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 55 | **55** | 0 | 0 | 55/55 | 55/55 | **37/38** (the miss is `S8-valtr16-000`, #127) |

- **The six formerly excluded cases are all answered.** The four with a ProjectMIR area match
  it exactly:
  - `G3-01-rebate-collinear`: 218.44 (D)
  - `G3-02-setbacks-same-line`: 240 (F)
  - `S7-orth12-000`: 16 (C)
  - `S12-orthL18-000`: 144 (E)

  The two as-drawn office plans have no reference: `R11-office-neck20-as-drawn` gives 216.32
  (B3) and `R11-office-bays28-as-drawn` 330.72 (C).
- **Historical `S8-valtr16-000` miss at `6b288a5` (subsequently fixed in #131):** at `6b288a5`,
  `S8-valtr16-000` still returned `43.647953` in both modes, below the strictly feasible
  ≈ `43.648343` (#127); the historical **37/38** match count above records this pre-#131 result.
  With #131 (`5004e91`, reading F12) on `main`, both modes return `43.648342843845228` on
  `S8-valtr16-000`, matching ProjectMIR.
- **Check time:** median 12.4 s per case for full plus pruned; the slowest is
  `S11-spiky12-000` at 156.8 s.

**Timing (`profile_runner.py`, modes `full 1 4`, 3 repeats interleaved, timeout 120 s):**

| Tier | Cases | In scope | Scope rejections | Mode `4` solved (3/3) | Mode `1` solved (3/3) | Mode `full` solved (3/3) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `core` | 55 | 55 | 0 | **55/55** | **55/55** | **55/55** |
| `stress` (`n = 32..60`) | 4 | 4 | 0 | 1/4 (`n = 36`, 17.64 s) | 1/4 (`n = 36`, 54.62 s) | 0/4 (4 TO) |

No errors and no timeouts in the core tier (495/495 invocations solved). In the stress tier,
`R11-office-long-facade36` now solves 3/3 in modes `4` and `1`. In the baseline it was a
partial (110.0 s) in mode `4` only. It still times out in mode `full`. The three traced
outlines (`n = 32, 48, 60`) still time out in every mode (30 of 36 stress invocations).

| Cohort (`core`) | Cases | Mode `full` median (max) | Mode `1` median (max) | Mode `4` median (max) | Median 4-thread speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Office-style (`office`)** | 34 (`n = 4..28`) | 2.49 s (100.16 s) | 0.84 s (41.36 s) | **0.32 s** (12.65 s) | 2.74× |
| **Non-office & control** | 21 (`n = 3..20`) | 9.60 s (49.69 s) | 2.95 s (21.37 s) | **1.10 s** (7.10 s) | 2.56× |

- **The cohorts are not comparable with the baseline table.** The office cohort now has 34
  cases instead of 28, and the six added cases include some of the largest plans. Office plans
  with `n ≤ 20` take 0.26 s median on 4 threads (max 6.71 s).
- **Slowest cases (mode `full` / `1` / `4`, median s):**
  - `R11-office-bays28-near` (`n = 28`): 100.16 / 41.36 / 12.65
  - `R11-office-tapered24`: 63.74 / 20.62 / 6.80
  - `S12-orthL18-000` (formerly excluded): 57.53 / 16.39 / 5.16
  - `R11-office-offset-wings20`: 50.30 / 19.33 / 6.71
  - `S8-star20-000` (non-office): 49.69 / 21.37 / 7.10
- **The formerly excluded cases are not outliers.** On 4 threads they take 0.10 s
  (`G3-01-rebate-collinear`), 0.30 s (`G3-02-setbacks-same-line`), 1.16 s (`S7-orth12-000`),
  5.16 s (`S12-orthL18-000`), and 6.69 s (`R11-office-bays28-as-drawn`, `n = 28`).
- **The same 49 cases against the baseline:** total median time fell from 450.2 s to 229.6 s
  in mode `1` and from 118.5 s to 77.0 s in mode `4`. The per-case median ratio is 1.07
  (mode `1`) and 1.19 (mode `4`), so the small cases did not get faster. The two runs use
  different solver revisions (`ac5aab2` and `6b288a5`) on a laptop whose clock varies, so
  this comparison does not attribute a speed-up or a slow-down to any change.
- **Digests:**
  - `core-run/repeats.jsonl`: `1ad495745a6babf42439fe6450b9a5fb39db33a162f3c8dfe7272a5a0502682d`
  - `core-run/summary.csv`: `b21be97fdab0d99f2996bc020b25f3b3ccd591e027f71d18f2a4a31f78b03297`
  - `core-run/cohort_summary.csv`: `56de7c2a5148a8a5f8fda6d994cf4e17f6237a96fc388d1901ccf81513fc92cb`
  - `stress-run/repeats.jsonl`: `8a64d773bc0c9594163d9915ba6b3ca3fdd32a80214e7a6d7401300cc8945111`
  - `stress-run/summary.csv`: `1869ac6158fdf6beb2c3ed06d7458de95a00c481c83a090018c237db732d9c94`

## 9.8 Reproducing every table

### Hosted GitHub Actions (`profile.yml`)

```sh
# 1. Public general-purpose smoke baseline (also runs automatically on GitHub Releases)
gh workflow run profile.yml -f workload=general-smoke -f modes="full 1 4" -f repeats=3 -f timeout_seconds=120

# 2. Full scaling suite (star / spiky / mild, n = 8..32)
gh workflow run profile.yml -f workload=scaling-full -f modes="full 1 4" -f repeats=3 -f timeout_seconds=300

# 3. Public general-purpose stress suite (1t vs 4t, 300s timeout)
gh workflow run profile.yml -f workload=general-stress -f modes="1 4" -f repeats=3 -f timeout_seconds=300
```

### Local commands

```sh
# Build Release benchmark & assembly counter executables
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCHOI_BUILD_TESTS=ON
cmake --build build --target choi_benchmark experiment_assembly -j 1

# Reproduce general-smoke locally
python3 tools/general_corpus.py rings --tier smoke --output build/general-smoke
python3 tools/general_corpus.py check build/choi_benchmark build/general-smoke --tier smoke
python3 tools/profile_runner.py build/choi_benchmark build/general-smoke/general_manifest.json build/profile-smoke \
  --workload-name general-smoke --solver-rev "$(git rev-parse HEAD)" \
  --ray-rev "$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' CMakeLists.txt | awk '{print $2}')" \
  --build "Release local" --modes full 1 4 --repeats 3 --timeout 120 \
  --assembly-binary build/experiment_assembly

# Reproduce scaling-full rings (all three families: 45 cases) & per-size assembly counters
: > build/scaling_rings.txt
for fam in star spiky mild; do
  python3 tools/benchmark.py rings --family "$fam" --sizes 8 12 16 24 32 --seeds 3 >> build/scaling_rings.txt
done
python3 tools/profile_runner.py build/choi_benchmark build/scaling_rings.txt build/profile-scaling \
  --workload-name scaling-full --solver-rev "$(git rev-parse HEAD)" \
  --ray-rev "$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' CMakeLists.txt | awk '{print $2}')" \
  --build "Release local" --modes full 1 4 --repeats 3 --timeout 300

for n in 8 12 16 20; do
  python3 tools/benchmark.py rings --sizes "$n" --seeds 1 > "build/asm_n${n}.txt"
  ./build/experiment_assembly "build/asm_n${n}.txt" incremental
done

# Reproduce interleaved local thread sweeps (1, 2, 4, 8, 12 threads with --stats)
python3 tools/benchmark.py rings --sizes 24 --seeds 1 > build/star24.txt
python3 tools/profile_runner.py build/choi_benchmark build/star24.txt build/thread-sweep-local-star24 \
  --workload-name thread-sweep-local-star24 --solver-rev "$(git rev-parse HEAD)" \
  --ray-rev "$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' CMakeLists.txt | awk '{print $2}')" \
  --build "Release local" --modes 1 2 4 8 12 --repeats 3 --timeout 180

python3 tools/general_corpus.py rings --tier stress --output build/general-stress
python3 tools/profile_runner.py build/choi_benchmark build/general-stress/general_manifest.json build/thread-sweep-local-convex64 \
  --workload-name thread-sweep-local-convex64 --solver-rev "$(git rev-parse HEAD)" \
  --ray-rev "$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' CMakeLists.txt | awk '{print $2}')" \
  --build "Release local" --modes 1 2 4 8 12 --repeats 3 --timeout 180 --case g2-convex-n64-s0
```

The §9.7 rerun (#128) used the #11 corpus, now public in `tests/corpus/realistic/` (#132).
`--scope-policy current` is the default; pass `--scope-policy general-position` to reproduce
the baseline's counts. `--committed --profile core` reproduces the archived `corpus-core`
input byte for byte. The `all` profile is the committed `corpus.json` itself.

```sh
python3 tools/realistic_corpus.py --committed --profile core --output build/realistic-core
CORPUS=build/realistic-core/corpus.json
OUT=exact-max-rectangle-issue-10/run-2026-12-01-issue128
python3 tools/profile_runner.py build/choi_benchmark "$CORPUS" "$OUT/core-check" --check-only \
  --check-output "$OUT/core-check/check-native.csv" --solver-rev 6b288a5 --ray-rev 6f3314ac \
  --build "Release local" --timeout 300 --expect-profile core
python3 tools/profile_runner.py build/choi_benchmark "$CORPUS" "$OUT/core-run" \
  --workload-name realistic-core --solver-rev 6b288a5 --ray-rev 6f3314ac --build "Release local" \
  --modes full 1 4 --repeats 3 --timeout 120 --expect-profile core
python3 tools/profile_runner.py build/choi_benchmark \
  tests/corpus/realistic/corpus.json "$OUT/stress-run" \
  --workload-name realistic-stress --tier stress --solver-rev 6b288a5 --ray-rev 6f3314ac \
  --build "Release local" --modes full 1 4 --repeats 3 --timeout 120
```
