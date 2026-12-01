# Profiling Report: `scaling-full`

**Progress:** `[████████████████████████████] 100.0%` (405/405 invocations in 1h40m36s)  
**Outcomes:** solved `405` · scope rejections `0` · timeouts `0` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `3aed5238628063a8dfb73d2dc490761b0ec39c7a` |
| Ray-shooting SHA | `6f3314ac3fcd55e7d12f404c9c0df62382c9e034` |
| Build | Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 |
| Runner image | `ubuntu24 (20261122.23.1)` |
| Machine / CPU | `Linux-7.0.0-1020-azure-x86_64-with-glibc2.39` / `x86_64` |
| Logical CPUs | `4` |
| Modes (interleaved) | `full, 1, 4` × `3` repeats (timeout `300.0s`) |
| Corpus profile / size | `all` (45 cases, 45 in general-position scope, 0 with ProjectMIR reference areas) |
| ProjectMIR revision | `none` |
| Input SHA-256 | `4a30123493c9bc629f9b6752d142f7bead2bc93337343a56fb3d867735ee3007` |
| Binary SHA-256 | `9586460766004cd86121f3e346c831401083599b60dff83310f03b6079e1ec0e` |

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| mild | `full` | 15 | 15 | 0 | 0 | 0 | 401.3316 | 10.4012 | 94.0600 |  |  |
| mild | `1` | 15 | 15 | 0 | 0 | 0 | 166.9236 | 2.3196 | 42.4286 | 85.53 | 1.000 |
| mild | `4` | 15 | 15 | 0 | 0 | 0 | 76.7768 | 1.0509 | 19.6042 | 85.53 | 2.209 |
| spiky | `full` | 15 | 15 | 0 | 0 | 0 | 279.9014 | 8.8766 | 60.7107 |  |  |
| spiky | `1` | 15 | 15 | 0 | 0 | 0 | 177.9841 | 5.9151 | 37.8389 | 51.91 | 1.000 |
| spiky | `4` | 15 | 15 | 0 | 0 | 0 | 80.1160 | 2.4466 | 17.2763 | 51.91 | 2.218 |
| star | `full` | 15 | 15 | 0 | 0 | 0 | 334.5438 | 10.9499 | 68.9117 |  |  |
| star | `1` | 15 | 15 | 0 | 0 | 0 | 194.1790 | 5.5308 | 41.7769 | 64.73 | 1.000 |
| star | `4` | 15 | 15 | 0 | 0 | 0 | 88.4389 | 2.4710 | 18.9801 | 64.73 | 2.221 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 45 | 539.0868 | 57.6471 | 395.9523 | 6.1853 | 78.8785 | 44806 | 134031 | 74.9% |
| `4` | 45 | 245.3317 | 28.4557 | 185.5589 | 10.7217 | 31.2116 | 44806 | 134031 | 74.9% |

## Per-Type Totals (`largest_rectangles_by_type`, full solver)

| Part | Sum of Case Medians (s) | Share of Total (%) |
| --- | ---: | ---: |
| `setup` | 57.0440 | 5.6% |
| `A` | 0.1148 | 0.0% |
| `B1` | 14.7533 | 1.5% |
| `B2` | 27.5871 | 2.7% |
| `B3` | 385.3788 | 37.9% |
| `C` | 46.0998 | 4.5% |
| `D` | 16.3822 | 1.6% |
| `E` | 34.2601 | 3.4% |
| `F` | 434.6460 | 42.8% |
| `total` | 1015.7768 | 100.0% |

## Scaling with `n` (`t ~ n^alpha`)

| Family | Mode | Sizes | Fitted Exponent `alpha` |
| --- | --- | --- | ---: |
| mild | `1` | 8, 12, 16, 24, 32 | 3.346 |
| mild | `4` | 8, 12, 16, 24, 32 | 3.342 |
| mild | `full` | 8, 12, 16, 24, 32 | 2.727 |
| spiky | `1` | 8, 12, 16, 24, 32 | 2.827 |
| spiky | `4` | 8, 12, 16, 24, 32 | 2.831 |
| spiky | `full` | 8, 12, 16, 24, 32 | 2.440 |
| star | `1` | 8, 12, 16, 24, 32 | 2.971 |
| star | `4` | 8, 12, 16, 24, 32 | 3.002 |
| star | `full` | 8, 12, 16, 24, 32 | 2.527 |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `mild-n32-s1` | mild | 32 | 42.428551 | 42.092348 | 43.996062 | 1.903714 | `C` | `1.31922645871022` |
| `star-n32-s0` | star | 32 | 41.776945 | 40.930056 | 42.089923 | 1.159867 | `B1` | `0.374761330705783` |
| `mild-n32-s2` | mild | 32 | 41.726786 | 40.988164 | 41.832604 | 0.844440 | `B1` | `1.37836889701083` |
| `star-n32-s1` | star | 32 | 40.695339 | 40.021173 | 40.874337 | 0.853164 | `B1` | `0.546165532100541` |
| `star-n32-s2` | star | 32 | 39.397182 | 38.523538 | 40.121450 | 1.597912 | `B1` | `0.513025037131991` |
| `spiky-n32-s1` | spiky | 32 | 37.838930 | 37.807838 | 37.956495 | 0.148657 | `B1` | `0.454711633665963` |
| `spiky-n32-s2` | spiky | 32 | 34.759026 | 34.368125 | 34.933785 | 0.565660 | `C` | `0.191005895727168` |
| `mild-n32-s0` | mild | 32 | 33.468225 | 32.579289 | 33.514465 | 0.935176 | `B1` | `1.33448440198461` |
| `spiky-n32-s0` | spiky | 32 | 32.805025 | 32.296907 | 32.912540 | 0.615633 | `C` | `0.181828227398829` |
| `spiky-n24-s2` | spiky | 24 | 17.342182 | 17.216069 | 17.604580 | 0.388511 | `C` | `0.214094815413959` |

## Assembly Operation Counters (`experiment_assembly`)

```text
mode,type,wall_s,rotations,events,generated,evaluations,low,right,pair,cut,fanout,root_calls,roots,maxima,root_s,sign_s,maxima_s,batches,peak_families,scanned,peak_scanned,pairs,peak_pairs,C_foot_edge_scans,C_other_scans

[experiment_assembly timed out after 600.0s]
```

## Reproduction Command

```sh
/usr/bin/python3 tooling/tools/profile_runner.py build-solver/choi_benchmark workload-input/scaling_rings.txt profile-output --overwrite --workload-name scaling-full --solver-rev 3aed5238628063a8dfb73d2dc490761b0ec39c7a --ray-rev 6f3314ac3fcd55e7d12f404c9c0df62382c9e034 --build 'Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1' --runner-image 'ubuntu24 (20261122.23.1)' --modes full 1 4 --repeats 3 --timeout 300 --progress line --heartbeat 15 --assembly-binary build-solver/experiment_assembly
```
