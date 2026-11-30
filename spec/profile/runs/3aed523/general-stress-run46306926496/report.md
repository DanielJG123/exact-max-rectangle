# Profiling Report: `general-stress`

**Progress:** `[██████░░░░░░░░░░░░░░░░░░░░░░]  22.5%` (120/534 invocations in 1h47m53s)  
**Outcomes:** solved `114` · scope rejections `0` · timeouts `6` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `3aed5238628063a8dfb73d2dc490761b0ec39c7a` |
| Ray-shooting SHA | `6f3314ac3fcd55e7d12f404c9c0df62382c9e034` |
| Build | Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 |
| Runner image | `ubuntu24 (20261122.23.1)` |
| Machine / CPU | `Linux-7.0.0-1020-azure-x86_64-with-glibc2.39` / `x86_64` |
| Logical CPUs | `4` |
| Modes (interleaved) | `1, 4` × `3` repeats (timeout `300.0s`) |
| Corpus profile / size | `all` (89 cases, 89 in general-position scope, 0 with ProjectMIR reference areas) |
| ProjectMIR revision | `none` |
| Input SHA-256 | `11108cfdaf3de5f3f5228a9e8a6fac244d979645d126f302305a536d51c2dbfe` |
| Binary SHA-256 | `9586460766004cd86121f3e346c831401083599b60dff83310f03b6079e1ec0e` |

> [!CAUTION]
> **Exact verification (`--check`):** FAILED / INCOMPLETE (exit `1`, `89` unexpected/timed-out case(s) out of `89`). Independent timing results were still collected below.

| Check Case | Status | Detail |
| --- | --- | --- |
| `g2-convex-n16-s0` | `unknown` |  |
| `g2-convex-n16-s1` | `unknown` |  |
| `g2-convex-n16-s2` | `unknown` |  |
| `g2-convex-n32-s0` | `unknown` |  |
| `g2-convex-n32-s1` | `unknown` |  |
| `g2-convex-n32-s2` | `unknown` |  |
| `g2-convex-n64-s0` | `unknown` |  |
| `g2-convex-n64-s1` | `unknown` |  |
| `g2-convex-n64-s2` | `unknown` |  |
| `g2-convex-n128-s0` | `unknown` |  |
| `g2-convex-n128-s1` | `unknown` |  |
| `g2-convex-n128-s2` | `unknown` |  |
| `g2-star-n16-s0` | `unknown` |  |
| `g2-star-n16-s1` | `unknown` |  |
| `g2-star-n16-s2` | `unknown` |  |
| `g2-star-n32-s0` | `unknown` |  |
| `g2-star-n32-s1` | `unknown` |  |
| `g2-star-n32-s2` | `unknown` |  |
| `g2-star-n64-s0` | `unknown` |  |
| `g2-star-n64-s1` | `unknown` |  |
| `g2-star-n64-s2` | `unknown` |  |
| `g2-star-n128-s0` | `unknown` |  |
| `g2-star-n128-s1` | `unknown` |  |
| `g2-star-n128-s2` | `unknown` |  |
| `g2-spiky-n16-s0` | `unknown` |  |
| `g2-spiky-n16-s1` | `unknown` |  |
| `g2-spiky-n16-s2` | `unknown` |  |
| `g2-spiky-n32-s0` | `unknown` |  |
| `g2-spiky-n32-s1` | `unknown` |  |
| `g2-spiky-n32-s2` | `unknown` |  |
| `g2-spiky-n64-s0` | `unknown` |  |
| `g2-spiky-n64-s1` | `unknown` |  |
| `g2-spiky-n64-s2` | `unknown` |  |
| `g2-spiky-n128-s0` | `unknown` |  |
| `g2-spiky-n128-s1` | `unknown` |  |
| `g2-spiky-n128-s2` | `unknown` |  |
| `g2-mild-n16-s0` | `unknown` |  |
| `g2-mild-n16-s1` | `unknown` |  |
| `g2-mild-n16-s2` | `unknown` |  |
| `g2-mild-n32-s0` | `unknown` |  |
| `g2-mild-n32-s1` | `unknown` |  |
| `g2-mild-n32-s2` | `unknown` |  |
| `g2-mild-n64-s0` | `unknown` |  |
| `g2-mild-n64-s1` | `unknown` |  |
| `g2-mild-n64-s2` | `unknown` |  |
| `g2-mild-n128-s0` | `unknown` |  |
| `g2-mild-n128-s1` | `unknown` |  |
| `g2-mild-n128-s2` | `unknown` |  |
| `g2-stairs-t12-s0` | `unknown` |  |
| `g2-jittered-t12-s0` | `unknown` |  |
| `g2-stairs-t12-s1` | `unknown` |  |
| `g2-jittered-t12-s1` | `unknown` |  |
| `g2-stairs-t12-s2` | `unknown` |  |
| `g2-jittered-t12-s2` | `unknown` |  |
| `g2-stairs-t24-s0` | `unknown` |  |
| `g2-jittered-t24-s0` | `unknown` |  |
| `g2-stairs-t24-s1` | `unknown` |  |
| `g2-jittered-t24-s1` | `unknown` |  |
| `g2-stairs-t24-s2` | `unknown` |  |
| `g2-jittered-t24-s2` | `unknown` |  |
| `g2-stairs-t48-s0` | `unknown` |  |
| `g2-jittered-t48-s0` | `unknown` |  |
| `g2-stairs-t48-s1` | `unknown` |  |
| `g2-jittered-t48-s1` | `unknown` |  |
| `g2-stairs-t48-s2` | `unknown` |  |
| `g2-jittered-t48-s2` | `unknown` |  |
| `g2-parabola-n16-s0` | `unknown` |  |
| `g2-parabola-n16-s1` | `unknown` |  |
| `g2-parabola-n16-s2` | `unknown` |  |
| `g2-parabola-n32-s0` | `unknown` |  |
| `g2-parabola-n32-s1` | `unknown` |  |
| `g2-parabola-n32-s2` | `unknown` |  |
| `g2-parabola-n64-s0` | `unknown` |  |
| `g2-parabola-n64-s1` | `unknown` |  |
| `g2-parabola-n64-s2` | `unknown` |  |
| `g2-rotated-n16-s0` | `unknown` |  |
| `g2-rotated-n16-s1` | `unknown` |  |
| `g2-rotated-n16-s2` | `unknown` |  |
| `g2-rotated-n32-s0` | `unknown` |  |
| `g2-rotated-n32-s1` | `unknown` |  |
| `g2-rotated-n32-s2` | `unknown` |  |
| `g2-scaledtiny-n32-s0` | `unknown` |  |
| `g2-scaledhuge-n32-s0` | `unknown` |  |
| `g2-scaledtiny-n32-s1` | `unknown` |  |
| `g2-scaledhuge-n32-s1` | `unknown` |  |
| `g2-scaledtiny-n64-s0` | `unknown` |  |
| `g2-scaledhuge-n64-s0` | `unknown` |  |
| `g2-scaledtiny-n64-s1` | `unknown` |  |
| `g2-scaledhuge-n64-s1` | `unknown` |  |

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| convex | `1` | 12 | 12 | 0 | 0 | 0 | 459.9348 | 11.9548 | 129.4693 | 88.36 | 1.000 |
| convex | `4` | 12 | 12 | 0 | 0 | 0 | 394.2496 | 8.2804 | 115.4933 | 88.36 | 1.605 |
| mild | `1` | 12 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| mild | `4` | 12 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| near-collinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| near-collinear | `4` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| near-rectilinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| near-rectilinear | `4` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rectilinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rectilinear | `4` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rotated | `1` | 6 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rotated | `4` | 6 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| scale | `1` | 8 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| scale | `4` | 8 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| spiky | `1` | 12 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| spiky | `4` | 12 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| star | `1` | 12 | 6 | 0 | 2 | 0 | 174.6165 | 28.7611 | 52.3037 | 67.93 | 1.000 |
| star | `4` | 12 | 8 | 0 | 0 | 0 | 526.1137 | 22.4909 | 236.1802 | 68.24 | 2.251 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 18 | 634.5512 | 20.4810 | 137.3022 | 327.3722 | 148.6495 | 54990 | 773706 | 93.4% |
| `4` | 20 | 920.3633 | 49.1571 | 794.4727 | 351.4954 | 76.1302 | 69109 | 805376 | 92.1% |

## Scaling with `n` (`t ~ n^alpha`)

| Family | Mode | Sizes | Fitted Exponent `alpha` |
| --- | --- | --- | ---: |
| convex | `1` | 16, 32, 64, 128 | 2.236 |
| convex | `4` | 16, 32, 64, 128 | 2.524 |
| star | `1` | 16, 32 | 2.950 |
| star | `4` | 16, 32, 64 | 3.123 |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `g2-convex-n128-s0` | convex | 128 | 129.469299 | 120.947538 | 131.441945 | 10.494407 | `F` | `1.99991283257191` |
| `g2-convex-n128-s1` | convex | 128 | 128.411931 | 127.541944 | 131.652323 | 4.110379 | `F` | `1.999651625902` |
| `g2-convex-n128-s2` | convex | 128 | 125.613060 | 124.364939 | 127.697891 | 3.332952 | `F` | `1.99972801703857` |
| `g2-star-n32-s0` | star | 32 | 52.303680 | 52.186321 | 52.600936 | 0.414615 | `B1` | `0.374761330789952` |
| `g2-star-n32-s1` | star | 32 | 51.533060 | 51.290831 | 52.144134 | 0.853303 | `B1` | `0.546165531479605` |
| `g2-star-n32-s2` | star | 32 | 50.125708 | 49.851158 | 50.626384 | 0.775226 | `B1` | `0.513025037186952` |
| `g2-convex-n64-s1` | convex | 64 | 19.543823 | 19.520919 | 20.496987 | 0.976068 | `F` | `1.99871091570711` |
| `g2-convex-n64-s2` | convex | 64 | 19.481989 | 19.181152 | 19.716218 | 0.535066 | `F` | `1.99974216779996` |
| `g2-convex-n64-s0` | convex | 64 | 18.915168 | 18.811315 | 19.108998 | 0.297683 | `F` | `1.99788796139366` |
| `g2-star-n16-s2` | star | 16 | 7.396492 | 7.319859 | 7.563955 | 0.244096 | `B1` | `0.371155995846776` |

## Non-Solved Outcomes

| Case | Mode | Solved | Scope Rejection | Timeout | Error |
| --- | --- | ---: | ---: | ---: | ---: |
| `g2-star-n64-s0` | `1` | 0 | 0 | 3 | 0 |
| `g2-star-n64-s1` | `1` | 0 | 0 | 3 | 0 |

## Reproduction Command

```sh
/usr/bin/python3 tooling/tools/profile_runner.py build-solver/choi_benchmark workload-input/general_manifest.json profile-output --overwrite --workload-name general-stress --solver-rev 3aed5238628063a8dfb73d2dc490761b0ec39c7a --ray-rev 6f3314ac3fcd55e7d12f404c9c0df62382c9e034 --build 'Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1' --runner-image 'ubuntu24 (20261122.23.1)' --modes 1 4 --repeats 3 --timeout 300 --progress line --heartbeat 15 --assembly-binary build-solver/experiment_assembly --check-exit-code 1 --check-results-csv profile-output/check-results-stress.csv
```
