# Profiling Report: `general-stress`

**Progress:** `[██████████████░░░░░░░░░░░░░░]  51.7%` (138/267 invocations in 2h52m06s)  
**Outcomes:** solved `117` · scope rejections `0` · timeouts `21` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `16c15cd443dddd88709f01bde5c683a022c0e1bf` |
| Ray-shooting SHA | `8c4e5962b5a4efffa617d3fba3e7f15522e2a6d9` |
| Build | Release (-O3), g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, libflint-dev=3.4.0-1 libgmp-dev=2:6.3.0+dfsg-5ubuntu2 libmpfr-dev=4.2.2-3 |
| Runner image | `ubuntu26 (20261214.36.1)` |
| Machine / CPU | `Linux-7.0.0-1024-azure-x86_64-with-glibc2.43` / `unknown` |
| Logical CPUs | `4` |
| Modes (interleaved) | `1` × `3` repeats (timeout `300.0s`) |
| Corpus profile / size | `all` (89 cases, 89 in scope under the `current` input policy, 0 with ProjectMIR reference areas) |
| ProjectMIR revision | `none` |
| Input SHA-256 | `11108cfdaf3de5f3f5228a9e8a6fac244d979645d126f302305a536d51c2dbfe` |
| Binary SHA-256 | `f1f04da2309fd7b0b484a53d702315a2047c33c09dab46dfc41fae43e3762231` |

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
| convex | `1` | 12 | 12 | 0 | 0 | 0 | 180.5285 | 5.6830 | 48.3356 | 89.66 | 1.000 |
| mild | `1` | 12 | 9 | 0 | 1 | 0 | 326.8189 | 15.2594 | 101.8748 | 92.26 | 1.000 |
| near-collinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| near-rectilinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rectilinear | `1` | 9 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| rotated | `1` | 6 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| scale | `1` | 8 | 0 | 0 | 0 | 0 |  |  |  |  |  |
| spiky | `1` | 12 | 9 | 0 | 3 | 0 | 388.3020 | 17.9920 | 115.1304 | 60.67 | 1.000 |
| star | `1` | 12 | 9 | 0 | 3 | 0 | 439.6474 | 17.2002 | 125.8750 | 75.57 | 1.000 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 39 | 1335.2968 | 113.8199 | 861.8581 | 133.6949 | 223.8670 | 191421 | 1789418 | 90.3% |

## Scaling with `n` (`t ~ n^alpha`)

| Family | Mode | Sizes | Fitted Exponent `alpha` |
| --- | --- | --- | ---: |
| convex | `1` | 16, 32, 64, 128 | 1.900 |
| mild | `1` | 16, 32, 64 | 2.797 |
| spiky | `1` | 16, 32, 64 | 2.246 |
| star | `1` | 16, 32, 64 | 2.429 |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `g2-star-n64-s1` | star | 64 | 125.875035 | 125.599017 | 125.946547 | 0.347530 | `B1` | `0.258903750718312` |
| `g2-star-n64-s2` | star | 64 | 122.844356 | 122.801429 | 123.504800 | 0.703371 | `B1` | `0.198534812085951` |
| `g2-star-n64-s0` | star | 64 | 122.800764 | 122.797996 | 122.894835 | 0.096839 | `B2` | `0.257461767330278` |
| `g2-spiky-n64-s1` | spiky | 64 | 115.130424 | 114.987145 | 115.530297 | 0.543152 | `B2` | `0.0866074123908496` |
| `g2-spiky-n64-s2` | spiky | 64 | 103.706267 | 103.633200 | 104.107355 | 0.474155 | `E` | `0.0911562845250247` |
| `g2-mild-n64-s1` | mild | 64 | 101.874809 | 101.557374 | 101.946701 | 0.389327 | `B1` | `1.12505890767416` |
| `g2-spiky-n64-s0` | spiky | 64 | 100.943021 | 100.759469 | 100.999959 | 0.240490 | `B2` | `0.112585463164175` |
| `g2-mild-n64-s0` | mild | 64 | 88.498046 | 87.744466 | 88.700647 | 0.956181 | `E` | `1.16225170625514` |
| `g2-mild-n64-s2` | mild | 64 | 86.318257 | 86.290830 | 86.700349 | 0.409519 | `B3` | `1.21388504175412` |
| `g2-convex-n128-s0` | convex | 128 | 48.335602 | 46.608397 | 48.867604 | 2.259207 | `F` | `1.99991283257191` |

## Non-Solved Outcomes

| Case | Mode | Solved | Scope Rejection | Timeout | Error |
| --- | --- | ---: | ---: | ---: | ---: |
| `g2-star-n128-s0` | `1` | 0 | 0 | 3 | 0 |
| `g2-star-n128-s1` | `1` | 0 | 0 | 3 | 0 |
| `g2-star-n128-s2` | `1` | 0 | 0 | 3 | 0 |
| `g2-spiky-n128-s0` | `1` | 0 | 0 | 3 | 0 |
| `g2-spiky-n128-s1` | `1` | 0 | 0 | 3 | 0 |
| `g2-spiky-n128-s2` | `1` | 0 | 0 | 3 | 0 |
| `g2-mild-n128-s0` | `1` | 0 | 0 | 3 | 0 |

## Reproduction Command

```sh
/usr/bin/python3 tooling/tools/profile_runner.py build-solver/choi_benchmark workload-input/general_manifest.json profile-output --overwrite --workload-name general-stress --scope-policy current --solver-rev 16c15cd443dddd88709f01bde5c683a022c0e1bf --ray-rev 8c4e5962b5a4efffa617d3fba3e7f15522e2a6d9 --build 'Release (-O3), g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, libflint-dev=3.4.0-1 libgmp-dev=2:6.3.0+dfsg-5ubuntu2 libmpfr-dev=4.2.2-3' --runner-image 'ubuntu26 (20261214.36.1)' --modes 1 --repeats 3 --timeout 300 --progress line --heartbeat 15 --assembly-binary build-solver/experiment_assembly --check-exit-code 1 --check-results-csv profile-output/check-results-stress.csv
```
