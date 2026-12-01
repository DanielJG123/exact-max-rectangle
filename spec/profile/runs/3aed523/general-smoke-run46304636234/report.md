# Profiling Report: `general-smoke`

**Progress:** `[████████████████████████████] 100.0%` (72/72 invocations in 00m32s)  
**Outcomes:** solved `72` · scope rejections `0` · timeouts `0` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `3aed5238628063a8dfb73d2dc490761b0ec39c7a` |
| Ray-shooting SHA | `6f3314ac3fcd55e7d12f404c9c0df62382c9e034` |
| Build | Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 |
| Runner image | `ubuntu24 (20261122.23.1)` |
| Machine / CPU | `Linux-7.0.0-1018-aws-x86_64-with-glibc2.39` / `x86_64` |
| Logical CPUs | `4` |
| Modes (interleaved) | `full, 1, 4` × `3` repeats (timeout `120.0s`) |
| Corpus profile / size | `all` (8 cases, 8 in general-position scope, 0 with ProjectMIR reference areas) |
| ProjectMIR revision | `none` |
| Input SHA-256 | `b5caa24ea1594352a9baf8efb95f66f0bd6124df75fbfc5ee5bd8d01a00a4556` |
| Binary SHA-256 | `9586460766004cd86121f3e346c831401083599b60dff83310f03b6079e1ec0e` |

> [!NOTE]
> **Exact verification (`--check`):** PASSED (`11` checked cases, 0 unexpected outcomes).

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| axis | `full` | 3 | 3 | 0 | 0 | 0 | 0.3070 | 0.1284 | 0.1419 |  |  |
| axis | `1` | 3 | 3 | 0 | 0 | 0 | 0.1427 | 0.0586 | 0.0610 | 25.33 | 1.000 |
| axis | `4` | 3 | 3 | 0 | 0 | 0 | 0.0980 | 0.0403 | 0.0414 | 25.33 | 1.418 |
| narrow | `full` | 1 | 1 | 0 | 0 | 0 | 4.1121 | 4.1121 | 4.1121 |  |  |
| narrow | `1` | 1 | 1 | 0 | 0 | 0 | 2.0712 | 2.0712 | 2.0712 | 44.91 | 1.000 |
| narrow | `4` | 1 | 1 | 0 | 0 | 0 | 0.8837 | 0.8837 | 0.8837 | 44.91 | 2.344 |
| near-collinear | `full` | 1 | 1 | 0 | 0 | 0 | 0.2473 | 0.2473 | 0.2473 |  |  |
| near-collinear | `1` | 1 | 1 | 0 | 0 | 0 | 0.0860 | 0.0860 | 0.0860 | 42.86 | 1.000 |
| near-collinear | `4` | 1 | 1 | 0 | 0 | 0 | 0.0494 | 0.0494 | 0.0494 | 42.86 | 1.740 |
| oblique | `full` | 1 | 1 | 0 | 0 | 0 | 0.1621 | 0.1621 | 0.1621 |  |  |
| oblique | `1` | 1 | 1 | 0 | 0 | 0 | 0.0797 | 0.0797 | 0.0797 | 26.94 | 1.000 |
| oblique | `4` | 1 | 1 | 0 | 0 | 0 | 0.0525 | 0.0525 | 0.0525 | 26.94 | 1.520 |
| scale | `full` | 2 | 2 | 0 | 0 | 0 | 0.1054 | 0.0527 | 0.0632 |  |  |
| scale | `1` | 2 | 2 | 0 | 0 | 0 | 0.0661 | 0.0331 | 0.0398 | 9.09 | 1.000 |
| scale | `4` | 2 | 2 | 0 | 0 | 0 | 0.0445 | 0.0223 | 0.0260 | 9.09 | 1.476 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 8 | 2.4458 | 0.2279 | 1.1378 | 0.0481 | 1.0260 | 1407 | 783 | 35.8% |
| `4` | 8 | 1.1281 | 0.1297 | 0.5330 | 0.0770 | 0.4570 | 1407 | 783 | 35.8% |

## Per-Type Totals (`largest_rectangles_by_type`, full solver)

| Part | Sum of Case Medians (s) | Share of Total (%) |
| --- | ---: | ---: |
| `setup` | 0.2274 | 4.6% |
| `A` | 0.0020 | 0.0% |
| `B1` | 0.0866 | 1.8% |
| `B2` | 0.1853 | 3.8% |
| `B3` | 0.6366 | 12.9% |
| `C` | 0.3015 | 6.1% |
| `D` | 0.1135 | 2.3% |
| `E` | 0.2614 | 5.3% |
| `F` | 3.1114 | 63.1% |
| `total` | 4.9339 | 100.0% |

## Scaling with `n` (`t ~ n^alpha`)

| Family | Mode | Sizes | Fitted Exponent `alpha` |
| --- | --- | --- | ---: |
| axis | `1` | 4, 6 | 2.355 |
| axis | `4` | 4, 6 | 2.276 |
| axis | `full` | 4, 6 | 3.218 |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `g1-corridor` | narrow | 12 | 2.071185 | 2.065971 | 2.077984 | 0.012013 | `D` | `3.90502356988795` |
| `g1-near-collinear` | near-collinear | 5 | 0.086017 | 0.085928 | 0.086166 | 0.000238 | `D` | `11.999999996` |
| `g1-oblique-L` | oblique | 6 | 0.079749 | 0.079135 | 0.079892 | 0.000757 | `D` | `250` |
| `g1-axis-L` | axis | 6 | 0.061001 | 0.060907 | 0.061068 | 0.000161 | `D` | `10` |
| `g1-square-notch` | axis | 6 | 0.058644 | 0.058574 | 0.060313 | 0.001739 | `D` | `12` |
| `g1-scale-tiny` | scale | 4 | 0.039773 | 0.039717 | 0.039810 | 0.000093 | `F` | `1.2e-17` |
| `g1-scale-huge` | scale | 4 | 0.026359 | 0.026317 | 0.026500 | 0.000183 | `F` | `1.2e+19` |
| `g1-axis-rect` | axis | 4 | 0.023027 | 0.022643 | 0.027395 | 0.004752 | `F` | `12` |

## Assembly Operation Counters (`experiment_assembly`)

```text
mode,type,wall_s,rotations,events,generated,evaluations,low,right,pair,cut,fanout,root_calls,roots,maxima,root_s,sign_s,maxima_s,batches,peak_families,scanned,peak_scanned,pairs,peak_pairs,C_foot_edge_scans,C_other_scans
incremental,A,0.0020,0,0,52,0,0,0,0,0,0,0,0,0,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,B1,0.0870,8,199,0,21,8,15,1,0,0,0,0,0,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,B2,0.0859,8,199,0,0,20,26,2,0,0,0,0,0,0.0000,0.0000,0.0000,112,0,0,0,0,0,0,0
incremental,B2 mirror,0.0991,8,199,0,0,23,21,3,0,0,0,0,0,0.0000,0.0000,0.0000,112,0,0,0,0,0,0,0
incremental,B3,0.3172,8,0,144,59,0,0,0,0,0,0,0,0,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,B3 mirror,0.3170,8,0,144,65,0,0,0,0,0,0,0,0,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,C,0.1381,8,199,59,82,33,19,0,23,51,166,534,3,0.0175,0.0010,0.0167,112,4,13,2,0,0,11,0
incremental,C mirror,0.1619,8,199,73,102,43,15,0,29,61,184,573,10,0.0175,0.0012,0.0199,112,4,9,2,0,0,7,0
incremental,D,0.1120,8,199,41,50,13,27,0,9,34,143,425,18,0.0092,0.0007,0.0079,112,2,0,0,0,0,0,0
incremental,E,0.2597,8,199,137,201,57,68,0,64,118,905,2621,58,0.0613,0.0100,0.0468,112,6,73,4,76,4,0,0
incremental,F,3.1190,8,191,2190,21724,0,0,0,0,0,42288,43490,272,0.1906,0.9012,0.0000,0,0,0,0,0,0,0,0
# incremental total 4.9270 s for 8 polygons (0.2270 s shared setup)
```

## Reproduction Command

```sh
/usr/bin/python3 tooling/tools/profile_runner.py build-solver/choi_benchmark workload-input/general_manifest.json profile-output --overwrite --workload-name general-smoke --solver-rev 3aed5238628063a8dfb73d2dc490761b0ec39c7a --ray-rev 6f3314ac3fcd55e7d12f404c9c0df62382c9e034 --build 'Release (-O3), g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1' --runner-image 'ubuntu24 (20261122.23.1)' --modes full 1 4 --repeats 3 --timeout 120 --progress line --heartbeat 15 --assembly-binary build-solver/experiment_assembly --check-exit-code 0 --check-results-csv profile-output/check-results-smoke.csv
```
