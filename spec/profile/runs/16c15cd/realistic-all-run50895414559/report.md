# Profiling Report: `realistic-all`

**Progress:** `[████████████████████████████] 100.0%` (531/531 invocations in 33m49s)  
**Outcomes:** solved `531` · scope rejections `0` · timeouts `0` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `16c15cd443dddd88709f01bde5c683a022c0e1bf` |
| Ray-shooting SHA | `8c4e5962b5a4efffa617d3fba3e7f15522e2a6d9` |
| Build | Release (-O3), g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, libflint-dev=3.4.0-1 libgmp-dev=2:6.3.0+dfsg-5ubuntu2 libmpfr-dev=4.2.2-3 |
| Runner image | `ubuntu26 (20261214.36.1)` |
| Machine / CPU | `Linux-7.0.0-1024-azure-x86_64-with-glibc2.43` / `unknown` |
| Logical CPUs | `4` |
| Modes (interleaved) | `full, 1, 4` × `3` repeats (timeout `300.0s`) |
| Corpus profile / size | `all` (59 cases, 59 in scope under the `current` input policy, 38 with ProjectMIR reference areas) |
| ProjectMIR revision | `17e41a64b56bb6778bcc1dd00d76435f94dd42e8` |
| Input SHA-256 | `e217e8cc341db6fc94c4da17f9780a725fb2aca5c73c16a0591e061aee6864e0` |
| Binary SHA-256 | `f1f04da2309fd7b0b484a53d702315a2047c33c09dab46dfc41fae43e3762231` |

> [!NOTE]
> **Exact verification (`--check`):** PASSED (`59` checked cases, 0 unexpected outcomes).

## ProjectMIR Reference Area Comparison

Compared `38` solved cases against recorded ProjectMIR exact areas (`rel_tol = 1e-12`): **38 matched**, **0 mismatched** (out of `38` reference cases in this corpus; full table in `projectmir_comparison.csv`).

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| control | `full` | 9 | 9 | 0 | 0 | 0 | 3.6758 | 0.2547 | 1.4891 |  |  |
| control | `1` | 9 | 9 | 0 | 0 | 0 | 1.3635 | 0.1184 | 0.3488 | 49.21 | 1.000 |
| control | `4` | 9 | 9 | 0 | 0 | 0 | 0.6396 | 0.0563 | 0.1380 | 49.21 | 1.714 |
| non_office | `full` | 15 | 15 | 0 | 0 | 0 | 223.5317 | 4.5820 | 91.9616 |  |  |
| non_office | `1` | 15 | 15 | 0 | 0 | 0 | 50.1596 | 1.2964 | 18.0869 | 79.49 | 1.000 |
| non_office | `4` | 15 | 15 | 0 | 0 | 0 | 21.1185 | 0.5275 | 7.8269 | 79.49 | 2.394 |
| office | `full` | 35 | 35 | 0 | 0 | 0 | 151.5988 | 0.9542 | 32.1570 |  |  |
| office | `1` | 35 | 35 | 0 | 0 | 0 | 54.3837 | 0.3028 | 12.0811 | 74.84 | 1.000 |
| office | `4` | 35 | 35 | 0 | 0 | 0 | 21.0786 | 0.1277 | 4.5794 | 74.84 | 2.233 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 59 | 105.9068 | 15.2666 | 56.7319 | 5.9892 | 27.4458 | 38914 | 284908 | 88.0% |
| `4` | 59 | 42.8367 | 6.3926 | 24.9841 | 9.0364 | 11.2613 | 38914 | 284908 | 88.0% |

## Per-Type Totals (`largest_rectangles_by_type`, full solver)

| Part | Sum of Case Medians (s) | Share of Total (%) |
| --- | ---: | ---: |
| `setup` | 18.3124 | 4.8% |
| `A` | 0.1067 | 0.0% |
| `B1` | 6.7702 | 1.8% |
| `B2` | 13.8612 | 3.7% |
| `B3` | 53.1971 | 14.0% |
| `C` | 23.2235 | 6.1% |
| `D` | 8.6907 | 2.3% |
| `E` | 18.4623 | 4.9% |
| `F` | 235.9893 | 62.3% |
| `total` | 378.8063 | 100.0% |

## Scaling with `n` (`t ~ n^alpha`)

| Family | Mode | Sizes | Fitted Exponent `alpha` |
| --- | --- | --- | ---: |
| control | `1` | 3, 4, 5, 6, 8 | 4.591 |
| control | `4` | 3, 4, 5, 6, 8 | 4.074 |
| control | `full` | 3, 4, 5, 6, 8 | 5.709 |
| non_office | `1` | 11, 12, 13, 14, 16, 20, 32, 48, 60 | 1.722 |
| non_office | `4` | 11, 12, 13, 14, 16, 20, 32, 48, 60 | 1.717 |
| non_office | `full` | 11, 12, 13, 14, 16, 20, 32, 48, 60 | 2.185 |
| office | `1` | 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 36 | 2.782 |
| office | `4` | 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 36 | 2.624 |
| office | `full` | 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 36 | 2.924 |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `R11-traced-outline60` | non_office | 60 | 18.086871 | 17.956721 | 18.152791 | 0.196070 | `F` | `649.475603071327` |
| `R11-office-long-facade36` | office | 36 | 12.081089 | 12.070118 | 12.150125 | 0.080007 | `C` | `588.927272911304` |
| `R11-traced-outline48` | non_office | 48 | 9.657172 | 9.614273 | 9.704653 | 0.090380 | `F` | `649.982764693744` |
| `R11-office-bays28-near` | office | 28 | 7.689759 | 7.674033 | 7.706577 | 0.032544 | `C` | `330.448933417629` |
| `R11-office-tapered24` | office | 24 | 4.969244 | 4.960566 | 4.979234 | 0.018668 | `C` | `312.096625562461` |
| `S8-star20-000` | non_office | 20 | 4.917030 | 4.908921 | 4.936111 | 0.027190 | `C` | `32.2411168391719` |
| `R11-office-offset-wings20` | office | 20 | 3.940167 | 3.935612 | 3.963711 | 0.028099 | `B1` | `298.539083437276` |
| `R11-office-bays28-as-drawn` | office | 28 | 3.924952 | 3.919554 | 3.929781 | 0.010227 | `C` | `330.72` |
| `S12-orthL20-000` | office | 20 | 3.863060 | 3.857641 | 3.866516 | 0.008875 | `B2` | `105` |
| `R11-traced-outline32` | non_office | 32 | 3.792759 | 3.784246 | 3.803426 | 0.019180 | `F` | `649.703653735953` |

## Assembly Operation Counters (`experiment_assembly`)

```text
mode,type,wall_s,rotations,events,generated,evaluations,low,right,pair,cut,fanout,root_calls,roots,maxima,root_s,sign_s,maxima_s,batches,peak_families,scanned,peak_scanned,pairs,peak_pairs,C_foot_edge_scans,C_other_scans
incremental,A,0.1373,0,0,3071,0,0,0,0,0,0,0,0,142,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,B1,7.8587,229,17510,343,4218,2085,2076,446,7,0,173,128,140,0.0012,0.0019,0.0090,0,0,0,0,0,0,0,0
incremental,B2,7.9203,229,17510,748,821,3403,3533,796,73,706,986,1950,352,0.0162,0.0027,0.0768,13719,3,0,0,0,0,0,0
incremental,B2 mirror,7.6350,229,17517,754,830,3306,3679,785,76,717,1072,2148,300,0.0509,0.0028,0.0672,13719,3,0,0,0,0,0,0
incremental,B3,31.2860,229,0,35502,52835,0,0,0,0,0,0,0,258,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,B3 mirror,27.7329,229,0,35502,54188,0,0,0,0,0,0,0,256,0.0000,0.0000,0.0000,0,0,0,0,0,0,0,0
incremental,C,13.6211,229,17510,5704,6714,3563,1469,14,1010,4949,10878,35263,611,1.4761,0.0462,1.0260,13719,19,937,10,0,0,492,0
incremental,C mirror,12.8759,229,17517,5997,7033,3645,1705,12,1036,5177,12131,39784,710,1.6484,0.0436,0.9867,13719,19,1066,10,0,0,544,0
incremental,D,10.0048,229,17510,3167,3856,1480,1602,0,689,2957,8867,24727,985,1.1823,0.0365,0.6081,13719,2,0,0,0,0,0,0
incremental,E,21.9116,229,17510,12154,15384,5482,5169,619,3230,11241,66952,179183,2720,6.4785,0.3365,1.4206,13719,18,7766,12,13941,36,0,0
incremental,F,261.8506,59,15700,323697,2673698,0,0,0,0,0,4383041,4948947,23770,32.3561,45.0766,0.0000,0,0,0,0,0,0,0,0
# incremental total 425.9774 s for 59 polygons (23.0580 s shared setup)
```

## Reproduction Command

```sh
/usr/bin/python3 tooling/tools/profile_runner.py build-solver/choi_benchmark workload-input/corpus.json profile-output --overwrite --workload-name realistic-all --scope-policy current --solver-rev 16c15cd443dddd88709f01bde5c683a022c0e1bf --ray-rev 8c4e5962b5a4efffa617d3fba3e7f15522e2a6d9 --build 'Release (-O3), g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0, libflint-dev=3.4.0-1 libgmp-dev=2:6.3.0+dfsg-5ubuntu2 libmpfr-dev=4.2.2-3' --runner-image 'ubuntu26 (20261214.36.1)' --modes full 1 4 --repeats 3 --timeout 300 --progress line --heartbeat 15 --expect-profile all --require-projectmir --assembly-binary build-solver/experiment_assembly --check-exit-code 0 --check-results-csv profile-output/check-results-realistic-all.csv
```
