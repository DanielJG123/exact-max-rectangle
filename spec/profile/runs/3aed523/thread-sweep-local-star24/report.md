# Profiling Report: `thread-sweep-local-star24`

**Progress:** `[████████████████████████████] 100.0%` (15/15 invocations in 03m04s)  
**Outcomes:** solved `15` · scope rejections `0` · timeouts `0` · errors `0`

## Environment & Provenance

| Field | Value |
| --- | --- |
| Solver SHA | `3aed5238628063a8dfb73d2dc490761b0ec39c7a` |
| Ray-shooting SHA | `6f3314ac` |
| Build | Release local, Windows 11 i7-1280P, MSYS2 MinGW-w64 g++ 16.2.0 (-O3), GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0 |
| Runner image | `local` |
| Machine / CPU | `Windows-11-10.0.26200-SP0` / `Intel64 Family 6 Model 154 Stepping 3, GenuineIntel` |
| Logical CPUs | `20` |
| Modes (interleaved) | `1, 2, 4, 8, 12` × `3` repeats (timeout `180.0s`) |
| Corpus profile / size | `all` (1 cases, 1 in general-position scope, 0 with ProjectMIR reference areas) |
| ProjectMIR revision | `none` |
| Input SHA-256 | `f34d8e505838cc5d86080b59b0218b4c9fd85d692b353912f97e38e28ed19add` |
| Binary SHA-256 | `bb22c38e4cbcb3d36da026c24afb346723c3b168ba7b812abccc76c3f00d5ba9` |

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rings | `1` | 1 | 1 | 0 | 0 | 0 | 24.3720 | 24.3720 | 24.3720 | 76.03 | 1.000 |
| rings | `2` | 1 | 1 | 0 | 0 | 0 | 13.8862 | 13.8862 | 13.8862 | 76.03 | 1.755 |
| rings | `4` | 1 | 1 | 0 | 0 | 0 | 9.2628 | 9.2628 | 9.2628 | 76.03 | 2.631 |
| rings | `8` | 1 | 1 | 0 | 0 | 0 | 7.3240 | 7.3240 | 7.3240 | 76.03 | 3.328 |
| rings | `12` | 1 | 1 | 0 | 0 | 0 | 6.7511 | 6.7511 | 6.7511 | 76.03 | 3.610 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 1 | 24.3720 | 3.5180 | 17.4155 | 0.3129 | 2.9393 | 1258 | 3991 | 76.0% |
| `2` | 1 | 13.8862 | 1.9582 | 10.1516 | 0.3702 | 1.6637 | 1258 | 3991 | 76.0% |
| `4` | 1 | 9.2628 | 1.1914 | 6.8768 | 0.3921 | 1.0514 | 1258 | 3991 | 76.0% |
| `8` | 1 | 7.3240 | 1.2727 | 5.2339 | 0.7034 | 0.7580 | 1258 | 3991 | 76.0% |
| `12` | 1 | 6.7511 | 0.9902 | 5.1010 | 0.9788 | 0.6373 | 1258 | 3991 | 76.0% |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `` | rings | 24 | 24.371952 | 23.621607 | 24.478882 | 0.857275 | `B2` | `0.539386403346338` |

## Reproduction Command

```sh
python3 tools/profile_runner.py build/choi_benchmark.exe build/star24.txt spec/profile/runs/3aed523/thread-sweep-local-star24 --workload-name thread-sweep-local-star24 --solver-rev 3aed5238628063a8dfb73d2dc490761b0ec39c7a --ray-rev 6f3314ac --build 'Release local, Windows 11 i7-1280P, MSYS2 MinGW-w64 g++ 16.2.0 (-O3), GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0' --modes 1 2 4 8 12 --repeats 3 --timeout 180 --progress line --overwrite
```
