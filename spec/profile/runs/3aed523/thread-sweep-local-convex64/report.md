# Profiling Report: `thread-sweep-local-convex64`

**Progress:** `[████████████████████████████] 100.0%` (15/15 invocations in 05m15s)  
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
| Input SHA-256 | `2448ad727f75c2978d3f223e6b52a62ab8d8a32ee7b1db429e11dcba38c5df28` |
| Binary SHA-256 | `bb22c38e4cbcb3d36da026c24afb346723c3b168ba7b812abccc76c3f00d5ba9` |

## Cohort / Family Summary

| Cohort | Mode | Cases | Solved | Rej | Timeout | Error | Sum Median (s) | Median Case (s) | Max Case (s) | Mean F Pruned (%) | Median Speedup vs 1t |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| convex | `1` | 1 | 1 | 0 | 0 | 0 | 26.7883 | 26.7883 | 26.7883 | 92.63 | 1.000 |
| convex | `2` | 1 | 1 | 0 | 0 | 0 | 21.9036 | 21.9036 | 21.9036 | 92.63 | 1.223 |
| convex | `4` | 1 | 1 | 0 | 0 | 0 | 19.7691 | 19.7691 | 19.7691 | 92.63 | 1.355 |
| convex | `8` | 1 | 1 | 0 | 0 | 0 | 18.8577 | 18.8577 | 18.8577 | 92.63 | 1.421 |
| convex | `12` | 1 | 1 | 0 | 0 | 0 | 17.4886 | 17.4886 | 17.4886 | 92.63 | 1.532 |

## Stage Breakdown (`largest()`)

| Mode | Solved Cases | Total Wall Median (s) | Setup (s) | A–E (s) | F Generate (s) | F Evaluate (s) | F Evaluated | F Pruned | Pruned (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | 1 | 26.7883 | 0.4227 | 0.0002 | 13.4273 | 12.8350 | 3660 | 45969 | 92.6% |
| `2` | 1 | 21.9036 | 0.2216 | 13.6233 | 13.6207 | 8.2083 | 3660 | 45969 | 92.6% |
| `4` | 1 | 19.7691 | 0.1796 | 14.5648 | 14.5623 | 5.5898 | 3660 | 45969 | 92.6% |
| `8` | 1 | 18.8577 | 0.1766 | 14.4642 | 14.4615 | 4.2075 | 3660 | 45969 | 92.6% |
| `12` | 1 | 17.4886 | 0.1968 | 13.4163 | 13.4137 | 3.8502 | 3660 | 45969 | 92.6% |

## Slowest Cases (mode `1`)

| Case | Cohort | `n` | Median (s) | Min (s) | Max (s) | Spread (s) | Type | Area |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| `g2-convex-n64-s0` | convex | 64 | 26.788297 | 25.923977 | 27.310270 | 1.386293 | `F` | `1.99788796139366` |

## Reproduction Command

```sh
python3 tools/profile_runner.py build/choi_benchmark.exe build/general-stress/general_manifest.json spec/profile/runs/3aed523/thread-sweep-local-convex64 --workload-name thread-sweep-local-convex64 --solver-rev 3aed5238628063a8dfb73d2dc490761b0ec39c7a --ray-rev 6f3314ac --build 'Release local, Windows 11 i7-1280P, MSYS2 MinGW-w64 g++ 16.2.0 (-O3), GMP 6.3.0, MPFR 4.2.2, FLINT 3.6.0' --modes 1 2 4 8 12 --repeats 3 --timeout 180 --case g2-convex-n64-s0 --progress line --overwrite
```
