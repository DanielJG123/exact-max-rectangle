# Manually Triggered Profiling Workflow (Issue #10)

The `.github/workflows/profile.yml` workflow collects repeatable solver timings,
`LargestStats` stage breakdowns, per-type timings, F-pruning counters, scaling
exponents, and assembly operation counters via manual `workflow_dispatch`.
On releases, the public `general-smoke` baseline also runs automatically:
`.github/workflows/release.yml` invokes `profile.yml` via `workflow_call`
(`profile-release-smoke`) after `publish-github-release` succeeds (since GitHub
does not fire `release.published` for releases published with `github.token`),
and maintainer-published UI releases trigger `release: [published]` directly.
Larger stress/scaling workloads and dissertation runs stay strictly manual.
It stays separate from PR and push CI.

The hosted profiling and hot-spot workflows use Ubuntu 26.04, whose packaged
FLINT provides the polynomial operations used by the current solver. To
compare with an archived Ubuntu 24.04 run, profile both solver revisions on
the same runner configuration.

## Launching from GitHub Actions

Open **Actions → Profile → Run workflow** (or use `gh workflow run profile.yml`):

| Input | Default | Purpose |
| --- | --- | --- |
| `solver_ref` | `""` (branch head) | Git ref/SHA of `exact-max-rectangle` to build and profile |
| `workload` | `general-smoke` | `general-smoke` (11 cases), `general-stress` (89 cases), `general-all` (100 cases), `scaling-smoke`, `scaling-full`, `scaling-notched` (84 convex polygons with k = 0–8 notches at n = 16, 24, 32; #156), `scaling-translated` (36 notched polygons translated exactly by 0, 10³, 10⁶, 10⁷; #156), `realistic` (the full `#11` corpus committed in `tests/corpus/realistic/`, any `corpus_tier`, with ProjectMIR reference areas; #132), `realistic-new-only` (explicit standalone `#11` `--new-only` subset, 0 ProjectMIR references), or `dissertation-preassembled` (validated preassembled `#11` profile with `projectmir_reference.jsonl`) |
| `modes` | `full 1 4` | Interleaved solver modes (`full` = per-type `largest_rectangles_by_type`; integers = pruned `largest()` thread counts) |
| `repeats` | `3` | Interleaved repeats per `(case, mode)` for median, min, max, and spread |
| `timeout_seconds` | `120` | Per-invocation timeout (use `300`+ for stress runs) |
| `run_checks` | `true` | Run exact verification (`general_corpus.py check` for general workloads, or `profile_runner.py --check-only` with `choi_benchmark --check` + ProjectMIR area checks for realistic/dissertation workloads). A single check timeout never skips independent timing; check failure status is retained in `report.md` and fails the job after artifacts upload |
| `include_assembly_counters` | `true` | Also run `experiment_assembly` for steady operation counts |
| `corpus_ref` | `""` | Git ref for `realistic-new-only` (e.g. `#11` source ref) or a cleared `dissertation-preassembled` profile. Note: every branch of a public repository is public; never place private dissertation inputs on a branch of a public repository |
| `corpus_tier` | `smoke` | `smoke`, `core`, `stress`, or `all` (validated against expected size and ProjectMIR coverage for `realistic` and `dissertation-preassembled`) |
| `confirm_corpus_cleared` | `false` | Privacy guard: must be `true` to run `dissertation-preassembled` on a public repository |

### Example CLI dispatches

```sh
# Quick smoke run (default: public general-purpose smoke tier, full/1t/4t, 3 repeats)
gh workflow run profile.yml

# Public general-purpose stress tier (1t vs 4t, 300s per-case timeout)
gh workflow run profile.yml -f workload=general-stress -f modes="1 4" -f repeats=3 -f timeout_seconds=300

# Scaling workload (star / spiky / mild across n = 8..32 + assembly counters)
gh workflow run profile.yml -f workload=scaling-full -f modes="full 1 4" -f repeats=3 -f timeout_seconds=300

# Profile a specific historical solver commit
gh workflow run profile.yml -f solver_ref=<commit-sha> -f workload=general-smoke
```

## Live Progress Bar

Long profiling runs stream real-time progress in three ways:

1. **Numbered workflow steps (`1/6` – `6/6`)** in the Actions UI.
2. **Flushed progress bar lines** in step `5/6` after every `(case, mode, repeat)` invocation, showing percentage, completed/total count, elapsed time, ETA, outcome counters (`ok`, `rej`, `to`, `err`), per-invocation duration, and F-pruning ratio:
   ```text
   [████████████░░░░░░░░░░░░]  50.0% (12/24) | elapsed 00m42s | ETA 00m42s | ok=12 rej=0 to=0 err=0 | smoke-l-ties [mode=4 rep=2/3] -> solved 0.031s (type=F, area=10, F=18/42 57% pruned)
   ```
   While any slow single invocation is in flight, a **heartbeat line** is emitted every 15 seconds (`running <case> [mode=1 rep=1/3] 45s/300s...`) so the log never looks stalled.
3. **Live `progress.json` and final `report.md`** written after every case and published to the GitHub Actions Job Summary (`$GITHUB_STEP_SUMMARY`) and workflow artifacts (`if: always()`), preserving partial results even if a job times out or fails.

## Uploaded Artifacts

Each run uploads `profile-<workload>-<short_sha>-run<run_id>` containing:

- `environment.txt`, `input_sha256.txt`, `run.json`: fixed runner image (`ubuntu-26.04`), CPU model, logical core count, compiler/FLINT/GMP/MPFR versions, solver & ray-shooting SHAs, binary & input SHA-256 hashes, and exact commands.
- `repeats.jsonl`: raw per-invocation records (wall time, solver time, `LargestStats` stages, F counters, per-type times, area, corners, diagnostics).
- `summary.csv`: per-case, per-mode median, min, max, spread, stage medians, F pruning percentage, and speedup vs 1 thread.
- `per_type_summary.csv`: per-case median times across `setup`, `A`, `B1`, `B2`, `B3`, `C`, `D`, `E`, `F`, `total` (when `full` mode is selected).
- `cohort_summary.csv`: grouped latency and speedup per cohort/family (separating office-style cases from non-office/stress cases and general-purpose families).
- `scaling_summary.csv`: per-family size medians and fitted power-law exponent `alpha` (`t ~ n^alpha`) when multiple sizes are present.
- `assembly_counters.txt`: `experiment_assembly` operation counters (when enabled).
- `projectmir_comparison.csv`: solver vs recorded ProjectMIR exact areas (`rel_tol = 1e-12`) whenever `projectmir_reference.jsonl` is present alongside `corpus.json`.
- `check-results-<tier>.csv` & `check_status.txt`: exact verification output (`general_corpus.py check` or `profile_runner.py --check-only`). If any check case times out or fails, independent timing still runs for all cases, and the failure status is retained in `report.md` and enforced at the end of the job.
- `report.md`, `progress.json`, `profile.log`: human-readable summary and full console log.

## Local & Private Reproduction

Every branch of a public repository is public. Keep any private corpus out of public
repository branches and run the exact same runner locally or in a separate private
repository. The #11 realistic corpus is synthetic and public (`tests/corpus/realistic/`, #132) (with an interactive in-place terminal progress bar on TTYs):

```sh
# 1. Build Release benchmark targets (no CHOI_FAST_TESTS)
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCHOI_BUILD_TESTS=ON
cmake --build build --target choi_benchmark experiment_assembly -j 1

# 2. Assemble the public general-purpose smoke tier
python3 tools/general_corpus.py rings --tier smoke --output build/general-smoke

# 3. Run exact checks, then interleaved profiling with live progress bar
python3 tools/general_corpus.py check build/choi_benchmark build/general-smoke --tier smoke
python3 tools/profile_runner.py \
  build/choi_benchmark \
  build/general-smoke/general_manifest.json \
  build/profile-general-smoke \
  --workload-name general-smoke \
  --solver-rev "$(git rev-parse HEAD)" \
  --ray-rev "$(grep -oE 'GIT_TAG[[:space:]]+[0-9a-f]{40}' CMakeLists.txt | awk '{print $2}')" \
  --build "Release local" \
  --modes full 1 4 \
  --repeats 3 \
  --timeout 120 \
  --assembly-binary build/experiment_assembly
```

For the **realistic corpus** (#11, public since #132), select a profile with `tools/realistic_corpus.py --committed --profile <smoke|core|all> --output <dir>` and pass `<dir>/corpus.json` to `tools/profile_runner.py` above (add `--tier stress` on the `all` profile for the stress tier). `--projectmir <path>` needs a ProjectMIR checkout containing the manifest's revision, which is no longer in ProjectMIR's public history.

For **hot-spot profiler captures** on the slowest case from `summary.csv`:

```sh
# Linux (perf)
perf record -g -- build/choi_benchmark slow_case.txt 1 1
perf report --stdio --sort=dso,symbol | head -n 40
```
