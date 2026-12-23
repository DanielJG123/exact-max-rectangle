# Contributing, Testing, Benchmarking, and Releasing

This guide covers building the full test suite, running continuous integration locally,
reproducing solver cross-checks and benchmarks, and cutting versioned releases. For
installation and everyday usage, see [`README.md`](README.md).

## Building and running the tests

See [Option 2: Building and installing from source](README.md#option-2-building-and-installing-from-source)
for system prerequisites on Linux, macOS (Homebrew `$(brew --prefix)`), and Windows
(MSYS2 MINGW64, `C:/msys64/mingw64`).

To configure and build the full CTest suite from a source checkout:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="${DEP_PREFIX:-}"
cmake --build build -j1
```

Build notes:
- Each test is one large, template-heavy translation unit (~3 GB of RAM to compile), so
  choose `-j` according to available memory (`-j1` when RAM is tight).
- `-DCHOI_FAST_TESTS=ON` compiles the test suite at `-O1` (about a third faster to build
  and at most a few percent slower to run); experiments and benchmarks keep the build
  type's optimization flags.
- `PRS_SOURCE_DIR` (default `../pedestrian-ray-shooting`) is used automatically when it
  points to a local checkout; otherwise CMake fetches the pinned `v0.2.1` sources from
  GitHub (tests use fixtures from those sources).

Run the test suite:

```sh
ctest --test-dir build --output-on-failure --no-tests=error -j 12
```

Use `ctest --test-dir build -N` to list the tests registered for your build.
Several of the heaviest programs register one entry per polygon so `-j` spreads
those cases across cores. Running a test takes under 200 MB of memory,
so use roughly as many jobs as the machine has threads. On an Intel Core i7-1280P laptop
the full suite takes about 3.3 minutes with `-j 12` (versus ~12 minutes serially). Run
`ctest --test-dir build -L quick` for the quick tier (a few seconds per test) while
editing.

Individual test binaries can also be run directly with larger inputs (the first argument is
usually the polygon count):

```sh
build/test_type_b1 30          # B1 on 30 polygons
build/test_type_f 8 5          # type F on polygon 5 only (ctest runs "7 3")
build/test_maintained_staircase
```

Each test prints its counts and ends with `<name>: N checks, M failures`, returning a
nonzero exit code on any failure.

Experiments, benchmarks, and reference tools outside the default suite (`experiment_largest`,
`experiment_largest_f`, `experiment_assembly`, `choi_benchmark`, `test_cde_vs_reference`,
and others) are built on demand:

```sh
cmake --build build --target experiments
```

## Continuous integration

`.github/workflows/ci.yml` runs on every pull request update and on pushes to `main` on
Ubuntu runners. The macOS test job runs only when the workflow is started by hand
(Actions > CI > Run workflow); the release workflow still builds and tests on macOS.
Branch protection requires the `Full CTest suite` check on pull
requests to `main`, which executes all registered CTest cases (including slower reference
checks), validates archived profiling runs (`tools/profile_archive.py check`), and tests
the relocated CMake package.

- To rerun the full suite, use **Re-run all jobs** on the workflow run, or **Actions → CI
  → Run workflow** to start a fresh run on a selected ref.
- The **Record tested revision** step logs the checkout SHA (the test merge commit on pull
  requests) and the PR head SHA.
- Each runner uploads available CTest logs as a `ctest-logs-<runner>` artifact.

## Releasing

`.github/workflows/release.yml` automates versioned C++ and Python releases:

1. Update the version in `CMakeLists.txt` (`project(choi_exact VERSION X.Y.Z ...)`),
   `pyproject.toml`, and `CITATION.cff`.
2. Push a matching tag `vX.Y.Z` (or `vX.Y.Z-rc.1` for a prerelease), or run a dry-run via
   **Actions → Release → Run workflow** without creating a release.
3. The workflow verifies version parity across `CMakeLists.txt`, `pyproject.toml`, and
   `CITATION.cff`, runs the full CTest suite, builds and verifies the relocatable
   `exact-max-rectangle-X.Y.Z.tar.gz` CMake package against standalone consumers on Ubuntu,
   macOS, and Windows (MSYS2 UCRT64), builds and tests the Python sdist and multi-platform
   wheels (`cibuildwheel`), generates `SHA256SUMS.txt`, and publishes a GitHub Release with
   install notes and checksums.
4. When the `pypi` GitHub environment is configured and the repository variable
   `PUBLISH_PYPI` is set to `true`, the workflow publishes the Python sdist and wheels to
   PyPI via OIDC Trusted Publishing.
5. After publishing, the workflow invokes `.github/workflows/profile.yml` (`general-smoke`)
   and attaches the resulting `profile-general-smoke-<version>.tar.gz` bundle and its
   `.sha256` checksum to the release.

## Comparing with independent references

### ProjectMIR

Results were cross-checked against
[`ProjectMIR`](https://github.com/DanielJG123/ProjectMIR), an earlier exact solver for the
same problem by the same author built on different methods. Its runs recorded the largest
rectangle (area as a double, and its type) for each polygon of a test corpus.
`tools/compare_projectmir_results.py` compares those records with `experiment_largest`,
given the corpus file (`corpus.json`) and recorded runs (`combined.jsonl`), after
`cmake --build build --target experiment_largest`:

```sh
python tools/compare_projectmir_results.py rings corpus.json > rings.txt
build/experiment_largest rings.txt > ours.txt
python tools/compare_projectmir_results.py compare ours.txt corpus.json combined.jsonl
```

Cases with collinear vertex triples are skipped by the comparison script. The largest area
over all types must agree with the recorded area to `1e-12` relative; where ProjectMIR's
optimum is of type F, our type F area must also agree. The reported type may differ at a
breaking configuration that satisfies several types at once.

Current result: of 27 cases, 2 have collinear vertices and 2 have no recorded result; all
23 comparable cases agree, including all five type F optima.

### A numerical reference for convex polygons

Because `ProjectMIR` follows the same paper, it cannot catch a shared misreading of the
text. `tools/convex_reference.py` does not use the paper at all: at a fixed angle, the
largest rectangle in a convex polygon solves a concave program (maximize `log width + log
height` with every corner inside every edge's half-plane), solved with SciPy at 720 angles
over a quarter turn and refined around the best one. The search uses floating-point
feasibility tolerances and samples orientations; if a reference area exceeds the solver's
beyond the comparison tolerance, verify a feasible rectangle independently before
concluding that the solver missed one.

The 300 seeded convex integer polygons and their reference areas are committed in
[`tests/corpus/convex_reference/`](tests/corpus/convex_reference/README.md):

```sh
cmake --build build --target choi_benchmark
build/choi_benchmark tests/corpus/convex_reference/rings.txt 1 1 > convex_solver.csv
python tools/convex_reference.py compare tests/corpus/convex_reference/reference.csv convex_solver.csv
```

`python tools/convex_reference.py generate` rebuilds `rings.txt` byte for byte, and
`python tools/convex_reference.py reference rings.txt reference.csv` recomputes the
reference (NumPy and SciPy).

## Benchmarking and profiling

`choi_benchmark` times the library's entry points per type on a rings file, and
`tools/benchmark.py` generates polygons, runs it, and summarises results (see its
docstring). Build it first with `cmake --build build --target choi_benchmark`:

```sh
python tools/benchmark.py rings --family star --sizes 8 16 32 --seeds 3 > rings.txt
python tools/benchmark.py run build/choi_benchmark rings.txt --repeats 3 > results.csv
python tools/benchmark.py summary results.csv          # median seconds per family and n
python tools/benchmark.py run build/choi_benchmark rings.txt --threads 4 > pruned.csv   # largest() only
python tools/benchmark.py rings --corpus corpus.json > corpus_rings.txt
python tools/benchmark.py run build/choi_benchmark corpus_rings.txt > corpus.csv
python tools/benchmark.py projectmir corpus.csv combined.jsonl
```

The CSV has one row per polygon and part: each type (time and largest rectangle with
corners), `setup` (ray shooters, event maps, mirror image), and `total`. Random families
are `star`, `spiky` (deep notches), and `mild` (nearly convex). The `projectmir` step joins
totals with ProjectMIR's recorded exact runs. Run on an otherwise quiet machine with
`--repeats` before comparing timings across sessions (`spec/03` 3.17).

### Pull-request performance checks

`.github/workflows/pr-performance.yml` builds `choi_benchmark` for a PR's base and head on
one Ubuntu runner (each with its own CMake and pinned ray-shooting version) and runs both
on `tests/bench/pr_rings.txt`: ten small fixtures (random stars, office-style outlines, and
skewed convex shapes covering types B1, B2, C, E, and F). It runs the full per-type solver
and pruned `largest()` on one thread, three times each, interleaved. The job summary shows
median seconds per fixture (base vs. head) and per type for the full solver, with raw CSVs
uploaded as the `pr-performance` artifact.

- **Answers first:** if any fixture's area or type differs between base and head or between
  runs, the summary flags that first.
- **Informational:** the job reports and does not block merges; expect a few percent of
  run-to-run runner noise.
- **Any two revisions on chosen cases:** run **Actions → PR performance → Run workflow** with
  `base_ref`, `head_ref`, `cases` (space-separated `g2-*` stress-tier or realistic corpus IDs),
  `modes` (`full`, `pruned` or both) and `repeats`. This times changes for large polygons on
  one runner, where perf-hotspots jobs may land on different CPUs. The fixtures are assembled by
  `tools/select_cases.py` from the workflow's own revision.
- **Local reproduction:** build both revisions' `choi_benchmark`, run
  `choi_benchmark tests/bench/pr_rings.txt 1` (full) and `... 1 1` (pruned, 1 thread) into
  `results/<base|head>-<full|pruned>-<k>.csv`, write `results/environment.txt` with
  `base <sha>` and `head <sha>` lines, and run
  `python tools/compare_pr_benchmark.py results`.

### Profiling workflow

For repeatable corpus timings, stage breakdowns, F-pruning counters, thread scaling, and
size-scaling exponents, run **Actions → Profile → Run workflow**
(`.github/workflows/profile.yml`, separate from PR and push CI). Automated tag releases in
`.github/workflows/release.yml` also invoke its public `general-smoke` baseline via
`workflow_call` after publishing a GitHub Release. It streams a live progress bar with ETA
and heartbeats, publishes a Markdown summary, and uploads raw repeats and CSVs as
artifacts. See [`docs/profiling-workflow.md`](docs/profiling-workflow.md) for inputs, local
reproduction via `tools/profile_runner.py`, and the realistic corpus
([`tests/corpus/realistic/`](tests/corpus/realistic/README.md)), and
[`spec/09_speed_profile.md`](spec/09_speed_profile.md) for archived benchmark results.
