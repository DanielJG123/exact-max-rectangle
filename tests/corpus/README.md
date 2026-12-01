# General-purpose rectangle corpus

This corpus supports [exact-max-rectangle issue #86](https://github.com/DanielJG123/exact-max-rectangle/issues/86):
a standalone, reproducible public workload for the exact maximum-area rectangle solver,
independent of the ProjectMIR dissertation corpus of issue #11 (which stays in
`tests/corpus/realistic_manifest.json` on the `corpus-issue-11` branch and is reported
separately). Everything here is assembled and verified from this repository alone.

## Coverage

The manifest has 100 cases: 9 explicit fixtures (6 with an analytic oracle, including a
non-consecutive collinear polygon), 2 labelled rejection cases (`reject-g1-bowtie` and
`reject-g1-straight`), and 89 seeded generated cases. `tools/general_corpus.py rings --tier all`
regenerates them deterministically and validates every accepted case exactly (simplicity and
no consecutive 180-degree straight-angle vertices, on the exact dyadic values of the
binary64 inputs).

| Profile | Cases | Families |
| --- | ---: | --- |
| `smoke` | 11 | axis-aligned fixtures, oblique, narrow passage, coordinate scale, near-collinearity, non-consecutive collinearity, tied optima, and the 2 rejection cases |
| `stress` | 89 | convex, star/spiky/mild (n = 16..128), rectilinear staircases, near-rectilinear jitter, near-collinear parabolas, 3-4-5 similarities, coordinate scales 1e-6/1e6 |

Analytic oracles are recorded where the answer is provable: the 4x3 rectangle (area 12),
the L-shaped floor plan (area 10, tied wings), the notched square (area 12, tied strips),
the exact integer 3-4-5 similarity `(3x - 4y, 4x + 3y)` of the L (area 250, tied wings),
and the `1e-9` / `1e9` scale variants. Every accepted case is verified inside
`choi_benchmark --check` for exact algebraic full/pruned agreement across the full tied
set, exact rational oracles, and exact rectangle geometry, area reconciliation and polygon
containment (`exact_valid`) on every returned optimum. Python additionally validates every
returned optimum's positive area consistency, scale- and translation-invariant display
containment (`verified`, `ambiguous`, or `outside`), and rejection diagnostics. The
rejection cases (`reject-*`) are labelled with their expected diagnostics in the manifest
and kept out of the rings file; the checker confirms each one produces its expected
diagnostic.

## Assemble

Using Python 3.8 or later, from the repository root:

```sh
python tools/general_corpus.py rings --tier all --output build/general-corpus
```

Choose `smoke` for the quick tier or `stress` for the generated families. The command
writes `general_rings.txt` (POLYGON/RING lines for `tests/choi_benchmark` and
`tools/benchmark.py`), `general_manifest.json` (per-case provenance, seeds, properties,
expected diagnostics and exact rational oracles) and `inventory.csv`. Assembly fails if any
accepted fixture fails exact validation or is out of scope, or if a rejection case omits
its expected diagnostic. A generated draw with a collinear triple is regenerated
deterministically until it is in scope.

## Run and check

With a configured Release build of the repository (`tests/choi_benchmark` is not part of
the default build; build it with `cmake --build build --target choi_benchmark`):

```sh
python tools/general_corpus.py check build/choi_benchmark build/general-corpus --tier smoke
python tools/general_corpus.py check build/choi_benchmark build/general-corpus --tier stress --timeout 300
```

The checker runs `choi_benchmark --check` once per case with a per-case timeout, flushes
each case's outcome immediately to its tier file (`build/general-corpus/results-smoke.csv`
and `build/general-corpus/results-stress.csv`; override with `--results`) so malformed
rows or late failures never discard earlier results, and exits nonzero if no cases match
the requested tier or if any case has an unexpected outcome.

For the profiling tables of issue #10, feed the rings file to the existing benchmark
runner and write its output to a separate path so the tier check CSVs stay intact:

```sh
python tools/benchmark.py run build/choi_benchmark build/general-corpus/general_rings.txt --repeats 3 > build/general-corpus/benchmark.csv
python tools/benchmark.py summary build/general-corpus/benchmark.csv
```

Report the general-purpose results alongside, but separately from, the office/dissertation
corpus of issue #11.
