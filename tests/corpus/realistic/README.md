# Realistic rectangle corpus

This corpus supports the ProjectMIR dissertation’s office-fitout use case and
[exact-max-rectangle issue #11](https://github.com/DanielJG123/exact-max-rectangle/issues/11).
The unit of input is a simple host-region boundary for fitting a rectangular
space. The office cases use the features described in the dissertation’s
practitioner response Q4. These include orthogonal sides, L-shapes, tapers,
setbacks, rebates and re-entrant corners. Several fixtures sit around the
practitioner’s roughly 20-vertex size. Q5 motivates measuring latency per
region. The corpus uses synthetic polygons and mathematical controls.

## Coverage

The manifest imports all 27 main dissertation rings and 14 supplementary
cases from a pinned ProjectMIR revision. The supplementary selection includes
an ellipse control, orthogonal cases up to 20 vertices, oblique convex cases
and concave examples. The 18 new fixtures are stored as explicit coordinates.
They extend the office cases with narrow connections, stepped wings and
larger facades. They also cover parcel-style outlines, a slender roadside
strip, a chamfered CAD outline, a large drawing offset, coordinate-scale
variants and synthetic digitised contours.

| Profile | Cases | Vertex range | In general position | In-scope cases with a recorded ProjectMIR area |
| --- | ---: | ---: | ---: | ---: |
| `smoke` | 12 | 4–20 | 10 | 5 |
| `core` | 55 | 3–28 | 49 | 34 |
| `all` | 59 | 3–60 | 53 | 34 |
| `all --new-only` | 18 | 6–60 | 16 | 0 |

The full corpus has 35 office cases, 15 non-office cases and 9 controls.
The stress tier adds one 36-vertex office layout and the 32-, 48- and
60-vertex contours. Paired variants share geometry. Treat them as linked
observations. The as-drawn office rings and their near-orthogonal variants
have separate IDs, with the offsets documented in the manifest. Imported
coordinates and vertex order are preserved, including collinear triples.

## Assemble and run

From this repository, using Python 3.8 or later and a ProjectMIR Git checkout
containing the revision recorded in the manifest:

```sh
python tools/realistic_corpus.py --projectmir ../ProjectMIR --profile smoke --output build/realistic
```

Use the full path to ProjectMIR if the checkout is elsewhere. Choose `core`
for the main workload or `all` to include the stress cases.
Use `--case <id>` repeatedly for specific cases. Use `--new-only` in place of
`--projectmir` to assemble the new fixtures from this repository alone. The
assembler reads ProjectMIR’s committed input and result files and records
their SHA-256 hashes. It validates simplicity and checks collinearity with
integer predicates on the exact values of the binary64 inputs.

The output includes `corpus.json`, the complete `rings.txt`, the general-
position subset `rings_in_scope.txt`, `projectmir_reference.jsonl`, and a
per-case `inventory.csv` with scope, shape size and reference availability.
The reference export uses recorded solved runs of ProjectMIR’s exact method.
The source status is retained for imported inputs, including timeouts.

With a configured Release build, use these commands in a POSIX shell such as
MSYS2 Bash. Use the default mode for `experiment_largest` so it emits the
per-type values needed by the comparison script.

```sh
cmake --build build --target test_largest experiment_largest choi_benchmark -j1
build/test_largest build/realistic/rings.txt
build/experiment_largest build/realistic/rings_in_scope.txt > build/realistic/ours.txt
python tools/compare_projectmir_results.py compare build/realistic/ours.txt \
    build/realistic/corpus.json build/realistic/projectmir_reference.jsonl
```

`test_largest` checks the returned corners and containment approximately and
compares the public solvers exactly. The ProjectMIR comparison checks the
recorded area where available. Together these give geometric and independent
solver evidence with different limits. Keep the scope rejections in the run
record to show how unmodified office inputs are handled.

For per-region latency, run sequentially on an idle machine and record the
solver and ray-shooting revisions, compiler, machine and repeat count. These
commands report type, area, corners and the minimum solver time of three
repeats. Use `rings.txt` to include rejection diagnostics, or
`rings_in_scope.txt` for the accepted input workload.

```sh
python tools/benchmark.py run build/choi_benchmark build/realistic/rings.txt --threads 1 --repeats 3 > build/realistic/threads-1.csv
python tools/benchmark.py run build/choi_benchmark build/realistic/rings.txt --threads 4 --repeats 3 > build/realistic/threads-4.csv
```

## Input preflight

All 59 exported rings passed `prs::SimplePolygon` construction at rectangle
commit `f3a9852` with ray shooting `fd86323`. The current solver’s
`require_general_position` accepted 53 and raised `GeneralPositionError`
on the other six, matching the assembler. This is input validation. Solver
agreement and timings are separate measurements.
