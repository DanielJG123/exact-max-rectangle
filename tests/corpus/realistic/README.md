# Realistic rectangle corpus

This corpus supports the office-fitout use case of the ProjectMIR dissertation and
[issue #11](https://github.com/DanielJG123/exact-max-rectangle/issues/11). It is published
here by [issue #132](https://github.com/DanielJG123/exact-max-rectangle/issues/132).

The unit of input is a simple host-region boundary for fitting a rectangular space. The
office cases use the features described in the dissertation's practitioner response
(question 4):

- orthogonal sides;
- L-shapes;
- tapers;
- setbacks;
- rebates;
- re-entrant corners.

Several fixtures are around the practitioner's typical size of about 20 vertices.
Question 5 motivates measuring latency per region.

**Every polygon is synthetic.** The office regions were designed from that description.
The others are seeded generated polygons, ProjectMIR test fixtures, and synthetic parcel,
CAD-style and traced-style outlines. No input comes from a real site or client drawing.

## Files

| File | Content |
| --- | --- |
| `corpus.json` | All 59 cases (`realistic-corpus-v1`): vertices, cohort, tier, description, provenance and shape properties |
| `projectmir_reference.jsonl` | ProjectMIR's recorded exact areas for the 38 cases it solved |
| `../realistic_manifest.json` | Assembly manifest: the ProjectMIR imports, the 18 fixtures added for #11 and the smoke list |
| `../../../tools/realistic_corpus.py` | Assembler and validator |

`corpus.json` is the archived input of the section 9.7 runs, byte for byte. Its SHA-256,
`e217e8cc341db6fc94c4da17f9780a725fb2aca5c73c16a0591e061aee6864e0`, is the `corpus-all`
digest published in [spec/09 section 9.7](../../../spec/09_speed_profile.md).
The smoke and core profiles derived from it also reproduce their published digests
(`4a274e42…` and `b7d5606c…`). `tests/test_realistic_corpus.py` checks all three.

## Coverage

| Profile | Cases | Vertex range | In scope (current policy) | With a ProjectMIR area |
| --- | ---: | ---: | ---: | ---: |
| `smoke` | 12 | 4–20 | 12 | 6 |
| `core` | 55 | 3–28 | 55 | 38 |
| `stress` | 4 | 32–60 | 4 | 0 |
| `all` | 59 | 3–60 | 59 | 38 |

**Composition.** The full corpus has 35 office cases, 15 non-office cases and 9 controls.

**Stress tier.** It has one 36-vertex office layout and the 32-, 48- and 60-vertex contours.

**Paired variants.** Some cases share geometry, so treat them as linked observations. The
as-drawn office rings and their near-orthogonal variants have separate IDs. The manifest
documents the offsets.

**Collinear inputs.** Imported coordinates and vertex order are preserved, including
collinear triples. Six cases have non-consecutive collinear vertices. They were out of
scope before #98, which is why the archived baseline reports 49 of 55 core cases. Under
the current scope policy (#128) all 59 are in scope. Use `profile_runner.py
--scope-policy general-position` to reproduce the archived counts.

## Use

Select a profile from the committed corpus. Python 3.8 or later; no other checkout is
needed.

```sh
python tools/realistic_corpus.py --committed --profile smoke --output build/realistic
```

`--profile` takes `smoke`, `core` or `all`. Use `--case <id>` repeatedly for specific
cases. The output directory contains:

- `corpus.json`;
- `projectmir_reference.jsonl`;
- `rings.txt` in POLYGON/RING form;
- `rings_in_scope.txt`, the general-position subset of the historical policy;
- `inventory.csv`.

**Exact check.** This runs `choi_benchmark --check` per case. It requires exact
full/pruned agreement, exactly valid optima, and a match with the recorded ProjectMIR
area within a relative tolerance of 1e-12. It is what CI runs on the smoke profile.

```sh
python tools/profile_runner.py build/choi_benchmark build/realistic/corpus.json build/realistic-out \
    --solver-rev "$(git rev-parse HEAD)" --ray-rev <prs commit> --build "Release" \
    --check-only --expect-profile smoke --require-projectmir
```

**Timing.** For per-region latency, use the Profile workflow's `realistic` workload, which
takes any tier. Locally, run `profile_runner.py` without `--check-only` on an idle
machine. Record the solver and ray-shooting revisions, the compiler, the machine and the
repeat count.

## Provenance

**What was imported.** The manifest imports two sets from ProjectMIR revision
`17e41a64b56bb6778bcc1dd00d76435f94dd42e8`, with their recorded results:

- all 27 main dissertation rings;
- 14 supplementary cases.

The supplementary cases are an ellipse control, orthogonal cases up to 20 vertices,
oblique convex cases and concave examples.

**The squashed revision.** That revision was later squashed out of ProjectMIR's public
history, so `--projectmir` can no longer rebuild the corpus from the public repository.
`corpus.json` records the SHA-256 of every ProjectMIR file it read
(`projectmir_file_sha256`), and the dissertation record keeps those files.

**The added fixtures.** The 18 fixtures added for #11 are stored as explicit coordinates
in the manifest. `--new-only` assembles them alone.

**Validation.** The assembler validates simplicity with integer predicates on the exact
values of the binary64 inputs. It records collinearity the same way.
