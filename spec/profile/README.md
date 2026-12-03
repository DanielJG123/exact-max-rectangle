# Profiling evidence: where each run is kept (#116)

GitHub Actions artifacts expire after 90 days, this repository's maximum. A document that
cites only a run ID points to nothing once the artifact is gone, so every profiling run is
kept according to what it is used for:

| Run | Where it is kept | Tied to |
| --- | --- | --- |
| Cited in `spec/` or the dissertation | Raw bundle committed under `spec/profile/runs/<solver-short>/<workload>-run<id>/`, in the same PR as the write-up | The solver commit |
| Release smoke (`general-smoke` on every release) | `profile-general-smoke-<version>.tar.gz` and its `.sha256` attached to the GitHub release | The release tag |
| Ad-hoc / exploratory | Actions artifact (90 days) | Nothing |
| Private dissertation corpus | Private storage; only the bundle's SHA-256 and location go in `spec/` | The solver commit |

`<solver-short>` is the first seven characters of the profiled solver commit (`solver_rev` in
the run's `run.json`), not the commit of the document citing it.

## The bundle

Every `profile.yml` run packs its `profile-output/` directory into
`profile-<workload>-<solver-short>-run<id>.tar.gz` with a `.sha256`, uploaded as the
artifact `profile-<workload>-<solver-short>-run<id>-bundle`. The tarball holds one top-level
directory with:

- `repeats.jsonl` (every individual repeat), `summary.csv`, `cohort_summary.csv`
- `report.md` and `run.json` (revisions, build, runner image, binary and input hashes)
- `environment.txt` (compiler, dependency versions, `lscpu`) and `input_sha256.txt`
- `inputs/`: the workload manifest or ring file that was timed
- the exact-check results and `profile.log`, when the run made them

The tarball is reproducible for the same files (sorted names, zero owner and mtime).

## Committing a cited run

```sh
python3 tools/profile_archive.py archive <run-id>
git add spec/profile/runs/
```

This downloads the run's artifacts with `gh run download`, checks the bundle against its
`.sha256`, and writes it to `spec/profile/runs/<solver-short>/<workload>-run<id>/`.
`bundle.sha256` records the digest under the original artifact's file name, so
`sha256sum -c bundle.sha256` verifies a downloaded copy of that tarball. Runs made before
#116 have no packed bundle; their raw artifact directory is archived instead. A local
`profile_runner.py` output directory is archived with `--from-dir DIR --name NAME` (for
example `thread-sweep-local-star24`).

The bundle directory name (`NAME`, or the workload label from `run.json`) must be a single
directory name of letters, digits, `.`, `_` and `-`. The tool refuses any destination that
would resolve outside `spec/profile/runs/`, before it creates or (with `--force`) removes
anything. It also requires nonempty `run.json`, `repeats.jsonl`, `summary.csv`
and `report.md`: `profile_runner.py` writes `run.json` before the first repeat, so that file
alone is not evidence.

Home-directory paths (`C:\Users\<name>`, `/home/<name>`, `/Users/<name>`) are replaced by
`<home>` in the archived text files, because this repository is public. A Windows profile name
is replaced up to the next path separator, so a name with spaces (`C:\Users\First Last\…`)
goes whole. Pass `--keep-paths` only for a private copy.

## The check

`python3 tools/profile_archive.py check` (CI job "Cited profiling runs are archived", and the
`check_profile_archive` CTest) fails when a Markdown file under `spec/` cites a GitHub Actions
run, by an `actions/runs/<id>` link or a 10–12 digit number on a line that mentions a run, that
has no complete bundle under `spec/profile/runs/` (all four files above, each nonempty). A run that is deliberately cited without a bundle,
for example one whose artifact had already expired, goes in `unarchived_runs.txt` with a reason:

```text
# run-id      reason
46306926496   example: artifact expired before #116
```

## Release bundles

`release.yml` calls `profile.yml` with `release_tag` after it publishes a release. The profile's
own job keeps `contents: read`. A separate attach job, the only one with `contents: write`,
verifies the bundle, renames it to `profile-general-smoke-<version>.tar.gz`, and uploads it with
its `.sha256`. It never replaces an asset. `gh release upload` sends the two files
separately, so a failed attempt can leave one attached; a rerun keeps an attached file that is
byte-identical to its own, uploads only the missing one, and fails if an attached file differs.
It then downloads the pair from the release and checks the tarball against the attached
checksum. It attaches nothing when the profile failed; a failed run stays an artifact. A
release published by hand (the `release: published` trigger) is profiled and attached the same
way. The release notes (`release_helper.py render-notes --profile-bundle --repo`) link both
assets by their tag-specific download URLs and show how to verify them. The bundle is not in
`SHA256SUMS.txt`, because it is made after publication.
