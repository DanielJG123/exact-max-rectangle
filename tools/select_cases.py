"""Write chosen corpus cases as one POLYGON/RING file (issue #160).

    python tools/select_cases.py "<case id> <case id> ..." <source> [<source> ...] > rings.txt

Each source is a general manifest (.json) or a POLYGON/RING text file, as profile_runner reads
them. The cases are written in the order given; an ID found in no source, or given twice, is an
error. Used by .github/workflows/pr-performance.yml to time two revisions on chosen cases.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from profile_runner import load_cases, ring_text  # noqa: E402


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    want = argv[0].split()
    if len(set(want)) != len(want):
        raise SystemExit("error: a case ID is given twice")
    found: dict[str, dict] = {}
    for src in argv[1:]:
        cases, _, _ = load_cases(Path(src), include_rejected=False)
        for c in cases:
            if c["id"] in want and c["id"] not in found:
                found[c["id"]] = c
    missing = [w for w in want if w not in found]
    if missing:
        raise SystemExit(f"error: cases not found: {' '.join(missing)}")
    sys.stdout.write("".join(ring_text(found[w]) for w in want))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
