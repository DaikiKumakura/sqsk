"""Synthetic BED3 merge acceptance fixture; no biological data or SQSK parser.
Run with --bedtools only where the pinned reference tool is available.
"""
import argparse
import itertools
import subprocess

ROWS = (
    ("chrB", 0, 2), ("chrA", 9, 12), ("chrA", 2, 5),
    ("chrA", 0, 2), ("chrA", 3, 4), ("chrA", 2, 5),
    ("chrA", 4, 6), ("chrA", 7, 8), ("chrB", 2, 4),
)
EXPECTED = (("chrA", 0, 6), ("chrA", 7, 8), ("chrA", 9, 12), ("chrB", 0, 4))


def numeric_oracle(rows):
    """Enumerate bounded integer coordinates; unsuitable for production-sized input."""
    covered = {}
    for chrom, start, end in rows:
        covered.setdefault(chrom, set()).update(range(start, end))
    for chrom, positions in sorted(covered.items()):
        indexed = enumerate(sorted(positions))
        for _, group in itertools.groupby(indexed, key=lambda pair: pair[1] - pair[0]):
            span = [pos for _, pos in group]
            yield chrom, span[0], span[-1] + 1


def encode(rows):
    return "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bedtools", metavar="EXECUTABLE")
    args = parser.parse_args()
    if tuple(numeric_oracle(ROWS)) != EXPECTED or tuple(numeric_oracle(())):
        raise SystemExit("The synthetic expected spans disagree with the numeric oracle.")
    print("Synthetic BED3 fixture: PASS (numeric oracle, not SQSK or bedtools parity)")
    if args.bedtools:
        version = subprocess.check_output([args.bedtools, "--version"], text=True).strip()
        if version != "bedtools v2.31.1":
            raise SystemExit(f"Expected pinned bedtools v2.31.1, got {version!r}")
        for rows, expected in ((ROWS, EXPECTED), ((), ())):
            got = subprocess.run(
                [args.bedtools, "merge", "-i", "-"],
                input=encode(sorted(rows)), text=True, capture_output=True, check=True,
            ).stdout
            if got != encode(expected):
                raise SystemExit(f"bedtools output differed: {got!r}")
        print(f"Synthetic BED3 fixture: PASS ({version}; not SQSK parity)")


if __name__ == "__main__":
    main()
