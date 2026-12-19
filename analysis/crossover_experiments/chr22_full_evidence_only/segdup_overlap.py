"""Intersect the two chr22 bracket sets with the saved UCSC duplication pairs."""
import argparse
import csv
from pathlib import Path


def records(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def overlap_bases(intervals):
    total = end = 0
    for left, right in sorted(intervals):
        total += max(0, right - max(left, end))
        end = max(end, right)
    return total


def calculate(raw, inferred, pairs):
    arms = []
    for pair in pairs:
        for arm in ("arm1", "arm2"):
            if pair[f"{arm}_chrom"] == "chr22":
                arms.append((int(pair[f"{arm}_start_0based"]),
                             int(pair[f"{arm}_end_exclusive"]), pair))
    brackets = [
        ("inferred", int(r["left_block_end"]), int(r["right_block_start"]), r["side"], ".")
        for r in inferred
    ] + [
        ("whatshap", int(r["position1"]) - 1, int(r["position2"]),
         {"father": "paternal", "mother": "maternal"}[r["parent"]], r["clustered"])
        for r in raw
    ]
    for source, start, end, side, clustered in sorted(
        brackets, key=lambda row: (*row[:3], row[3] != ("maternal" if row[0] == "inferred" else "paternal"))
    ):
        intervals = []
        hits = {}
        for left, right, pair in arms:
            lo, hi = max(start, left), min(end, right)
            if lo < hi:
                intervals.append((lo, hi))
                hits[pair["pair_id"]] = pair
        bases = overlap_bases(intervals)
        yield dict(
            call_set=source, chrom="chr22", start_0based=start, end_exclusive=end,
            parental_side=side, whatshap_clustered=clustered, segdup_overlap_bp=bases,
            bracket_fraction_in_segdup=f"{bases / (end - start):.6f}",
            overlaps_direct=int(any(p["orientation"] == "direct" for p in hits.values())),
            overlaps_inverted=int(any(p["orientation"] == "inverted" for p in hits.values())),
            overlaps_chr22_chr22_pair=int(any(
                p["arm1_chrom"] == p["arm2_chrom"] == "chr22" for p in hits.values()
            )),
            overlapping_pair_ids=",".join(sorted(hits)) or ".",
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("raw", "inferred", "pairs", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    rows = list(calculate(records(args.raw), records(args.inferred), records(args.pairs)))
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
