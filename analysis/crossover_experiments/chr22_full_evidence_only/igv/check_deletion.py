"""Check why the maternal 10.71 Mb audit loses right-anchor G molecules."""
import argparse
from collections import Counter
from pathlib import Path

import pysam

LEFT = 10_706_416
RIGHT = 10_709_579


def check(bam):
    counts = Counter()
    with pysam.AlignmentFile(bam) as alignments:
        for read in alignments.fetch("chr22", RIGHT - 1, RIGHT):
            if read.flag & (4 | 256 | 512 | 1024 | 2048) or read.mapping_quality < 20:
                continue
            if not read.query_sequence or read.query_qualities is None:
                continue
            anchors = {ref + 1: query for query, ref in read.get_aligned_pairs()
                       if ref is not None and ref + 1 in (LEFT, RIGHT)}
            right = anchors.get(RIGHT)
            if right is None or read.query_qualities[right] < 20 or read.query_sequence[right] != "G":
                continue
            counts["right_G"] += 1
            if read.reference_start >= LEFT:
                counts["starts_after_left"] += 1
            elif LEFT in anchors and anchors[LEFT] is None:
                ref = read.reference_start
                for operation, length in read.cigartuples:
                    if operation == 2 and ref <= LEFT - 1 < ref + length:
                        counts["deletion_at_left"] += 1
                        break
                    if operation in (0, 2, 3, 7, 8):
                        ref += length
    return dict(counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", type=Path)
    args = parser.parse_args()
    for metric, count in sorted(check(args.bam).items()):
        print(f"{metric}\t{count}")
