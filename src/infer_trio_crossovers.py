"""Infer trio crossover candidates from changes in hap-map labels.

For each chromosome, parental side, and pair of child and parent phase-set
IDs, merge consecutive blocks with the same label across unresolved gaps.
Report the left block's end and the right block's start at each remaining
label change.
"""

import argparse
import csv
import logging
from collections import defaultdict
from itertools import groupby, pairwise
from operator import itemgetter
from pathlib import Path


def collapse_map(path: Path, side: str) -> list[tuple[str, int, int, str, str, str, str]]:
    """Collapse consecutive equal labels within each child-parent phase-set pair."""
    groups: dict[tuple[str, str, str], list[tuple[int, int, str]]] = defaultdict(list)
    with path.open(newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            child_ps, parent_ps = row['child_phase_set'], row['parent_phase_set']
            if not child_ps or not parent_ps:
                raise ValueError(f'{path}: missing phase-set ID')
            groups[row['chrom'], child_ps, parent_ps].append(
                (int(row['start']), int(row['end']), row[f'{side}_haplotype'])
            )

    collapsed = []
    for (chrom, child_ps, parent_ps), blocks in sorted(groups.items()):
        for haplotype, run in groupby(sorted(blocks), key=itemgetter(2)):
            start, end, _ = next(run)
            # Blocks within a phase-set pair are disjoint, so the last block ends farthest right.
            for _, end, _ in run:
                pass
            collapsed.append((chrom, start, end, side, child_ps, parent_ps, haplotype))
    return collapsed


def phase_set_pair(block: tuple[str, int, int, str, str, str, str]) -> tuple[str, str, str, str]:
    return block[0], block[3], block[4], block[5]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paternal', type=Path, required=True)
    parser.add_argument('--maternal', type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    logging.info('Reading paternal map %s and maternal map %s', args.paternal, args.maternal)
    blocks = collapse_map(args.paternal, 'paternal') + collapse_map(args.maternal, 'maternal')

    transitions = []
    for (chrom, side, child_ps, parent_ps), runs in groupby(blocks, key=phase_set_pair):
        for left, right in pairwise(runs):
            transitions.append((chrom, left[2], right[1], side, child_ps, parent_ps,
                                left[6], right[6]))

    for path, columns, rows in (
        ('merged-hap-map.tsv',
         ('chrom', 'start', 'end', 'side', 'child_phase_set', 'parent_phase_set', 'haplotype'),
         blocks),
        ('inferred-crossovers.tsv',
         ('chrom', 'left_block_end', 'right_block_start', 'side', 'child_phase_set',
          'parent_phase_set', 'haplotype_before', 'haplotype_after'),
         transitions),
    ):
        with Path(path).open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(columns)
            writer.writerows(sorted(rows))
        logging.info('Wrote %d rows to %s', len(rows), path)


if __name__ == '__main__':
    main()
