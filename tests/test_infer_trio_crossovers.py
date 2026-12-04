"""Regression tests for collapsing trio hap-map runs across unresolved gaps."""

import csv
import subprocess
import sys
import tempfile
import unittest
from itertools import product
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / 'src' / 'infer_trio_crossovers.py'


class InferTrioCrossoversTests(unittest.TestCase):
    def test_collapse_runs_and_keep_phase_set_boundaries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'paternal.tsv').write_text(
                'chrom\tstart\tend\tpaternal_haplotype\tchild_phase_set\tparent_phase_set\n'
                'chr22\t90\t100\tB\t10\t20\n'
                'chr22\t10\t20\tA\t10\t20\n'
                'chr22\t40\t50\tB\t10\t20\n'
                'chr22\t60\t70\tA\t10\t60\n'
                'chr22\t110\t120\tA\t110\t20\n'
                'chr22\t130\t140\tA\t110\t20\n'
            )
            (root / 'maternal.tsv').write_text(
                'chrom\tstart\tend\tmaternal_haplotype\tchild_phase_set\tparent_phase_set\n'
            )
            subprocess.run(
                [sys.executable, str(SCRIPT), '--paternal', 'paternal.tsv',
                 '--maternal', 'maternal.tsv'], cwd=root, check=True, capture_output=True,
            )
            with (root / 'merged-hap-map.tsv').open() as handle:
                blocks = list(csv.DictReader(handle, delimiter='\t'))
            with (root / 'inferred-crossovers.tsv').open() as handle:
                transitions = list(csv.DictReader(handle, delimiter='\t'))

        self.assertEqual([(b['start'], b['end'], b['haplotype']) for b in blocks],
                         [('10', '20', 'A'), ('40', '100', 'B'),
                          ('60', '70', 'A'), ('110', '140', 'A')])
        self.assertEqual(transitions, [{
            'chrom': 'chr22', 'left_block_end': '20', 'right_block_start': '40',
            'side': 'paternal', 'child_phase_set': '10', 'parent_phase_set': '20',
            'haplotype_before': 'A', 'haplotype_after': 'B',
        }])

    def test_every_label_sequence_up_to_five_blocks(self):
        expected = []
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side, labels in (('paternal', 'AB'), ('maternal', 'CD')):
                sequences = [seq for size in range(1, 6) for seq in product(labels, repeat=size)]
                with (root / f'{side}.tsv').open('w') as handle:
                    writer = csv.writer(handle, delimiter='\t')
                    writer.writerow(('chrom', 'start', 'end', f'{side}_haplotype',
                                     'child_phase_set', 'parent_phase_set'))
                    for group, sequence in enumerate(sequences, start=1):
                        start = 100 * group
                        for index, label in enumerate(sequence):
                            left = start + 10 * index
                            writer.writerow(('chr22', left, left + 1, label, start, start))
                        for index in range(1, len(sequence)):
                            before, after = sequence[index - 1:index + 1]
                            if before != after:
                                right = start + 10 * index
                                expected.append((right - 9, right, side, start, start, before, after))
            subprocess.run(
                [sys.executable, str(SCRIPT), '--paternal', 'paternal.tsv',
                 '--maternal', 'maternal.tsv'], cwd=root, check=True, capture_output=True,
            )
            with (root / 'inferred-crossovers.tsv').open() as handle:
                transitions = [
                    (int(row['left_block_end']), int(row['right_block_start']), row['side'],
                     int(row['child_phase_set']), int(row['parent_phase_set']),
                     row['haplotype_before'], row['haplotype_after'])
                    for row in csv.DictReader(handle, delimiter='\t')
                ]

        self.assertEqual(transitions, sorted(expected))
