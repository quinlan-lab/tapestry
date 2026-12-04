"""Model-only publication invariants, including fully unresolved chromosomes."""
import argparse
import tempfile
import unittest
from pathlib import Path

import polars as pl
import pysam
import pyBigWig

from trio_model_methylation import run, write_allele_specific_cpg_beds


class TrioModelTests(unittest.TestCase):
    def test_model_labels_nulls_original_variants_and_indexes(self):
        for resolved in (True, False):
            with self.subTest(resolved=resolved), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                ref = root / 'ref.fa'
                ref.write_text('>chr22\nCGCGCGCGCG\n')
                pysam.faidx(str(ref))
                model = root / 'model'
                model.mkdir()
                for role in ('kid', 'dad', 'mom'):
                    for hap, value in [('hap1', 20), ('hap2', 80), ('combined', 50)]:
                        bed = model / f'{role}.{hap}.bed'
                        bed.write_text('##pileup-mode=model\n#chrom\tbegin\tend\tmod_score\ttype\tcov\n' +
                                       ''.join(f'chr22\t{i}\t{i+1}\t{value}\tmod\t12\n' for i in (0, 2, 4, 6)))
                        pysam.tabix_compress(str(bed), str(bed) + '.gz')
                        pysam.tabix_index(str(bed) + '.gz', preset='bed')
                for side, hap in [('paternal', 'A'), ('maternal', 'D')]:
                    pl.DataFrame([('chr22', 0, 2, hap, 1., 5, '1', '2')] if resolved else [], schema={
                        'chrom': pl.String, 'start': pl.Int64, 'end': pl.Int64,
                        f'{side}_haplotype': pl.String, 'haplotype_concordance': pl.Float64,
                        'num_het_SNVs_in_parent': pl.Int64,
                        'child_phase_set': pl.String, 'parent_phase_set': pl.String,
                    }, orient='row').write_csv(root / f'{side}.hap-map.tsv', separator='\t')
                    track = root / f'K.bit-vector-sites-match-status.{side}.bed'
                    label = 'Mismatch' if side == 'paternal' else 'Match'
                    color = '200,35,45' if side == 'paternal' else '0,128,55'
                    track.write_text('#track itemRgb=On\n' + (
                        f'chr22\t0\t1\t{label}:C>T\t0\t.\t0\t1\t{color}\n' if resolved else ''
                    ))
                    pysam.tabix_compress(str(track), str(track) + '.gz')
                    pysam.tabix_index(str(track) + '.gz', preset='bed')
                vcf = root / 'original.vcf'
                # This low-quality variant would have been excluded from WhatsHap.
                vcf.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tK\tF\tM\n'
                               'chr22\t2\t.\tG\tA\t1\tLowQual\t.\tGT\t0/1\t0/0\t0/1\n')
                out = root / 'out'
                run(argparse.Namespace(output_dir=out, reference=ref, target='chr22:1-10',
                                       model_dir=model, map_dir=root, annotation_vcf=vcf,
                                       kid_id='K', dad_id='F', mom_id='M'))
                bed = out / 'trio.dna-methylation.all_cpgs.sorted.bed.gz'
                frame = pl.read_csv(bed, separator='\t', comment_prefix='##')
                self.assertEqual(frame.height, 5)  # includes uncovered reference CpG
                self.assertFalse(any(c.endswith('_count') for c in frame.columns))
                first = frame.row(0, named=True)
                self.assertEqual(first['cpg_is_within_50bp_of_mismatch_site_pat'], resolved)
                self.assertFalse(first['cpg_is_within_50bp_of_mismatch_site_mat'])
                self.assertTrue(first['cpg_is_allele_specific_kid'])
                self.assertFalse(first['cpg_is_allele_specific_dad'])
                for label, expected in [('kid_pat', .2), ('kid_mat', .8), ('dad_A', .2),
                                        ('dad_B', .8), ('mom_C', .2), ('mom_D', .8)]:
                    self.assertEqual(first[f'methylation_level_{label}_model'], expected if resolved else None)
                    self.assertEqual(frame.tail(4)[f'methylation_level_{label}_model'].null_count(), 4)
                self.assertEqual(first['methylation_level_kid_model'], .5)
                self.assertIsNone(frame.row(-1, named=True)['methylation_level_kid_model'])
                with pysam.TabixFile(str(bed)) as tabix:
                    self.assertEqual(len(list(tabix.fetch('chr22'))), 5)
                tracks = list(out.glob('*.bw'))
                self.assertEqual(len(tracks), 9)
                for track in tracks:
                    with pyBigWig.open(str(track)) as bw:
                        self.assertEqual(bw.chroms(), {'chr22': 10})
                self.assertEqual(len(list((out / 'igv/chr22').iterdir())), 6)
                for uid, role in [('K', 'kid'), ('F', 'dad'), ('M', 'mom')]:
                    annotation = out / 'igv' / 'chr22' / f'{uid}.allele-specific-cpgs.bed.gz'
                    with pysam.TabixFile(str(annotation)) as tabix:
                        rows = list(tabix.fetch())
                    expected = frame.filter(pl.col(f'cpg_is_allele_specific_{role}')).select(
                        '#chrom', 'start_cpg', 'end_cpg').rows()
                    self.assertEqual([tuple([fields[0], int(fields[1]), int(fields[2])])
                                      for fields in (row.split('\t') for row in rows)], expected)

    def test_igv_preserves_null_measurements_duplicate_intervals_and_empty_tracks(self):
        frame = pl.DataFrame({'chrom': ['chr22'] * 3, 'start_cpg': [0, 0, 4], 'end_cpg': [2, 2, 6],
                              'cpg_is_allele_specific_kid': [True, True, False],
                              'cpg_is_allele_specific_dad': [False, True, None],
                              'cpg_is_allele_specific_mom': [False, False, False],
                              'methylation_level_kid_model': [None, None, .5]})
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            write_allele_specific_cpg_beds(frame, 'chr22', ['K', 'F', 'M'], out)
            for uid, count in [('K', 2), ('F', 1), ('M', 0)]:
                with pysam.TabixFile(str(out / 'igv' / 'chr22' / f'{uid}.allele-specific-cpgs.bed.gz')) as tabix:
                    rows = list(tabix.fetch())
                    self.assertEqual(len(rows), count)
                    self.assertTrue(all(row.split('\t')[:3] == ['chr22', '0', '2'] for row in rows))


if __name__ == '__main__':
    unittest.main()
