"""IGV resources must match published trio tracks and preserve existing CpG flags."""
import argparse
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from urllib.parse import unquote, urljoin, urlsplit
import xml.etree.ElementTree as ET

import pysam

from create_trio_igv_session import run


class TrioIgvTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / 'results with spaces'
        self.root.mkdir()
        self.ped = Path(self.tmp.name) / 'trio.ped'
        self.ped.write_text('family K F M 1 0\n')

    def fixture(self, chrom):
        methylation = self.root / 'per_chrom_methylation' / chrom
        methylation.mkdir(parents=True)
        (methylation / 'trio.model.qc.json').write_text(json.dumps({'target': chrom}))
        # These resource placeholders exercise publication layout, not scientific file parsing.
        files = [f'per_chrom_phased/{chrom}.phased.vcf.gz',
                 f'per_chrom_phased/{chrom}.crossovers.bed']
        for role in ('kid', 'dad', 'mom'):
            files.append(f'per_chrom_model/{chrom}/haplotagged/{role}.haplotagged.bam')
        for uid, labels in [('K', ('pat', 'mat')), ('F', ('A', 'B')), ('M', ('C', 'D'))]:
            files.extend(f'per_chrom_methylation/{chrom}/{uid}.dna-methylation.{label}.model.hg38.bw'
                         for label in ('combined', *labels))
        for side in ('paternal', 'maternal'):
            files += [f'per_chrom_hap_maps/{chrom}/K.hap-map-blocks.{side}.bed.gz',
                      f'per_chrom_hap_maps/{chrom}/K.bit-vector-sites-mismatches.{side}.vcf.gz']
        for name in files:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
            if name.endswith(('.vcf.gz', '.bed.gz', '.bam')):
                Path(str(path) + ('.bai' if name.endswith('.bam') else '.tbi')).touch()
        with gzip.open(methylation / 'trio.dna-methylation.all_cpgs.sorted.bed.gz', 'wt') as table:
            table.write('##source=test\n#chrom\tstart\tend\tcpg_is_allele_specific_kid\t'
                        'cpg_is_allele_specific_dad\tcpg_is_allele_specific_mom\tmethylation_level_kid_model\n')
            # Missing methylation must not discard allele-specific CpGs. Duplicate intervals
            # remain duplicated, matching the publication table's overlap multiplicity.
            table.write(f'{chrom}\t0\t2\ttrue\tfalse\tfalse\t\n'
                        f'{chrom}\t0\t2\ttrue\ttrue\tfalse\t\n'
                        f'{chrom}\t4\t6\tfalse\tfalse\tfalse\t0.5\n')

    def args(self, **kwargs):
        values = dict(data_dir=self.root, ped=self.ped, chromosomes=None,
                      locus=None, allele_specific=False)
        values.update(kwargs)
        return argparse.Namespace(**values)

    def test_full_chr22_resources_labels_and_range(self):
        self.fixture('chr22')
        self.ped.write_text('# comment\n\nfamily K F M 1 0\n')
        [path] = run(self.args(locus='chr22:20950000-20970000'))
        session = ET.parse(path).getroot()
        self.assertEqual(session.get('locus'), 'chr22:20950000-20970000')
        self.assertEqual(session.get('genome'), 'hg38')
        resources = session.findall('./Resources/Resource')
        self.assertEqual(len(resources), 18)
        ids = {track.get('id') for track in session.findall('./Panel/Track')}
        self.assertEqual(ids, {resource.get('path') for resource in resources})
        for resource in resources:
            url = urlsplit(resource.attrib['path'])
            self.assertEqual((url.scheme, url.netloc), ('', ''))
            self.assertFalse(url.path.startswith('/'))
            self.assertTrue((path.parent / unquote(url.path)).is_file())
        tracks = session.findall('./Panel/Track')
        self.assertEqual(sum(track.find('DataRange') is not None for track in tracks), 9)
        self.assertTrue(any(track.get('name') == 'F model methylation A' for track in tracks))
        self.assertTrue(any(track.get('name') == 'M model methylation D' for track in tracks))
        for track in tracks:
            data_range = track.find('DataRange')
            if data_range is not None:
                self.assertEqual((data_range.get('minimum'), data_range.get('maximum')), ('0.0', '1.0'))

    def test_genome_discovery_natural_order_and_chromosome_local_urls(self):
        for chrom in ('chr22', 'chr10', 'chr2'):
            self.fixture(chrom)
        paths = run(self.args())
        self.assertEqual([p.name for p in paths], ['trio.chr2.xml', 'trio.chr10.xml', 'trio.chr22.xml'])
        for path in paths:
            chrom = path.name.split('.')[1]
            session = ET.parse(path).getroot()
            self.assertEqual(session.get('locus'), chrom)
            self.assertTrue(all(chrom in resource.attrib['path']
                                for resource in session.findall('./Resources/Resource')))

    def test_locus_selects_chromosome_from_multi_chromosome_run(self):
        self.fixture('chr2')
        self.fixture('chr22')
        [path] = run(self.args(locus='chr22:20950000-20970000'))
        self.assertEqual(path.name, 'trio.chr22.xml')
        self.assertFalse((self.root / 'igv/trio.chr2.xml').exists())

    def test_relative_resources_follow_session_host_port_and_prefix(self):
        self.fixture('chr22')
        [path] = run(self.args(allele_specific=True))
        resources = ET.parse(path).findall('./Resources/Resource')
        for base in ('http://127.0.0.1:8000/', 'http://localhost:9123/runs/family/'):
            session_url = base + 'igv/' + path.name
            for resource in resources:
                relative = resource.attrib['path']
                resolved = urljoin(session_url, relative)
                expected_path = (path.parent / unquote(relative)).resolve().relative_to(self.root.resolve())
                self.assertEqual(resolved, base + expected_path.as_posix())
                if relative.endswith(('.bam', '.bed.gz', '.vcf.gz')):
                    suffix = '.bai' if relative.endswith('.bam') else '.tbi'
                    self.assertEqual(urljoin(session_url, relative + suffix), resolved + suffix)
        annotations = [r.attrib['path'] for r in resources if 'allele-specific' in r.attrib['path']]
        self.assertEqual(annotations, [f'chr22.{uid}.allele-specific-cpgs.bed.gz' for uid in ('K', 'F', 'M')])

    def test_allele_specific_flags_nulls_multiplicity_and_empty_index(self):
        self.fixture('chr22')
        [path] = run(self.args(allele_specific=True))
        self.assertEqual(len(ET.parse(path).findall('./Resources/Resource')), 21)
        for uid, count in [('K', 2), ('F', 1), ('M', 0)]:
            bed = self.root / 'igv' / f'chr22.{uid}.allele-specific-cpgs.bed.gz'
            self.assertTrue(Path(str(bed) + '.tbi').is_file())
            with pysam.TabixFile(str(bed)) as tabix:
                rows = list(tabix.fetch())
                self.assertEqual(len(rows), count)
                for row in rows:
                    self.assertEqual(row.split('\t')[:3], ['chr22', '0', '2'])
        # Regeneration replaces both data and indexes successfully.
        run(self.args(allele_specific=True))

    def test_incomplete_run_fails_before_writing(self):
        self.fixture('chr2')
        self.fixture('chr22')
        (self.root / 'per_chrom_phased/chr22.phased.vcf.gz.tbi').unlink()
        with self.assertRaisesRegex(ValueError, 'Missing trio output index'):
            run(self.args())
        self.assertFalse((self.root / 'igv').exists())

    def test_missing_run_and_invalid_selection_fail(self):
        with self.assertRaisesRegex(ValueError, 'No completed trio chromosomes'):
            run(self.args())
        self.fixture('chr22')
        with self.assertRaisesRegex(ValueError, 'one matching chromosome'):
            run(self.args(chromosomes='chr22', locus='chr1:1-100'))
        with self.assertRaisesRegex(ValueError, 'invalid --chromosomes'):
            run(self.args(chromosomes='../chr22'))


if __name__ == '__main__':
    unittest.main()
