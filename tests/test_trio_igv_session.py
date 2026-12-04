"""IGV XML must retain trio labels, chromosome paths, and portable resource URLs."""
import tempfile
import unittest
from pathlib import Path
from urllib.parse import quote, unquote, urljoin, urlsplit
import xml.etree.ElementTree as ET

from create_trio_igv_session import build_session


class TrioIgvTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / 'results with spaces'
        self.ids = ['K', 'F', 'M']

    def session(self, chrom: str = 'chr22', locus: str | None = None) -> ET.Element:
        beds = [self.root / 'igv' / chrom / f'{uid}.allele-specific-cpgs.bed.gz' for uid in self.ids]
        session = build_session(self.root, chrom, self.ids, locus, beds).getroot()
        assert session is not None, 'Expected an IGV session XML root'
        return session

    def test_resources_roles_and_methylation_scale(self):
        session = self.session(locus='chr22:20950000-20970000')
        self.assertEqual(session.get('locus'), 'chr22:20950000-20970000')
        self.assertEqual(session.get('genome'), 'hg38')
        resources = session.findall('./Resources/Resource')
        self.assertEqual(len(resources), 21)
        tracks = session.findall('./Panel/Track')
        overview = session.findall('./Panel[@name="DataPanel"]/Track')
        sequence = overview[0]
        sequence_class = 'org.broad.igv.track.SequenceTrack'
        self.assertEqual(sequence.attrib, {'id': 'Reference sequence', 'name': 'Reference sequence',
                                           'clazz': sequence_class, 'visible': 'true'})
        coverage_class = 'org.broad.igv.sam.CoverageTrack'
        self.assertEqual({t.get('id') for t in tracks if t.get('clazz') not in (coverage_class, sequence_class)},
                         {r.get('path') for r in resources})
        coverages = [t for t in tracks if t.get('clazz') == coverage_class]
        self.assertEqual(overview[3:], coverages)
        self.assertEqual([t.get('name') for t in coverages], ['Kid coverage', 'Dad coverage', 'Mom coverage'])
        paths = {r.get('path') for r in resources}
        self.assertEqual(overview[1].get('name'), 'Trio phased variants')
        self.assertEqual(overview[1].get('id'), 'trio.display.vcf.gz')
        self.assertIn('../../per_chrom_calling/chr22/haplotagged/kid.haplotagged.bam', paths)
        for role, uid, coverage in zip(('kid', 'dad', 'mom'), self.ids, coverages, strict=True):
            panel_tracks = session.findall(f'./Panel[@name="Panel_{role}"]/Track')
            self.assertEqual(len(panel_tracks), 9 if role == 'kid' else 5)
            self.assertTrue(all(t.attrib['name'].startswith(f'{uid} ({role}) ') for t in panel_tracks))
            self.assertEqual(coverage.get('id'), panel_tracks[0].attrib['id'] + '_coverage')
            cpg_track = next(t for t in panel_tracks if t.attrib['id'].endswith('.allele-specific-cpgs.bed.gz'))
            self.assertEqual(cpg_track.get('showFeatureNames'), 'false')
        self.assertTrue(any(t.get('name') == 'F (dad) model methylation A' for t in tracks))
        self.assertTrue(any(t.get('name') == 'M (mom) model methylation D' for t in tracks))
        for side in ('paternal', 'maternal'):
            path = f'../../per_chrom_hap_maps/chr22/K.bit-vector-sites-match-status.{side}.bed.gz'
            resource = next(r for r in resources if r.get('path') == path)
            self.assertEqual(resource.get('type'), 'bed')
            self.assertEqual(resource.get('name'), f'K (kid) {side} SNV matches and mismatches')
            track = session.find(f'./Panel[@name="Panel_kid"]/Track[@id="{path}"]')
            assert track is not None
            self.assertEqual(track.get('showFeatureNames'), 'false')
        ranges = session.findall('./Panel/Track/DataRange')
        self.assertEqual(len(ranges), 9)
        for data_range in ranges:
            self.assertEqual((data_range.get('minimum'), data_range.get('maximum')), ('0.0', '1.0'))
        # XML construction happens before Nextflow publishes the actual track files.
        self.assertFalse(self.root.exists())

    def test_relative_resources_follow_session_host_port_and_prefix(self):
        resources = self.session().findall('./Resources/Resource')
        for base in ('http://127.0.0.1:8000/', 'http://localhost:9123/runs/family/'):
            session_url = base + 'igv/chr22/trio.xml'
            for resource in resources:
                relative = resource.attrib['path']
                self.assertEqual((urlsplit(relative).scheme, urlsplit(relative).netloc), ('', ''))
                self.assertFalse(relative.startswith('/'))
                resolved = urljoin(session_url, relative)
                expected = (self.root / 'igv/chr22' / unquote(relative)).resolve().relative_to(self.root.resolve())
                self.assertEqual(resolved, base + quote(expected.as_posix(), safe='/'))
                if relative.endswith(('.bam', '.bed.gz', '.vcf.gz')):
                    suffix = '.bai' if relative.endswith('.bam') else '.tbi'
                    self.assertEqual(urljoin(session_url, relative + suffix), resolved + suffix)
        annotations = [r.attrib['path'] for r in resources if 'allele-specific' in r.attrib['path']]
        self.assertEqual(annotations, [f'{uid}.allele-specific-cpgs.bed.gz' for uid in self.ids])

    def test_chromosomes_use_separate_directories_and_default_loci(self):
        for chrom in ('chr2', 'chr22'):
            session = self.session(chrom)
            self.assertEqual(session.get('locus'), chrom)
            session_url = f'http://localhost:8000/igv/{chrom}/trio.xml'
            for resource in session.findall('./Resources/Resource'):
                resolved = urljoin(session_url, resource.attrib['path'])
                if '/per_chrom_phased/' in resolved:
                    self.assertTrue(resolved.rsplit('/', 1)[1].startswith(chrom + '.'))
                else:
                    self.assertIn(f'/{chrom}/', resolved)

    def test_xml_and_urls_preserve_sample_ids_with_spaces_and_ampersands(self):
        self.ids = ['K & child', 'F', 'M']
        session = self.session()
        restored = ET.fromstring(ET.tostring(session))
        names = [r.attrib['name'] for r in restored.findall('./Resources/Resource')]
        self.assertIn('K & child (kid) model methylation pat', names)
        paths = [r.attrib['path'] for r in restored.findall('./Resources/Resource')]
        self.assertIn('K%20%26%20child.allele-specific-cpgs.bed.gz', paths)


if __name__ == '__main__':
    unittest.main()
