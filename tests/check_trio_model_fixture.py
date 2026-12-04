"""Check scientific labels, unresolved spans, and indexes after the chr22 smoke run."""
import argparse
from pathlib import Path
from urllib.parse import unquote, urljoin
import xml.etree.ElementTree as ET
import polars as pl
import pyBigWig
import pysam

from get_meth_hap1_hap2 import read_meth_level


def check(results, docker_runtime=False):
    output = results / 'per_chrom_methylation/chr22'
    bed = output / 'trio.dna-methylation.all_cpgs.sorted.bed.gz'
    frame = pl.read_csv(bed, separator='\t', comment_prefix='##', infer_schema_length=None)
    assert not any(c.endswith('_count') for c in frame.columns)
    cpg_starts = frame['start_cpg']
    min_start, max_start = cpg_starts.min(), cpg_starts.max()
    assert isinstance(min_start, int) and isinstance(max_start, int), 'Expected integer CpG coordinates'
    assert 20499999 <= min_start <= max_start < 21500000
    assert cpg_starts.is_sorted()
    assert set(frame['paternal_haplotype'].drop_nulls()) == {'A', 'B'}
    assert set(frame['maternal_haplotype'].drop_nulls()) <= {'C', 'D'}
    assert frame.filter(pl.col('start_cpg') < 20959351)['paternal_haplotype'].drop_nulls().unique().to_list() == ['A']
    assert frame.filter(pl.col('start_cpg') >= 20961970)['paternal_haplotype'].drop_nulls().unique().to_list() == ['B']
    for side, labels in [('paternal', ('kid_pat', 'dad_A', 'dad_B')),
                         ('maternal', ('kid_mat', 'mom_C', 'mom_D'))]:
        unresolved = frame.filter(pl.col(f'{side}_haplotype').is_null())
        assert unresolved.height > 0
        for label in labels:
            assert unresolved[f'methylation_level_{label}_model'].null_count() == unresolved.height
        assert frame.filter(pl.col(f'{side}_haplotype').is_not_null()).height > 0
    early_span = ((20502762, 20503731, ('maternal',)) if docker_runtime else
                  (20502762, 20510653, ('paternal', 'maternal')))
    for start, end, sides in [early_span, (20959351, 20961970, ('paternal',))]:
        span = frame.filter(pl.col('start_cpg').is_between(start, end - 1))
        assert span.height > 0
        for side in sides:
            assert span[f'{side}_haplotype'].null_count() == span.height
    # Compare every resolved haplotype measurement with the corresponding caller BED.
    for role, labels in [('kid', ('kid_pat', 'kid_mat')), ('dad', ('dad_A', 'dad_B')),
                         ('mom', ('mom_C', 'mom_D'))]:
        for hap, label in enumerate(labels, 1):
            raw = read_meth_level(results / f'per_chrom_calling/chr22/model/{role}.hap{hap}.bed.gz', 'model')
            observed = frame.filter(pl.col(f'methylation_level_{label}_model').is_not_null())
            assert observed.height > 0, label
            joined = observed.join(raw, left_on=['#chrom', 'start_cpg'], right_on=['chromosome', 'start'])
            assert joined.height == observed.height
            assert joined[f'methylation_level_{label}_model'].equals(joined['methylation_level'])
    with pysam.TabixFile(str(bed)) as tabix:
        assert list(tabix.fetch('chr22', 20959351, 20961970))
    for model_bed in (results / 'per_chrom_calling/chr22/model').glob('*.bed.gz'):
        with pysam.TabixFile(str(model_bed)) as tabix:
            assert list(tabix.fetch('chr22'))
    tracks = list(output.glob('*.bw'))
    assert len(tracks) == 9
    for track in tracks:
        with pyBigWig.open(str(track)) as bw:
            assert 'chr22' in bw.chroms()
            assert bw.intervals('chr22')
    for bam in (results / 'per_chrom_calling/chr22/haplotagged').glob('*.bam'):
        with pysam.AlignmentFile(str(bam)) as reads:
            assert reads.has_index()
            tagged = [r for r in reads.fetch('chr22', 20500000, 21500000) if r.has_tag('HP')]
            assert tagged
    session_path = results / 'igv/chr22/trio.xml'
    assert {path.name for path in session_path.parent.iterdir()} == {
        'trio.xml', 'trio.display.vcf.gz', 'trio.display.vcf.gz.tbi',
        *(f'{uid}.allele-specific-cpgs.bed.gz{suffix}'
                      for uid in ('NA12879', 'NA12877', 'NA12878') for suffix in ('', '.tbi'))}
    sample_labels = {'NA12879': 'NA12879_kid', 'NA12877': 'NA12877_dad', 'NA12878': 'NA12878_mom'}
    with (pysam.VariantFile(str(results / 'per_chrom_phased/chr22.phased.vcf.gz')) as phased,
          pysam.VariantFile(str(session_path.with_name('trio.display.vcf.gz'))) as display):
        assert list(display.header.samples) == [sample_labels[uid] for uid in phased.header.samples]
        for original, relabeled in zip(phased.fetch('chr22'), display.fetch('chr22'), strict=True):
            assert str(original) == str(relabeled)
    session = ET.parse(session_path)
    assert session.getroot().get('locus') == 'chr22:20500000-21500000'
    resources = session.findall('./Resources/Resource')
    assert len(resources) == 21
    sequence_class = 'org.broad.igv.track.SequenceTrack'
    sequence_tracks = session.findall(f'./Panel[@name="DataPanel"]/Track[@clazz="{sequence_class}"]')
    assert [track.get('id') for track in sequence_tracks] == ['Reference sequence']
    assert {r.attrib['path'] for r in resources} == {
        track.attrib['id'] for track in session.findall('./Panel/Track')
        if track.get('clazz') not in ('org.broad.igv.sam.CoverageTrack', sequence_class)}
    for resource in resources:
        relative = resource.attrib['path']
        path = (session_path.parent / unquote(relative)).resolve()
        assert path.is_file(), path
        assert urljoin('http://127.0.0.1:9123/igv/chr22/trio.xml', relative).startswith(
            'http://127.0.0.1:9123/')
    for role, uid in [('kid', 'NA12879'), ('dad', 'NA12877'), ('mom', 'NA12878')]:
        annotation = results / 'igv' / 'chr22' / f'{uid}.allele-specific-cpgs.bed.gz'
        with pysam.TabixFile(str(annotation)) as tabix:
            rows = [row.split('\t') for row in tabix.fetch()]
        expected = frame.filter(pl.col(f'cpg_is_allele_specific_{role}')).select(
            '#chrom', 'start_cpg', 'end_cpg').rows()
        assert [(row[0], int(row[1]), int(row[2])) for row in rows] == expected
    assert len(list(output.glob('*.bed.gz'))) == 1, 'IGV annotations must publish under igv/'
    print('PASS: model labels, unresolved nulls, caller parity, nine BigWigs, indexes and IGV session/annotations')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    parser.add_argument('--docker-runtime', action='store_true',
                        help='Check the pinned Linux/Python 3.11 fixture baseline')
    args = parser.parse_args()
    check(args.results, args.docker_runtime)
