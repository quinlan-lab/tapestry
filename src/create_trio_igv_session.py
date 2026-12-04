"""Build IGV Desktop session XML for Nextflow trio publication."""

import os
from pathlib import Path
from urllib.parse import quote
import xml.etree.ElementTree as ET


def add_track(resources: ET.Element, panel: ET.Element, session_dir: Path,
              path: Path, name: str, kind: str, color: str | None = None) -> ET.Element:
    """Add a resource and styled track using a path relative to the session directory."""
    # Matching Resource paths and Track IDs let IGV restore styling after URL resolution.
    relative = quote(Path(os.path.relpath(path, session_dir)).as_posix(), safe='/')
    ET.SubElement(resources, 'Resource', path=relative, name=name, type=kind)
    classes = {'bam': 'org.broad.igv.sam.AlignmentTrack', 'vcf': 'org.broad.igv.variant.VariantTrack',
               'bed': 'org.broad.igv.track.FeatureTrack', 'bigwig': 'org.broad.igv.track.DataSourceTrack'}
    item = ET.SubElement(panel, 'Track', id=relative, name=name, clazz=classes[kind],
                         visible='true', displayMode='SQUISHED' if kind == 'bam' else 'EXPANDED')
    if color:
        item.set('color', color)
    if kind == 'bigwig':
        item.set('autoScale', 'false')
        item.set('renderer', 'BAR_CHART')
        item.set('height', '55')
        ET.SubElement(item, 'DataRange', baseline='0.0', minimum='0.0', maximum='1.0', type='LINEAR')
    if kind == 'bam':
        item.set('experimentType', 'THIRD_GEN')
        item.set('height', '150')
        ET.SubElement(item, 'RenderOptions', colorByTag='PS', colorOption='TAG', groupByOption='PHASE',
                      hideSmallIndels='true', smallIndelThreshold='100')
    return item


def build_session(root: Path, chrom: str, ids: list[str],
                  locus: str | None = None, allele_specific_cpg_beds: list[Path] | None = None) -> ET.ElementTree:
    """Build chromosome-specific IGV session XML with track names, styles, and paths.

    Track paths are relative to root/igv/CHROM/, where trio.xml is published.
    """
    methylation = root / 'per_chrom_methylation' / chrom
    session = ET.Element('Session', genome='hg38', locus=locus or chrom, version='8')
    resources = ET.SubElement(session, 'Resources')
    session_dir = root / 'igv' / chrom

    overview = ET.SubElement(session, 'Panel', name='DataPanel', height='250')
    # IGV restores the built-in reference track by its reserved ID.
    ET.SubElement(overview, 'Track', id='Reference sequence', name='Reference sequence',
                  clazz='org.broad.igv.track.SequenceTrack', visible='true')
    add_track(resources, overview, session_dir, session_dir / 'trio.display.vcf.gz',
              'Trio phased variants', 'vcf')
    add_track(resources, overview, session_dir, root / 'per_chrom_phased' / f'{chrom}.crossovers.bed',
              f'{ids[0]} (kid) crossover candidates', 'bed', '0,128,80')
    for i, (role, uid, labels) in enumerate(zip(('kid', 'dad', 'mom'), ids,
                                               (('pat', 'mat'), ('A', 'B'), ('C', 'D')))):
        panel = ET.SubElement(session, 'Panel', name=f'Panel_{role}', height='450')
        bam = root / 'per_chrom_calling' / chrom / 'haplotagged' / f'{role}.haplotagged.bam'
        reads = add_track(resources, panel, session_dir, bam, f'{uid} ({role}) haplotagged reads', 'bam')
        # IGV loads coverage from the BAM under a separate track ID.
        ET.SubElement(overview, 'Track', id=f"{reads.attrib['id']}_coverage", name=f'{role.title()} coverage',
                      clazz='org.broad.igv.sam.CoverageTrack', visible='true')
        for label, color in zip(('combined', *labels), ('0,128,0', '0,0,255', '255,0,0')):
            add_track(resources, panel, session_dir, methylation / f'{uid}.dna-methylation.{label}.model.hg38.bw',
                      f'{uid} ({role}) model methylation {label}', 'bigwig', color)
        if allele_specific_cpg_beds:
            item = add_track(resources, panel, session_dir, allele_specific_cpg_beds[i],
                             f'{uid} ({role}) allele-specific CpGs', 'bed', '128,0,128')
            item.set('showFeatureNames', 'false')
        if role == 'kid':
            for side in ('paternal', 'maternal'):
                maps = root / 'per_chrom_hap_maps' / chrom
                add_track(resources, panel, session_dir, maps / f'{uid}.hap-map-blocks.{side}.bed.gz',
                          f'{uid} (kid) {side} haplotype map', 'bed')
                item = add_track(
                    resources, panel, session_dir, maps / f'{uid}.bit-vector-sites-match-status.{side}.bed.gz',
                    f'{uid} (kid) {side} SNV matches and mismatches', 'bed',
                )
                item.set('showFeatureNames', 'false')
    ET.indent(session)
    return ET.ElementTree(session)
