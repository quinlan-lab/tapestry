#!/usr/bin/env python3
"""Create chromosome-local IGV Desktop sessions from completed trio Nextflow outputs."""

import argparse
import csv
import gzip
import json
import logging
import re
from contextlib import ExitStack
from pathlib import Path
from urllib.parse import quote, urlsplit
import xml.etree.ElementTree as ET

import pysam


def trio_ids(ped: Path) -> list[str]:
    rows = [line.split() for line in ped.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith('#')]
    if len(rows) != 1 or len(rows[0]) != 6:
        raise ValueError('PED must contain exactly one six-column trio record')
    ids = rows[0][1:4]
    if len(set(ids)) != 3 or any(uid in ('0', '.', '..') or '/' in uid or '\\' in uid for uid in ids):
        raise ValueError('PED must name three distinct, non-missing sample IDs without path separators')
    return ids


def chromosome_key(chrom: str):
    return [int(part) if part.isdigit() else part for part in re.split(r'(\d+)', chrom)]


def require(path: Path, indexed: bool = False) -> Path:
    if not path.is_file():
        raise ValueError(f'Missing trio output: {path}')
    if indexed:
        suffix = '.bai' if path.suffix == '.bam' else '.tbi'
        if not Path(str(path) + suffix).is_file():
            raise ValueError(f'Missing trio output index: {path}{suffix}')
    return path


def allele_specific_beds(table: Path, destination: Path, chrom: str, ids: list[str]) -> list[Path]:
    """Stream existing flags to BED4, preserving the table's CG intervals and multiplicity."""
    paths = [destination / f'{chrom}.{uid}.allele-specific-cpgs.bed.gz' for uid in ids]
    with ExitStack() as stack:
        streams = [stack.enter_context(pysam.BGZFile(str(path), 'w', index=None)) for path in paths]
        source = stack.enter_context(gzip.open(table, 'rt'))
        reader = csv.DictReader((line for line in source if not line.startswith('##')), delimiter='\t')
        fields = reader.fieldnames or []
        columns = [f'cpg_is_allele_specific_{role}' for role in ('kid', 'dad', 'mom')]
        chrom_column = '#chrom' if '#chrom' in fields else 'chrom'
        if not {chrom_column, 'start', 'end', *columns}.issubset(fields):
            raise ValueError(f'Missing allele-specific CpG columns in {table}')
        for row in reader:
            if row[chrom_column] != chrom:
                raise ValueError(f'Unexpected chromosome in {table}: {row[chrom_column]}')
            for stream, uid, column in zip(streams, ids, columns):
                if row[column].lower() == 'true':
                    stream.write(f'{chrom}\t{row["start"]}\t{row["end"]}\t{uid} allele-specific CpG\n'.encode())
    for path in paths:
        pysam.tabix_index(str(path), preset='bed', force=True)
        logging.info('Wrote indexed allele-specific annotations: %s', path)
    return paths


def build_session(root: Path, chrom: str, ids: list[str], base_url: str,
                  locus: str | None = None, allele_beds: list[Path] | None = None) -> ET.ElementTree:
    methylation = root / 'per_chrom_methylation' / chrom
    qc = json.loads(require(methylation / 'trio.model.qc.json').read_text())
    session = ET.Element('Session', genome='hg38', locus=locus or qc['target'], version='8')
    resources = ET.SubElement(session, 'Resources')

    def track(panel, path, name, kind, color=None):
        require(path, indexed=kind in ('bam', 'vcf') or path.name.endswith('.bed.gz'))
        url = base_url.rstrip('/') + '/' + quote(path.relative_to(root).as_posix(), safe='/')
        ET.SubElement(resources, 'Resource', path=url, name=name, type=kind)
        classes = {'bam': 'org.broad.igv.sam.AlignmentTrack', 'vcf': 'org.broad.igv.variant.VariantTrack',
                   'bed': 'org.broad.igv.track.FeatureTrack', 'bigwig': 'org.broad.igv.track.DataSourceTrack'}
        item = ET.SubElement(panel, 'Track', id=url, name=name, clazz=classes[kind],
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

    panel = ET.SubElement(session, 'Panel', name='DataPanel', height='200')
    track(panel, root / 'per_chrom_phased' / f'{chrom}.phased.vcf.gz', 'Trio phased variants', 'vcf')
    track(panel, root / 'per_chrom_phased' / f'{chrom}.crossovers.bed', 'Crossover candidates', 'bed', '0,128,80')
    for i, (role, uid, labels) in enumerate(zip(('kid', 'dad', 'mom'), ids,
                                               (('pat', 'mat'), ('A', 'B'), ('C', 'D')))):
        panel = ET.SubElement(session, 'Panel', name=f'Panel_{role}', height='450')
        track(panel, root / 'per_chrom_model' / chrom / 'haplotagged' / f'{role}.haplotagged.bam',
              f'{uid} ({role}) haplotagged reads', 'bam')
        for label, color in zip(('combined', *labels), ('0,128,0', '0,0,255', '255,0,0')):
            track(panel, methylation / f'{uid}.dna-methylation.{label}.model.hg38.bw',
                  f'{uid} model methylation {label}', 'bigwig', color)
        if allele_beds:
            track(panel, allele_beds[i], f'{uid} allele-specific CpGs', 'bed', '128,0,128')
        if role == 'kid':
            for side in ('paternal', 'maternal'):
                maps = root / 'per_chrom_hap_maps' / chrom
                track(panel, maps / f'{uid}.hap-map-blocks.{side}.bed.gz', f'{side} haplotype map', 'bed')
                item = track(panel, maps / f'{uid}.bit-vector-sites-mismatches.{side}.vcf.gz',
                             f'{side} bit-vector mismatches', 'vcf')
                item.set('showGenotypes', 'false')
    ET.indent(session)
    return ET.ElementTree(session)


def run(args) -> list[Path]:
    root = args.data_dir.resolve()
    ids = trio_ids(args.ped)
    url = urlsplit(args.base_url)
    if url.scheme not in ('http', 'https') or not url.netloc or url.query or url.fragment:
        raise ValueError('--base-url must be an HTTP(S) root URL without query or fragment')
    if args.chromosomes:
        chromosomes = args.chromosomes.split(',')
    elif args.locus:
        chromosomes = [args.locus.split(':')[0]]
    else:
        chromosomes = sorted(
            (path.parent.name for path in (root / 'per_chrom_methylation').glob('*/trio.model.qc.json')),
            key=chromosome_key)
    if not chromosomes or len(set(chromosomes)) != len(chromosomes) or any(
            not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*', chrom) or chrom in ('.', '..')
            for chrom in chromosomes):
        raise ValueError('No completed trio chromosomes found, or invalid --chromosomes list')
    if args.locus and (len(chromosomes) != 1 or args.locus.split(':')[0] != chromosomes[0]):
        raise ValueError('--locus requires one matching chromosome')
    # Validate every selected chromosome before writing sessions or scanning CpG tables.
    for chrom in chromosomes:
        build_session(root, chrom, ids, args.base_url, args.locus)
        if args.allele_specific:
            require(root / 'per_chrom_methylation' / chrom / 'trio.dna-methylation.all_cpgs.sorted.bed.gz')
    destination = root / 'igv'
    destination.mkdir(exist_ok=True)
    sessions = []
    for chrom in chromosomes:
        beds = allele_specific_beds(
            root / 'per_chrom_methylation' / chrom / 'trio.dna-methylation.all_cpgs.sorted.bed.gz',
            destination, chrom, ids) if args.allele_specific else None
        session = build_session(root, chrom, ids, args.base_url, args.locus, beds)
        path = destination / f'trio.{chrom}.xml'
        session.write(path, encoding='UTF-8', xml_declaration=True)
        sessions.append(path)
        logging.info('Wrote IGV session: %s (%s)', path, args.base_url.rstrip('/') + '/igv/' + path.name)
    logging.info('Completed %d chromosome session(s)', len(sessions))
    return sessions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, required=True, help='Completed trio Nextflow --outdir')
    parser.add_argument('--ped', type=Path, required=True, help='Same one-record PED used for the run')
    parser.add_argument('--chromosomes', help='Comma-separated chromosomes; default: chromosome from --locus, otherwise discover completed outputs')
    parser.add_argument('--base-url', default='http://127.0.0.1:8000', help='HTTP root as reached by IGV on your laptop')
    parser.add_argument('--locus', help='Initial IGV locus; default: target from chromosome QC')
    parser.add_argument('--allele-specific', action='store_true', help='Stream final CpG flags into indexed annotation BEDs')
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    logging.info('Inputs: %s', vars(args))
    try:
        run(args)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
