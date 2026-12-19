#!/usr/bin/env python3
"""Screen trio crossover brackets by region, spacing, phased markers and reads."""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from dataclasses import asdict, dataclass
import gzip
import hashlib
import json
import logging
import math
from pathlib import Path
from typing import Any

import polars as pl
import pysam

from util.phase_sets import read_ps
from report_whatshap_crossovers import Bracket, nearest_gaps

LOG = logging.getLogger(__name__)
REQUIRED = ['event_id', '#child_id', 'parent', 'chromosome', 'position1', 'position2']
CALL_COLUMNS = [*REQUIRED, 'parent_id', 'status', 'reasons', 'max_anchor_conflict_fraction',
                'parent_haplotypes', 'parent_haplotype_read_counts', 'parent_phase_concordance',
                'child_transmitted_pattern', 'child_recombinant_reads',
                'bracket_start', 'bracket_end', 'nearest_gap_bp', 'segdup_overlap_bp',
                'blacklist_overlap_bp', 'child_phase_concordance']
SITE_COLUMNS = ['event_id', '#child_id', 'parent', 'chromosome', 'sample', 'position',
                'unique_reads', 'conflicting_reads', 'conflict_fraction']
OUTPUTS = ['calls.tsv', 'retained.tsv', 'flagged.tsv', 'unresolved.tsv',
           'anchor-evidence.tsv', 'filter.qc.json']
MASK_OUTPUT = 'segdup-mask.bed'


@dataclass(frozen=True)
class Settings:
    mapq: int = 20
    baseq: int = 20
    min_anchor_unique_reads: int = 10
    min_conflicting_reads: int = 3
    min_conflict_fraction: float = 0.20
    min_parent_haplotype_reads: int = 3
    min_parent_concordance: float = 0.90
    min_child_recombinant_reads: int = 3
    child_paternal_haplotype: int = 1
    min_child_concordance: float = 0.90

    def validate(self) -> None:
        for name in ('mapq', 'baseq'):
            if not 0 <= getattr(self, name) <= 255:
                raise ValueError(f'{name} must be between 0 and 255')
        for name in ('min_anchor_unique_reads', 'min_conflicting_reads',
                     'min_parent_haplotype_reads', 'min_child_recombinant_reads'):
            if getattr(self, name) < 1:
                raise ValueError(f'{name} must be positive')
        for name in ('min_conflict_fraction', 'min_parent_concordance', 'min_child_concordance'):
            value = getattr(self, name)
            if not math.isfinite(value) or not 0 < value <= 1:
                raise ValueError(f'{name} must be finite and in (0, 1]')
        if self.child_paternal_haplotype not in (1, 2):
            raise ValueError('child_paternal_haplotype must be 1 or 2')


def families(path: Path) -> dict[str, tuple[str, str]]:
    result = {}
    seen = set()
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        fields = line.split()
        if len(fields) != 6:
            raise ValueError('PED must have six columns')
        _, child, father, mother, _, _ = fields
        if child in seen:
            raise ValueError(f'Duplicate PED individual: {child}')
        seen.add(child)
        if father != '0' and mother != '0':
            if len({child, father, mother}) != 3:
                raise ValueError(f'Invalid trio for {child}')
            result[child] = (father, mother)
    if not result:
        raise ValueError('PED contains no complete trios')
    return result


def read_calls(path: Path, pedigree: dict[str, tuple[str, str]],
               inferred_child: str | None = None) -> list[dict[str, Any]]:
    frame = pl.read_csv(path, separator='\t', infer_schema=False)
    required = REQUIRED if inferred_child is None else [
        'chrom', 'left_block_end', 'right_block_start', 'side',
        'child_phase_set', 'parent_phase_set', 'haplotype_before', 'haplotype_after',
    ]
    if not set(required).issubset(frame.columns):
        raise ValueError(f'Crossover TSV requires columns: {required}')
    rows = frame.to_dicts()
    seen = set()
    for row in rows:
        if any(row[k] is None or not str(row[k]).strip() for k in required):
            raise ValueError('Crossover TSV contains missing required values')
        if inferred_child is not None:
            parent, labels = {'paternal': ('father', 'AB'), 'maternal': ('mother', 'CD')}[row['side']]
            before, after = row['haplotype_before'], row['haplotype_after']
            start, end = int(row['left_block_end']), int(row['right_block_start'])
            if start < 1 or end < start or {before, after} != set(labels):
                raise ValueError('Invalid inferred crossover boundaries or haplotype labels')
            row.update({'#child_id': inferred_child, 'chromosome': row['chrom'], 'parent': parent,
                        'event_id': f'{inferred_child}:{row["chrom"]}:{start}-{end}:{parent}:'
                                    f'{row["child_phase_set"]}:{row["parent_phase_set"]}',
                        'position1': start, 'position2': end + 1, 'bracket_start': start,
                        'bracket_end': end, 'flank_parent_indices': (labels.index(before), labels.index(after))})
        if row['event_id'] in seen:
            raise ValueError(f'Duplicate event_id: {row["event_id"]}')
        seen.add(row['event_id'])
        if row['#child_id'] not in pedigree or row['parent'] not in ('father', 'mother'):
            raise ValueError(f'Event {row["event_id"]}: unknown child or parent role')
        row['position1'], row['position2'] = int(row['position1']), int(row['position2'])
        if not 0 < row['position1'] < row['position2']:
            raise ValueError('Marker positions must be positive, one-based and increasing')
        if inferred_child is None:
            row.update(bracket_start=row['position1'] - 1, bracket_end=row['position2'])
        parent = pedigree[row['#child_id']][0 if row['parent'] == 'father' else 1]
        if row.get('parent_id') and row['parent_id'] != parent:
            raise ValueError(f'Event {row["event_id"]}: parent_id disagrees with PED')
        row['parent_id'] = parent
    return rows


@dataclass(frozen=True)
class BedMask:
    # Parallel arrays of sorted, disjoint BED interval starts and ends per contig.
    intervals: dict[str, tuple[list[int], list[int]]]

    @classmethod
    def read(cls, path: Path) -> BedMask:
        rows = defaultdict(list)
        opener = gzip.open if path.suffix in ('.gz', '.bgz') else open
        with opener(path, 'rt') as handle:
            for number, line in enumerate(handle, 1):
                fields = line.split()
                if not fields or fields[0].startswith('#') or fields[0] in ('track', 'browser'):
                    continue
                try:
                    chrom, start_text, end_text = fields[:3]
                    start, end = int(start_text), int(end_text)
                    if not 0 <= start < end:
                        raise ValueError('invalid BED interval')
                except ValueError as exc:
                    raise ValueError(f'{path}:{number}: expected a nonempty, zero-based BED interval') from exc
                rows[chrom].append((start, end))
        merged = {}
        for chrom, intervals in sorted(rows.items()):
            starts, ends = [], []
            for start, end in sorted(intervals):
                if ends and start <= ends[-1]:
                    ends[-1] = max(ends[-1], end)
                else:
                    starts.append(start)
                    ends.append(end)
            merged[chrom] = (starts, ends)
        if not merged:
            raise ValueError(f'{path}: mask contains no intervals')
        return cls(merged)

    def overlap(self, chrom: str, start: int, end: int) -> int:
        if chrom not in self.intervals:
            return 0
        starts, ends = self.intervals[chrom]
        i = bisect_right(ends, start)
        total = 0
        while i < len(starts) and starts[i] < end:
            total += min(end, ends[i]) - max(start, starts[i])
            i += 1
        return total

    def write(self, path: Path) -> None:
        with path.open('w') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            for chrom, (starts, ends) in self.intervals.items():
                writer.writerows((chrom, start, end) for start, end in zip(starts, ends))


def screen_calls(calls, segdup, blacklist, cluster_distance_bp):
    # Compute gaps on the original call set, before masking removes possible neighbors.
    brackets: list[Bracket] = [
        {'event_id': call['event_id'], '#child_id': call['#child_id'],
         'chromosome': call['chromosome'], 'parent': call['parent'],
         'position1': min(call['bracket_start'] + 1, call['bracket_end']),
         'position2': call['bracket_end']}
        for call in calls
    ] if cluster_distance_bp is not None else []
    gaps = nearest_gaps(brackets)
    passed, screened = [], {}
    for call in calls:
        chrom, start, end = (call[k] for k in ('chromosome', 'bracket_start', 'bracket_end'))
        # A point bracket is screened against the bases immediately on either side.
        if start == end:
            start, end = start - 1, end + 1
        gap = gaps.get(call['event_id'])
        dup_bp = segdup.overlap(chrom, start, end) if segdup else None
        blacklist_bp = blacklist.overlap(chrom, start, end) if blacklist else None
        call.update(nearest_gap_bp=gap, segdup_overlap_bp=dup_bp, blacklist_overlap_bp=blacklist_bp)
        reasons = []
        if dup_bp:
            reasons.append('FLAG_SEGMENTAL_DUPLICATION')
        if blacklist_bp:
            reasons.append('FLAG_BLACKLIST_REGION')
        if cluster_distance_bp is not None and gap is not None and gap <= cluster_distance_bp:
            reasons.append('FLAG_NEARBY_CROSSOVER')
        if reasons:
            screened[call['event_id']] = decision(call, 'FLAG_PRE_AUDIT', reasons)
        else:
            passed.append(call)
    return passed, screened


def decision(call, status, reasons):
    keys = (*REQUIRED, 'parent_id', 'bracket_start', 'bracket_end', 'nearest_gap_bp',
            'segdup_overlap_bp', 'blacklist_overlap_bp')
    row = {key: call.get(key) for key in keys}
    if 'flank_parent_indices' in call and not call.get('anchors_selected'):
        row.update(position1=None, position2=None)
    return {**row, 'status': status, 'reasons': ';'.join(reasons)}


def evidence(bam: pysam.AlignmentFile, sample: str, chrom: str, left: int, right: int,
             settings: Settings) -> tuple[list[dict[str, Any]], dict[str, int]]:
    observations: dict[int, dict[str, set[str]]] = {p: defaultdict(set) for p in (left, right)}
    primary_pairs: dict[str, set[str]] = defaultdict(set)
    # Fetch two marker windows only, even when the crossover bracket is huge.
    for index, pos in enumerate((left, right)):
        for read in bam.fetch(chrom, pos - 1, pos):
            if (read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail
                    or read.mapping_quality < settings.mapq):
                continue
            end = read.reference_end
            if end is None:
                continue
            name = read.query_name
            if name is None:
                raise ValueError(f'BAM for {sample} contains an alignment without a read name')
            if index and read.reference_start <= left - 1 < end:
                continue  # Already processed from the left marker window.
            sequence, qualities = read.query_sequence, read.query_qualities
            if sequence is None or qualities is None:
                continue
            bases = {r + 1: sequence[q] for q, r in read.get_aligned_pairs(matches_only=True)
                     if r is not None and q is not None and r + 1 in observations
                     and qualities[q] >= settings.baseq and sequence[q] in 'ACGT'}
            for p, base in bases.items():
                observations[p][name].add(base)
            if not read.is_supplementary and left in bases and right in bases:
                primary_pairs[name].add(bases[left] + '-' + bases[right])
    bad = {name for reads in observations.values() for name, bases in reads.items() if len(bases) > 1}
    sites = []
    for pos, reads in observations.items():
        count = len(reads)
        conflicts = sum(len(bases) > 1 for bases in reads.values())
        sites.append({'sample': sample, 'position': pos, 'unique_reads': count,
                      'conflicting_reads': conflicts,
                      'conflict_fraction': conflicts / count if count else None})
    pairs = Counter(next(iter(bases)) for name, bases in primary_pairs.items()
                    if len(bases) == 1 and name not in bad)
    return sites, dict(pairs)


def alignment_status(sites: list[dict[str, Any]], settings: Settings) -> str:
    if any(s['unique_reads'] >= settings.min_anchor_unique_reads
           and s['conflicting_reads'] >= settings.min_conflicting_reads
           and s['conflict_fraction'] >= settings.min_conflict_fraction for s in sites):
        return 'FLAG_ALIGNMENT_AMBIGUITY'
    if any(s['unique_reads'] < settings.min_anchor_unique_reads for s in sites):
        return 'REVIEW_LOW_COVERAGE'
    return 'CLEAN_ANCHORS'


def snv(record):
    return (record.ref in ('A', 'C', 'G', 'T') and record.alts is not None
            and len(record.alts) == 1 and record.alts[0] in ('A', 'C', 'G', 'T')
            and set(record.filter).issubset({'PASS'}))


def predicted(vcf: pysam.VariantFile, sample: str, chrom: str,
              left: int, right: int) -> list[str] | None:
    alleles = []
    phase_sets = set()
    for pos in (left, right):
        matches = [r for r in vcf.fetch(chrom, pos - 1, pos)
                   if r.pos == pos and snv(r)]
        if len(matches) != 1:
            return None
        record = matches[0]
        call = record.samples[sample]
        gt = call.get('GT')
        if gt is None or len(gt) != 2 or any(a not in (0, 1) for a in gt):
            return None
        if gt[0] != gt[1]:
            ps = read_ps([call.get('PS')], 0)
            if not call.phased or ps is None:
                return None
            phase_sets.add(ps)
        values = record.alleles
        if values is None:
            return None
        alleles.append([values[a] for a in gt])
    if len(phase_sets) > 1:
        return None
    return ['-'.join(pair[h] for pair in alleles) for h in (0, 1)]


def inferred_markers(vcf, call, settings, masks, flank_bp):
    chrom, start, end = (call[k] for k in ('chromosome', 'bracket_start', 'bracket_end'))
    child_index = settings.child_paternal_haplotype - 1
    if call['parent'] == 'mother':
        child_index = 1 - child_index
    boundary_markers = (start + 1, end) if end - start >= 2 else (None, None)
    sides = []
    for lo, hi, nearest, parent_index, boundary in (
        (max(0, start - flank_bp), start, max, call['flank_parent_indices'][0], boundary_markers[0]),
        (end, end + flank_bp, min, call['flank_parent_indices'][1], boundary_markers[1]),
    ):
        candidates = []
        exact = False
        # Hap-map gaps inherited from a WhatsHap bracket include its two SNVs.
        query_lo = min(lo, boundary - 1) if boundary is not None else lo
        query_hi = max(hi, boundary) if boundary is not None else hi
        for record in vcf.fetch(chrom, query_lo, query_hi):
            if not (lo < record.pos <= hi or record.pos == boundary) or not snv(record):
                continue
            parent, child = (record.samples[call[k]] for k in ('parent_id', '#child_id'))
            parent_gt, child_gt = parent.get('GT'), child.get('GT')
            if not parent.phased or parent_gt not in ((0, 1), (1, 0)):
                continue
            if read_ps([parent.get('PS')], 0) != call['parent_phase_set']:
                continue
            if child_gt is None or len(child_gt) != 2 or not set(child_gt) <= {0, 1}:
                continue
            if child_gt[0] != child_gt[1] and (
                not child.phased or read_ps([child.get('PS')], 0) != call['child_phase_set']
            ):
                continue
            if child_gt[child_index] != parent_gt[parent_index]:
                continue
            if any(mask.overlap(chrom, min(record.pos - 1, start), max(record.pos, end))
                   for mask in masks):
                continue
            if record.pos == boundary:
                exact = True
            else:
                candidates.append(record.pos)
        sides.append((exact, nearest(candidates, default=None)))
    if all(exact for exact, _ in sides):
        return boundary_markers
    flanks = [position for _, position in sides]
    return flanks if all(position is not None for position in flanks) else None


def transmitted_child(call, child_haps, settings):
    paternal_index = settings.child_paternal_haplotype - 1
    index = paternal_index if call['parent'] == 'father' else 1 - paternal_index
    return child_haps[index] if child_haps else None


def phase_reason(call, parent_haps, child_haps, settings):
    expected = transmitted_child(call, child_haps, settings)
    if (call.get('phase_status', 'not_requested') not in ('resolved', 'not_requested')
            or not parent_haps or len(set(parent_haps)) != 2 or not expected):
        return 'REVIEW_UNRESOLVED_PHASE'
    if any(a == b for a, b in zip(parent_haps[0].split('-'), parent_haps[1].split('-'))):
        return 'REVIEW_UNINFORMATIVE_PARENT_MARKERS'
    if expected in parent_haps:
        return 'REVIEW_NO_RECOMBINANT_PATTERN'
    return None


def classify(call: dict[str, Any], sites: list[dict[str, Any]], pairs: dict[str, dict[str, int]],
             parent_haps: list[str] | None, child_haps: list[str] | None,
             settings: Settings) -> dict[str, Any]:
    parent, child = call['parent_id'], call['#child_id']
    expected_child = transmitted_child(call, child_haps, settings)
    support = [pairs[parent].get(h, 0) for h in parent_haps] if parent_haps else None
    total = sum(pairs[parent].values())
    concordance = (sum(pairs[parent].get(h, 0) for h in set(parent_haps)) / total
                   if parent_haps and total else None)
    child_support = pairs[child].get(expected_child, 0) if expected_child else None
    child_total = sum(pairs[child].values())
    child_concordance = (sum(pairs[child].get(h, 0) for h in set(child_haps)) / child_total
                         if child_haps and child_total else None)
    reasons = []
    alignment = alignment_status(sites, settings)
    if alignment != 'CLEAN_ANCHORS':
        reasons.append(alignment)
    phase = phase_reason(call, parent_haps, child_haps, settings)
    if phase:
        reasons.append(phase)
    if support is None or min(support) < settings.min_parent_haplotype_reads:
        reasons.append('REVIEW_INSUFFICIENT_PARENT_SPANNING_READS')
    if (total >= 2 * settings.min_parent_haplotype_reads and concordance is not None
            and concordance < settings.min_parent_concordance):
        reasons.append('FLAG_PARENT_PHASE_DISAGREEMENT')
    if child_concordance is not None and child_concordance < settings.min_child_concordance:
        reasons.append('FLAG_CHILD_PHASE_DISAGREEMENT'
                       if child_total >= 2 * settings.min_child_recombinant_reads
                       else 'REVIEW_CHILD_PHASE_DISAGREEMENT')
    if child_support is None or child_support < settings.min_child_recombinant_reads:
        reasons.append('REVIEW_INSUFFICIENT_CHILD_SPANNING_READS')
    status = ('FLAG_READ_CONFLICT' if any(r.startswith('FLAG_') for r in reasons)
              else 'REVIEW_INSUFFICIENT_EVIDENCE' if reasons else 'RETAIN_SUPPORTED')
    return {**decision(call, status, reasons),
            'max_anchor_conflict_fraction': max((s['conflict_fraction'] or 0 for s in sites), default=0),
            'parent_haplotypes': parent_haps, 'parent_haplotype_read_counts': support,
            'parent_phase_concordance': concordance, 'child_transmitted_pattern': expected_child,
            'child_recombinant_reads': child_support, 'child_phase_concordance': child_concordance,
            'clean_primary_pair_counts': pairs, 'anchors': sites}


def write_table(path: Path, rows: list[dict[str, Any]], columns: list[str]) -> None:
    values = [{k: json.dumps(r.get(k)) if isinstance(r.get(k), (list, dict)) else r.get(k)
               for k in columns} for r in rows]
    frame = pl.DataFrame(values, strict=False) if values else pl.DataFrame(schema={k: pl.String for k in columns})
    frame.select(columns).write_csv(path, separator='\t')


def sha256(path: Path) -> str:
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def phase_candidates(vcf, calls, settings, masks, flank_bp, results):
    ready = []
    for call in calls:
        chrom, child, parent = (call[k] for k in ('chromosome', '#child_id', 'parent_id'))
        if chrom not in vcf.header.contigs:
            raise ValueError(f'Event {call["event_id"]}: contig {chrom} missing from VCF')
        if 'flank_parent_indices' in call:
            markers = inferred_markers(vcf, call, settings, masks, flank_bp)
            if markers is None:
                results[call['event_id']] = decision(call, 'REVIEW_INSUFFICIENT_EVIDENCE',
                                                     ['REVIEW_NO_CLEAN_FLANK_MARKERS'])
                continue
            call.update(position1=markers[0], position2=markers[1], anchors_selected=True)
        left, right = call['position1'], call['position2']
        parent_haps = predicted(vcf, parent, chrom, left, right)
        child_haps = predicted(vcf, child, chrom, left, right)
        # Reuse the audit's phase rules, without counting unqueried reads as missing.
        phase = phase_reason(call, parent_haps, child_haps, settings)
        if phase:
            results[call['event_id']] = {
                **decision(call, 'REVIEW_INSUFFICIENT_EVIDENCE', [phase]),
                'parent_haplotypes': parent_haps,
            }
            continue
        ready.append((call, parent_haps, child_haps))
    return ready


def run(crossovers: Path, phased_vcf: Path, ped: Path, bams: dict[str, Path],
        output_dir: Path, settings: Settings = Settings(), *,
        segdup_bed: Path | None = None, blacklist_bed: Path | None = None,
        cluster_distance_bp: int | None = None, inferred_child: str | None = None,
        flank_bp: int = 2000) -> dict[str, Any]:
    settings.validate()
    if cluster_distance_bp is not None and cluster_distance_bp < 0:
        raise ValueError('cluster_distance_bp must be nonnegative')
    if flank_bp < 1:
        raise ValueError('flank_bp must be positive')
    pedigree = families(ped)
    if inferred_child is not None and inferred_child not in pedigree:
        raise ValueError(f'Unknown inferred crossover child: {inferred_child}')
    calls = read_calls(crossovers, pedigree, inferred_child)
    tabular_inputs = [crossovers, ped, *(p for p in (segdup_bed, blacklist_bed) if p is not None)]
    inputs = [*tabular_inputs, phased_vcf, *bams.values()]
    outputs = [*OUTPUTS, MASK_OUTPUT] if segdup_bed else OUTPUTS
    if {p.resolve() for p in inputs} & {(output_dir / name).resolve() for name in outputs}:
        raise ValueError('Output path collides with an input file')
    segdup = BedMask.read(segdup_bed) if segdup_bed is not None else None
    blacklist = BedMask.read(blacklist_bed) if blacklist_bed is not None else None
    masks = [mask for mask in (segdup, blacklist) if mask is not None]
    pending, results = screen_calls(calls, segdup, blacklist, cluster_distance_bp)
    LOG.info('Inputs: crossovers=%s VCF=%s PED=%s BAMs=%s', crossovers, phased_vcf, ped, bams)
    LOG.info('%d candidates passed the region and spacing filters out of %d', len(pending), len(calls))
    site_rows = []
    with ExitStack() as stack:
        ready = []
        if pending:
            vcf = stack.enter_context(pysam.VariantFile(str(phased_vcf)))
            if vcf.index is None:
                raise ValueError('Phased VCF must have a readable index')
            phase_samples = {s for c in pending for s in (c['#child_id'], c['parent_id'])}
            if not phase_samples.issubset(vcf.header.samples):
                raise ValueError('Phased VCF is missing a selected pedigree member')
            ready = phase_candidates(vcf, pending, settings, masks, flank_bp, results)
        samples = sorted({s for c, _, _ in ready for s in (c['#child_id'], *pedigree[c['#child_id']])})
        if not set(samples).issubset(bams):
            raise ValueError(f'Missing BAM mappings: {sorted(set(samples) - set(bams))}')
        readers = {}
        for sample in samples:
            bam = stack.enter_context(pysam.AlignmentFile(str(bams[sample]), 'rb'))
            if not bam.has_index():
                raise ValueError(f'BAM for {sample} must have a readable index')
            names = {r['SM'] for r in bam.header.to_dict().get('RG', []) if 'SM' in r}
            if names and names != {sample}:
                raise ValueError(f'BAM read-group samples {names} disagree with mapping {sample}')
            readers[sample] = bam
        for call, parent_haps, child_haps in ready:
            chrom, left, right = call['chromosome'], call['position1'], call['position2']
            child = call['#child_id']
            trio = (child, *pedigree[child])
            if any(chrom not in readers[s].references for s in trio):
                raise ValueError(f'Event {call["event_id"]}: contig {chrom} missing from BAM')
            if any(right > readers[s].get_reference_length(chrom) for s in trio):
                raise ValueError(f'Event {call["event_id"]}: marker exceeds BAM contig length')
            sites, pairs = [], {}
            for sample in trio:
                ss, pp = evidence(readers[sample], sample, chrom, left, right, settings)
                sites.extend(ss)
                pairs[sample] = pp
                site_rows.extend({**{k: call[k] for k in ('event_id', '#child_id', 'parent', 'chromosome')},
                                  **s} for s in ss)
            results[call['event_id']] = classify(call, sites, pairs, parent_haps, child_haps, settings)
    ordered = [results[call['event_id']] for call in calls]
    if pending:
        tabular_inputs.append(phased_vcf)
    checksums = {str(p): sha256(p) for p in tabular_inputs}
    report = {'settings': asdict(settings), 'vcf_sha256': checksums.get(str(phased_vcf)), 'sample_ids': samples,
              'inputs_sha256': checksums, 'cluster_distance_bp': cluster_distance_bp,
              'inferred_child': inferred_child, 'flank_bp': flank_bp if inferred_child else None,
              'segdup_bed': str(segdup_bed) if segdup_bed else None,
              'blacklist_bed': str(blacklist_bed) if blacklist_bed else None,
              'passed_region_and_spacing': len(pending), 'read_audited': len(ready),
              'bam_metadata': {s: {'path': str(bams[s]), 'bytes': bams[s].stat().st_size,
                                    'mtime_ns': bams[s].stat().st_mtime_ns} for s in samples},
              'pysam_version': pysam.__version__, 'calls': ordered,
              'status_counts': dict(Counter(r['status'] for r in ordered)),
              'coordinates': 'Marker positions are one-based inclusive; bracket_start/end are BED coordinates.',
              'limitations': [
                  'Provisional thresholds developed on one chr22 family fixture, not independent calibration.',
                  'Assumes independent long-read molecules have unique read names within each sample BAM.',
                  'Child haplotypes must be oriented to parental origin as specified; HP tags are not support.',
                  'Both markers must lie in a single primary alignment for positive spanning support.',
                  'Insufficient or unresolved evidence is not a false call.',
                  'Masked regions can contain true crossovers and are excluded as low confidence.']}
    output_dir.mkdir(parents=True, exist_ok=True)
    if segdup is not None:
        segdup.write(output_dir / MASK_OUTPUT)
    write_table(output_dir / 'calls.tsv', ordered, CALL_COLUMNS)
    for name, statuses in [
        ('retained', {'RETAIN_SUPPORTED'}), ('flagged', {'FLAG_READ_CONFLICT', 'FLAG_PRE_AUDIT'}),
        ('unresolved', {'REVIEW_INSUFFICIENT_EVIDENCE'}),
    ]:
        write_table(output_dir / f'{name}.tsv', [r for r in ordered if r['status'] in statuses], CALL_COLUMNS)
    write_table(output_dir / 'anchor-evidence.tsv', site_rows, SITE_COLUMNS)
    (output_dir / 'filter.qc.json').write_text(json.dumps(report, indent=2) + '\n')
    LOG.info('Completed %d events: %s; outputs: %s', len(ordered), report['status_counts'], output_dir)
    return report


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--crossovers', type=Path, required=True, help='Parent-specific WhatsHap crossover TSV or inferred-crossovers.tsv')
    p.add_argument('--inferred-child', help='Child ID when screening inferred-crossovers.tsv from the haplotype map')
    p.add_argument('--flank-bp', type=int, default=2000, help='Maximum distance to seek phased marker pairs around an inferred bracket')
    p.add_argument('--phased-vcf', type=Path, required=True, help='Indexed VCF with oriented child haplotypes')
    p.add_argument('--ped', type=Path, required=True, help='Six-column pedigree; may contain multiple families')
    p.add_argument('--bam', nargs=2, action='append', default=[], metavar=('SAMPLE', 'PATH'), help='Repeat for each sample with a candidate eligible for a read audit')
    p.add_argument('--segdup-bed', type=Path, help='Assembly-matched BED or BED.gz of duplicated arms')
    p.add_argument('--blacklist-bed', type=Path, help='Assembly-matched BED or BED.gz of low-confidence regions')
    p.add_argument('--cluster-distance-bp', type=int, help='Flag brackets at most this many bases from another call in the same child and chromosome')
    p.add_argument('--output-dir', type=Path, required=True, help='Directory for evidence tables, classified subsets and QC')
    for flag, dest, default in [('--min-mapq', 'mapq', 20), ('--min-baseq', 'baseq', 20),
                                ('--min-anchor-reads', 'min_anchor_unique_reads', 10),
                                ('--min-conflicting-reads', 'min_conflicting_reads', 3),
                                ('--min-parent-haplotype-reads', 'min_parent_haplotype_reads', 3),
                                ('--min-child-recombinant-reads', 'min_child_recombinant_reads', 3)]:
        help_text = {
            'mapq': 'Minimum alignment mapping quality',
            'baseq': 'Minimum base quality at each marker',
            'min_anchor_unique_reads': 'Minimum unique molecules per marker in each trio member',
            'min_conflicting_reads': 'Minimum within-molecule conflicts to flag a marker',
            'min_parent_haplotype_reads': 'Minimum clean spanning molecules per parental haplotype',
            'min_child_recombinant_reads': 'Minimum child molecules supporting the recombinant pair',
        }[dest]
        p.add_argument(flag, dest=dest, type=int, default=default, help=help_text)
    p.add_argument('--min-conflict-fraction', type=float, default=0.20,
                   help='Minimum conflicting-molecule fraction to flag an adequately covered marker')
    p.add_argument('--min-parent-concordance', type=float, default=0.90,
                   help='Minimum fraction of clean parent pairs matching the predicted haplotypes')
    p.add_argument('--min-child-concordance', type=float, default=0.90,
                   help='Minimum fraction of clean child pairs matching either predicted child haplotype')
    p.add_argument('--child-paternal-haplotype', type=int, choices=(1, 2), default=1,
                   help='One-based GT allele index of the paternal child haplotype; the other is maternal')
    return p


def main() -> None:
    p = parser()
    args = p.parse_args()
    bams = {}
    for sample, path in args.bam:
        if sample in bams:
            p.error(f'Duplicate BAM mapping: {sample}')
        bams[sample] = Path(path)
    settings = Settings(**{k: getattr(args, k) for k in asdict(Settings())})
    try:
        run(args.crossovers, args.phased_vcf, args.ped, bams, args.output_dir, settings,
            segdup_bed=args.segdup_bed, blacklist_bed=args.blacklist_bed,
            cluster_distance_bp=args.cluster_distance_bp, inferred_child=args.inferred_child,
            flank_bp=args.flank_bp)
    except (ValueError, OSError, KeyError, pl.exceptions.PolarsError) as exc:
        p.exit(2, f'Error: {exc}\n')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    main()
