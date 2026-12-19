"""Single-trio, single-contig comparison from the unfiltered WhatsHap TSV."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys
import time

import polars as pl
import pysam

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / 'src'
sys.path[:0] = [str(HERE.parent), str(SRC), str(SRC / 'util')]
import audit_whatshap_crossovers_by_reads as audit
from get_meth_hap1_hap2 import IndexedMethylationBed
from hap_map import extract_bit_vector
from report_whatshap_crossovers import DISTANCE_BP
import marker_pairs

LABELS = {'father': 'AB', 'mother': 'CD'}
MODES = ('split', 'evidence')
SETTINGS = audit.Settings()


def table(path, rows, fields):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n',
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def decide(result, settings=SETTINGS):
    """Evaluate the reciprocal parental phase using the same clean molecules."""
    if result['status'] == 'RETAIN_SUPPORTED':
        return 'crossover', {}
    reasons = set(result['reasons'].split(';'))
    if ('FLAG_PARENT_PHASE_DISAGREEMENT' not in reasons or
            reasons - {'FLAG_PARENT_PHASE_DISAGREEMENT', 'REVIEW_INSUFFICIENT_PARENT_SPANNING_READS'}):
        return 'unresolved', {}
    a, b = [h.split('-') for h in result['parent_haplotypes']]
    reverse = [a[0] + '-' + b[1], b[0] + '-' + a[1]]
    pairs = result['clean_primary_pair_counts'][result['parent_id']]
    counts = [pairs.get(h, 0) for h in reverse]
    fraction = sum(counts) / sum(pairs.values())
    supported = (result['child_transmitted_pattern'] in reverse
                 and min(counts) >= settings.min_parent_haplotype_reads
                 and fraction >= settings.min_parent_concordance)
    labels = LABELS[result['parent']]
    anchor_labels = labels if result['child_transmitted_pattern'] == reverse[0] else labels[::-1]
    return ('continuity' if supported else 'unresolved'), {
        'alternate_pairs': ','.join(reverse), 'alternate_counts': ','.join(map(str, counts)),
        'alternate_concordance': fraction,
        'anchor_labels': anchor_labels}



def phase_data(path, chrom, trio):
    """Collect PS extents and votes for each local parental label."""
    with pysam.VariantFile(str(path)) as vcf:
        length = vcf.header.contigs[chrom].length
        if not length or not set(trio).issubset(vcf.header.samples):
            raise ValueError('Require trio samples and a contig length')
        return length, *marker_pairs.collect(vcf.fetch(chrom), trio, audit.snv)


def audit_selected(raw, args, bams, out):
    selected = [dict(c, position1=c['audit_left'], position2=c['audit_right'])
                for c in raw if c['selection'] == 'eligible']
    path = out / 'audit-input.tsv'
    table(path, selected, audit.REQUIRED)
    report = audit.run(path, args.vcf, args.ped, bams, out / 'audit', SETTINGS)
    return {r['event_id']: r for r in report['calls']}, report['read_audited']


def local_segments(length, spans, markers, calls, trio, role):
    """Partition even unsupported sequence. Never choose among overlapping PSs."""
    parent = trio[1 if role == 'father' else 2]
    changes = defaultdict(list)
    bounds = {0, length}
    for sample in (trio[0], parent):
        for phase, (start, end) in spans[sample].items():
            changes[start].append((sample, phase, True))
            changes[end].append((sample, phase, False))
    bounds.update(changes)
    for call in calls:
        bounds.update([call['bracket_start'], call['bracket_end']])
    active = defaultdict(set)
    positions = [m[0] for m in markers]
    segments = []
    ordered = sorted(bounds)
    for start, end in zip(ordered, ordered[1:]):
        for sample, phase, add in changes[start]:
            (active[sample].add if add else active[sample].remove)(phase)
        kid_ps, par_ps = [next(iter(active[s])) if len(active[s]) == 1 else None
                          for s in (trio[0], parent)]
        covered = [c['event_id'] for c in calls
                   if c['bracket_start'] <= start < c['bracket_end']]
        selected = []
        if kid_ps and par_ps and not covered:
            selected = [m for m in markers[bisect_left(positions, start):bisect_left(positions, end)]
                        if m[3] in (None, kid_ps) and m[4] == par_ps]
        n = len(selected)
        differences = int((extract_bit_vector(m[1] for m in selected) !=
                           extract_bit_vector(m[2] for m in selected)).sum())
        label = LABELS[role][int(differences > n / 2)] if differences * 2 != n else ''
        status = ('bracket' if covered else 'no_unique_phase' if not kid_ps or not par_ps
                  else 'no_markers' if not n else 'tie' if not label else 'assigned')
        segments.append(dict(parent=role, status=status,
                             start=start, end=end, child_ps=kid_ps, parent_ps=par_ps,
                             events=','.join(covered), markers=n, local_label=label,
                             concordance=max(differences, n - differences) / n if n else None))
    return segments


def build_map(chrom, role, segments, calls):
    rows = [dict(s, chrom=chrom, clustered=0) for s in segments]
    by_end = {r['end']: r for r in rows}
    by_start = {r['start']: r for r in rows}
    unresolved = []
    for c in calls:
        left, right = by_end.get(c['bracket_start']), by_start.get(c['bracket_end'])
        if c['outcome'] == 'continuity':
            # A single translation is safe only between compatible local PS pairs.
            other = any(d is not c and d['bracket_start'] < c['bracket_end']
                        and d['bracket_end'] > c['bracket_start'] for d in calls)
            if (other or not left or not right or not left['local_label'] or not right['local_label']
                    or left['local_label'] + right['local_label'] != c['anchor_labels']
                    or any(left[k] != right[k] for k in ('child_ps', 'parent_ps'))
                    or by_start[c['bracket_start']]['end'] != c['bracket_end']):
                c.update(outcome='unresolved', guard='incompatible_local_flanks')
        # Every baseline bracket is an unadjudicated boundary.
        if c['outcome'] in ('unresolved', 'split'):
            unresolved.append(c)
    clusters = []
    for a, b in zip(unresolved, unresolved[1:]):
        start, end = a['bracket_end'], b['bracket_start']
        if end - start <= DISTANCE_BP:
            clusters.append(dict(chrom=chrom, parent=role, left=a['event_id'], right=b['event_id'],
                                 start=start, end=max(start, end), gap_bp=max(0, end-start),
                                 raw_start=a.get('position2', start),
                                 raw_end=max(a.get('position2', start), b.get('position1', end+1)-1)))
            for row in rows:
                if start <= row['start'] and row['end'] <= end:
                    row['clustered'] = 1

    bridges = {c['bracket_start'] for c in calls if c['outcome'] == 'continuity'}
    block = 0
    continuing = False
    flip = 0
    for row in rows:
        row.update(block='', orientation='', linked_label='')
        if row['start'] in bridges:
            row['block'] = f'{role}-{block}'
            continuing = True
            flip ^= 1
            continue
        if not row['local_label']:
            continuing = False
            continue
        if not continuing:
            block += 1
            flip = 0
        row.update(block=f'{role}-{block}', orientation=flip,
                   linked_label=LABELS[role][LABELS[role].index(row['local_label']) ^ flip])
        continuing = False
    return rows, clusters


def read_tracks(path, chrom):
    if not path:
        return []
    with path.open() as f:
        tracks = list(csv.DictReader(f, delimiter='\t'))
    for t in tracks:
        t['start'], t['end'] = int(t['start']), int(t['end'])
        if (t['chrom'] != chrom or not 0 <= t['start'] < t['end']
                or t['parent'] not in ('both', *LABELS) or not t['version'] or not t['track']):
            raise ValueError(f'Invalid diagnostic interval {t}')
    return tracks


def annotate(rows, tracks):
    for r in rows:
        start, end = ((r['bracket_start'], r['bracket_end']) if 'event_id' in r
                      else (r['start'], r['end']))
        r['diagnostics'] = ','.join(sorted({t['track'] for t in tracks
            if t['parent'] in ('both', r['parent']) and t['start'] < end and start < t['end']}))


def models(folder, chrom):
    merged = None
    for role, labels in [('kid', 'PM'), ('dad', 'AB'), ('mom', 'CD')]:
        for i, label in enumerate(labels, 1):
            with IndexedMethylationBed(folder / f'{role}.hap{i}.bed.gz', 'model') as bed:
                frame = bed.read_chromosome(chrom).select(
                    'start', pl.col('total_read_count').alias(label + '_cov'),
                    pl.col('methylation_level').alias(label + '_level'))
            if frame['start'].n_unique() != frame.height:
                raise ValueError(f'Duplicate CpG in {role} hap{i}')
            merged = frame if merged is None else merged.join(frame, on='start', how='full', coalesce=True)
    return merged.sort('start')


def score(frame, intervals, role, minimum):
    # Local labels address the unchanged within-sample HP model files.
    labels = LABELS[role]
    kid = 'P' if role == 'father' else 'M'
    mapping = pl.DataFrame(intervals, infer_schema_length=None).select(
        'chrom', 'parent', pl.col('start').alias('interval_start'), 'end', 'clustered',
        'block', 'local_label', 'linked_label')
    data = frame.join_asof(mapping, left_on='start', right_on='interval_start')
    if (data['start'] >= data['end']).any():
        raise ValueError('Model coordinate exceeds contig')
    columns = []
    for field in ('cov', 'level'):
        columns.extend([pl.col(f'{kid}_{field}').alias('child_' + field),
            pl.when(pl.col('local_label') == labels[0]).then(pl.col(f'{labels[0]}_{field}'))
              .when(pl.col('local_label') == labels[1]).then(pl.col(f'{labels[1]}_{field}'))
              .alias('parent_' + field)])
    data = data.select('chrom', 'start', 'parent', 'interval_start', 'block', 'clustered',
                       'local_label', 'linked_label', *columns)
    usable = pl.all_horizontal(*[
        (pl.col(s + '_cov') >= minimum) & pl.col(s + '_level').is_between(0, 1)
        for s in ('child', 'parent')])
    return data.with_columns(pl.when(usable).then(
        (pl.col('child_level') - pl.col('parent_level')) * 100).alias('delta_pp'))


def run(args):
    start = time.perf_counter()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    families = audit.families(args.ped)
    if len(families) != 1 or args.min_coverage < 1:
        raise ValueError('Require one trio and a positive minimum coverage')
    kid, parents = next(iter(families.items()))
    trio = (kid, *parents)
    raw = audit.read_calls(args.crossovers, families)
    chrom = args.chrom
    if any(c['chromosome'] != chrom for c in raw):
        raise ValueError('Use a single-contig candidate TSV')
    length, spans, votes, markers = phase_data(args.vcf, chrom, trio)
    if any(c['bracket_end'] > length for c in raw):
        raise ValueError('Bracket exceeds contig')
    marker_pairs.select(raw, spans, markers)
    tracks = read_tracks(args.diagnostics, chrom)
    table(out / 'diagnostics.tsv', tracks, ['chrom','start','end','track','version','sample','parent'])
    prepared = time.perf_counter()
    results, audited_count = {}, 0
    if args.mode != 'split':
        bams = {s: args.bams / f'{r}.haplotagged.bam' for s, r in zip(trio, ('kid','dad','mom'))}
        results, audited_count = audit_selected(raw, args, bams, out)
    audited = time.perf_counter()
    frame = models(args.models, chrom)
    loaded = time.perf_counter()
    timings = dict(prepare_s=prepared-start, audit_s=audited-prepared if args.mode != "split" else 0,
                   read_audited=audited_count,
                   bam_windows=6 * audited_count,
                   model_load_s=loaded-audited, min_coverage=args.min_coverage)
    summary = []
    for mode in MODES if args.mode == 'both' else [args.mode]:
        dest = out / mode
        dest.mkdir()
        begin = time.perf_counter()
        calls, maps, clusters = [], [], []
        for raw_call in raw:
            c = dict(raw_call, outcome='split', audit_status='not_run')
            if mode == 'evidence':
                if c['selection'] != 'eligible':
                    c.update(outcome='unresolved', audit_status='not_auditable', reasons=c['selection'])
                    calls.append(c)
                    continue
                result = results[c['event_id']]
                outcome, extra = decide(result)
                c.update(outcome=outcome, audit_status=result['status'], reasons=result['reasons'], **extra)
            calls.append(c)
        for role in LABELS:
            side = sorted((c for c in calls if c['parent'] == role), key=lambda c:c['bracket_start'])
            parts = local_segments(length, spans, votes[role], side, trio, role)
            rows, pairs = build_map(chrom, role, parts, side)
            maps.extend(rows)
            clusters.extend(pairs)
        annotate(calls, tracks)
        annotate(maps, tracks)
        fields = list(raw[0]) if raw else audit.REQUIRED + ['bracket_start','bracket_end','parent_id']
        table(dest / 'junctions.tsv', calls, fields + ['outcome','audit_status','reasons','guard',
              'alternate_pairs','alternate_counts','alternate_concordance','anchor_labels','diagnostics'])
        table(dest / 'intervals.tsv', maps, ['chrom','start','end','parent','child_ps','parent_ps',
              'block','orientation','status','local_label','linked_label','markers','concordance',
              'clustered','events','diagnostics'])
        table(dest / 'clusters.tsv', clusters, ['chrom','start','end','parent','left','right','gap_bp','raw_start','raw_end'])
        mapped = time.perf_counter()
        raw_gaps = []
        for role in LABELS:
            rows = [r for r in maps if r['parent'] == role]
            scored = score(frame, rows, role, args.min_coverage)
            scored.write_csv(dest / f'{role}.cpg.tsv', separator='\t')
            # Preserve short raw gaps even when informative boundaries meet.
            for pair in clusters:
                if pair['parent'] != role:
                    continue
                lo, hi = pair['raw_start'], pair['raw_end']
                for row in rows:
                    a, b = max(lo, row['start']), min(hi, row['end'])
                    if a >= b:
                        continue
                    loci = scored.filter((pl.col('start') >= a) & (pl.col('start') < b))
                    raw_gaps.append(dict(parent=role, chrom=chrom, start=a, end=b,
                                         left=pair['left'], right=pair['right'],
                                         status=row['status'], local_label=row['local_label'],
                                         markers=row['markers'], loci=loci.height,
                                         scored=loci['delta_pp'].count()))
            flagged = scored.filter(pl.col('clustered') == 1)
            counts = Counter(c['outcome'] for c in calls if c['parent'] == role)
            summary.append(dict(mode=mode, parent=role, **{k:counts[k] for k in
                ('split','crossover','continuity','unresolved')},
                blocks=len({r['block'] for r in rows if r['block']}),
                cluster_pairs=sum(p['parent']==role for p in clusters),
                loci=scored.height, assigned=(scored['local_label'] != '').sum(),
                clustered_assigned=(flagged['local_label'] != '').sum(),
                clustered_unassigned=(flagged['local_label'] == '').sum(),
                scored=scored.height-scored['delta_pp'].null_count(),
                clustered_scored=flagged.height-flagged['delta_pp'].null_count(),
                clustered_unscored=flagged['delta_pp'].null_count()))
        table(dest / 'short-intervals.tsv', raw_gaps, ['chrom','start','end','parent','left','right',
              'status','local_label','markers','loci','scored'])
        timings[mode] = dict(map_s=mapped-begin, cpg_s=time.perf_counter()-mapped)
    table(out / 'summary.tsv', summary, list(summary[0]))
    timings['elapsed_s'] = time.perf_counter()-start
    (out / 'timing.json').write_text(json.dumps(timings, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('crossovers','vcf','ped','models','output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    parser.add_argument('--bams', type=Path)
    parser.add_argument('--diagnostics', type=Path)
    parser.add_argument('--min-coverage', type=int, required=True)
    parser.add_argument('--chrom', default='chr22')
    parser.add_argument('--mode', choices=(*MODES, 'both'), default='both')
    args = parser.parse_args()
    if args.mode != 'split' and not args.bams:
        parser.error('--bams is required for the evidence audit')
    run(args)
