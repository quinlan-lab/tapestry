"""Select map and molecule coordinates without looking at read support."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from itertools import groupby

from util.phase_sets import read_ps


@dataclass(frozen=True)
class Marker:
    pos: int  # 1-based
    label: int
    snv: bool


def collect(records, trio, snv):
    """Use unique biallelic sequence variants for transmission, SNVs for reads."""
    spans = defaultdict(dict)
    markers = {'father': [], 'mother': []}
    votes = defaultdict(list)
    for pos, group in groupby(records, key=lambda r: r.pos):
        variants = list(group)
        for rec in variants:
            gt, ps = {}, {}
            for sample in trio:
                call = rec.samples[sample]
                alleles = call.get('GT')
                if not alleles or len(alleles) != 2 or None in alleles:
                    continue
                if alleles[0] != alleles[1]:
                    phase = read_ps([call.get('PS')], 0)
                    if not call.phased or phase is None:
                        continue
                    ps[sample] = phase
                    spans[sample].setdefault(phase, [pos - 1, pos])[1] = pos
                gt[sample] = alleles
            child = trio[0]
            if (len(variants) != 1 or child not in gt or len(rec.alleles) != 2
                    or not set(rec.filter).issubset({'PASS'})
                    or any(set(a) - set('ACGT') for a in rec.alleles)):
                continue
            for i, role in enumerate(markers):
                parent = trio[i+1]
                if parent not in ps or gt[parent] not in ((0, 1), (1, 0)):
                    continue
                allele = gt[child][i]
                if allele not in gt[parent]:
                    continue
                is_snv = snv(rec)
                markers[role].append(Marker(pos, gt[parent].index(allele), is_snv))
                if is_snv:
                    votes[role].append((pos-1, allele, gt[parent][0], ps.get(child), ps[parent]))
    return spans, votes, markers


def phase_window(spans, sample, left, right):
    """Only a single unambiguous PS may span the search, including its interior."""
    ranges = list(spans[sample].values())
    hits = [(a+1, b) for a, b in ranges if a < right and b >= left]
    if len(hits) != 1 or hits[0][0] > left or hits[0][1] < right:
        return None
    lo, hi = hits[0]
    for a, b in ranges:
        if b < left:
            lo = max(lo, b+1)
        if a >= right:
            hi = min(hi, a)
    return lo, hi


def nearest(markers, positions, endpoint, bound, step):
    """Retain an informative endpoint. Never skip an intervening label change."""
    i = (bisect_left(positions, endpoint) if step == 1
         else bisect_right(positions, endpoint)-1)
    first = None
    while 0 <= i < len(markers):
        m = markers[i]
        if (m.pos - bound) * step > 0 or (first and first.label != m.label):
            break
        first = first or m
        if m.snv:
            return first, m
        i += step
    return first, None


def select(calls, spans, markers):
    for role, sites in markers.items():
        positions = [m.pos for m in sites]
        side = sorted((c for c in calls if c['parent'] == role), key=lambda c: c['position1'])
        for i, c in enumerate(side):
            left, right = c['position1'], c['position2']
            c.update(informative_left=None, informative_right=None, audit_left=None,
                     audit_right=None, selection='phase_boundary', boundary_source='original')
            windows = [phase_window(spans, c[key], left, right)
                       for key in ('#child_id', 'parent_id')]
            if not all(windows):
                continue
            lo = max(w[0] for w in windows)
            hi = min(w[1] for w in windows)
            if i:
                lo = max(lo, side[i-1]['position2'])
            if i+1 < len(side):
                hi = min(hi, side[i+1]['position1'])
            if lo > left or hi < right:
                c['selection'] = 'overlapping_candidates'
                continue
            a, x = nearest(sites, positions, left, lo, -1)
            b, y = nearest(sites, positions, right, hi, 1)
            c.update(informative_left=a.pos if a else None, informative_right=b.pos if b else None,
                     audit_left=x.pos if x else None, audit_right=y.pos if y else None)
            if not a or not b:
                c['selection'] = 'missing_informative_flank'
                continue
            c.update(bracket_start=a.pos-1, bracket_end=b.pos, boundary_source='informative')
            if a.label == b.label:
                c['selection'] = 'no_transmission_switch'
            elif not x or not y:
                c['selection'] = 'missing_audit_flank'
            else:
                c['selection'] = 'eligible'
