"""Measure parental anchor and sampled-window HP/VCF disagreements."""
import argparse
import csv, json
from collections import Counter,defaultdict
from pathlib import Path
import pysam
from compare import audit, table
from stage import windows
trio={'kid':'NA12879','dad':'NA12877','mom':'NA12878'}
qual=lambda r: not (r.flag & (4|256|512|1024|2048)) and r.mapping_quality>=20

def count(bam,lo,hi,sites):
    observations=defaultdict(dict)
    for r in bam.fetch('chr22',lo,hi):
        if not qual(r) or r.query_qualities is None or not r.query_sequence or not r.query_name:continue
        hp=r.get_tag('HP') if r.has_tag('HP') else 0
        for q,x in r.get_aligned_pairs(matches_only=True):
            if x not in sites or r.query_qualities[q]<20:continue
            base=r.query_sequence[q]
            if base not in 'ACGT':continue
            observations[x].setdefault(r.query_name,set()).add((hp,base))
    for x,alleles in sites.items():
        c=Counter()
        for values in observations[x].values():
            if len(values)!=1:
                c['ambiguous']+=1
                continue
            hp,base=next(iter(values))
            if hp not in (1,2):c['untagged']+=1
            elif base==alleles[hp-1]:c['agree']+=1
            elif base==alleles[2-hp]:c[f'opposite_hp{hp}']+=1
            else:c['other']+=1
        n=sum(c[k] for k in ['agree','opposite_hp1','opposite_hp2','other'])
        opposite=c['opposite_hp1']+c['opposite_hp2']
        yield dict(position=x+1,alleles='/'.join(alleles),tagged=n,agree=c['agree'],
                   opposite_hp1=c['opposite_hp1'],opposite_hp2=c['opposite_hp2'],
                   other=c['other'],untagged=c['untagged'],ambiguous=c['ambiguous'],
                   assessable=int(n>=10),strong=int(n>=10 and opposite/n>=.90
                   and min(c['opposite_hp1'],c['opposite_hp2'])>=3))

def markers(vcf,lo,hi,sample):
    sites={}
    duplicate=set()
    for rec in vcf.fetch('chr22',lo,hi):
        if not lo<=rec.start<hi:continue
        if rec.start in sites: duplicate.add(rec.start)
        gt=rec.samples[sample]
        if audit.snv(rec) and gt.phased and gt.get('PS') and gt['GT'] in ((0,1),(1,0)):
            sites[rec.start]=gt.alleles
    return {x:a for x,a in sites.items() if x not in duplicate}

def summaries(rows):
    n=sum(r['tagged'] for r in rows)
    mismatches=sum(r['tagged']-r['agree'] for r in rows)
    assess=[r for r in rows if r['assessable']]
    return dict(markers=len(rows),assessable=len(assess),tagged_observations=n,
                disagreements=mismatches,assessable_with_disagreement=sum(r['tagged']!=r['agree'] for r in assess),
                strong=sum(r['strong'] for r in assess))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("published", type=Path, help="stage3_markers directory")
    parser.add_argument("background_cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pilot", action="store_true", help="Reproduce the older preflagged subset")
    args = parser.parse_args()
    old = args.published
    with (old / 'runs/2-evidence/evidence/junctions.tsv').open() as handle:
        candidates = [r for r in csv.DictReader(handle, delimiter='\t') if
                      (('FLAG_PARENT_PHASE_DISAGREEMENT' in r['reasons'].split(';'))
                       if args.pilot else r['selection'] == 'eligible')]
    args.output.mkdir()
    with pysam.VariantFile(str(old/'cache/chr22.phased.vcf.gz')) as vcf:
        anchors=[]; all_candidates=[]; rows=[]; summaries_out=[]
        qc={r['event_id']:r for r in json.load(open(old/'runs/2-evidence/audit/filter.qc.json'))['calls']}
        for c in candidates:
            ID=c['event_id']; sample=c['parent_id']; role='mom' if sample==trio['mom'] else 'dad'
            with pysam.AlignmentFile(str(old/f'cache/{role}.haplotagged.bam')) as bam:
                local=[]
                for side in ('left','right'):
                    pos=int(c['audit_'+side])-1
                    sites=markers(vcf,pos,pos+1,sample)
                    assert len(sites)==1
                    local.extend(dict(event_id=ID,side=side,sample=role,**r) for r in count(bam,pos,pos+1,sites))
            anchors.extend(local)
            haps=qc[ID]['parent_haplotypes']; a,b=[h.split('-') for h in haps]
            pairs=qc[ID]['clean_primary_pair_counts'][sample]
            reciprocal=[pairs.get(a[0]+'-'+b[1],0),pairs.get(b[0]+'-'+a[1],0)]
            frac=sum(reciprocal)/sum(pairs.values()) if pairs else 0
            all_candidates.append(dict(event_id=ID,sample=role,**summaries(local),
                                paired_assessable=int(all(r['assessable'] for r in local)),
                                reciprocal_pairs=','.join(map(str,reciprocal)),reciprocal_fraction=frac,
                                reciprocal_supported=int(min(reciprocal)>=3 and frac>=.9)))
        for number,lo,hi in windows():
            for role,sample in trio.items():
                s=markers(vcf,lo,hi,sample)
                with pysam.AlignmentFile(args.background_cache/f'{role}.haplotagged.bam') as bam:
                    result=[dict(window=number,sample=role,**r) for r in count(bam,lo,hi,s)]
                rows.extend(result)
                summaries_out.append(dict(window=number,start=lo,end=hi,sample=role,**summaries(result)))
    for path, records in [('candidate-anchors.tsv', anchors), ('candidates.tsv', all_candidates),
                          ('sampled-markers.tsv', rows), ('sampled-windows.tsv', summaries_out)]:
        table(args.output / path, records, list(records[0]))


    parent_markers = {}
    for row in anchors:
        key = (row['sample'], row['position'])
        counts = {name: value for name, value in row.items() if name not in ('event_id', 'side')}
        if key in parent_markers and parent_markers[key] != counts:
            raise ValueError(f'Inconsistent counts for repeated marker {key}')
        parent_markers[key] = counts
    pooled = summaries(list(parent_markers.values()))
    candidate_disagreement = sum(bool(r['disagreements']) for r in all_candidates)
    print(f"Candidates with disagreement: {candidate_disagreement}/{len(all_candidates)}")
    print(f"Unique parent-marker observations: {pooled['disagreements']}/{pooled['tagged_observations']}")
    background = summaries(rows)
    assessable_windows = {r['window'] for r in rows if r['assessable']}
    print(f"Assessable background windows: {len(assessable_windows)}/{len(list(windows()))}")
    print(f"Background observations: {background['disagreements']}/{background['tagged_observations']}")


if __name__ == "__main__":
    main()
