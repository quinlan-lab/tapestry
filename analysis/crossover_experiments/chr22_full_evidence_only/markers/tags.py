# Diagnostic only. Existing read assignments never contribute to junction decisions.
from compare import *
data = []
with open('runs/2-evidence/evidence/junctions.tsv') as f:
    corrections=[r for r in csv.DictReader(f,delimiter='\t') if r['outcome']=='continuity']
with pysam.VariantFile('cache/chr22.phased.vcf.gz') as v:
    for c in corrections:
        role='mom' if c['parent']=='mother' else 'dad'
        with pysam.AlignmentFile(f'cache/{role}.haplotagged.bam') as bam:
            for side in ['audit_left','audit_right']:
                p=int(c[side])
                r=next(x for x in v.fetch('chr22',p-1,p) if x.pos==p and audit.snv(x))
                alleles=r.samples[c['parent_id']].alleles
                counts=Counter()
                for read in bam.fetch('chr22',p-1,p):
                    if read.flag & (4|256|512|1024|2048) or read.mapping_quality<20:continue
                    tag=read.get_tag('HP') if read.has_tag('HP') else 0
                    q=next((q for q,t in read.get_aligned_pairs(matches_only=True) if t==p-1),None)
                    if q is None or read.query_qualities is None or read.query_qualities[q]<20:continue
                    base=read.query_sequence[q]
                    label='untagged' if tag not in [1,2] else ('agrees' if alleles[tag-1]==base else 'disagrees')
                    counts[label]+=1
                data.append(dict(event_id=c['event_id'],side=side,position=p,**counts))
table(Path('tag-check.tsv'),data,['event_id','side','position','agrees','disagrees','untagged'])
