from compare import *
import hashlib
from contextlib import ExitStack
from collections import Counter
from functools import lru_cache
trio=('NA12879','NA12877','NA12878')
raw=audit.read_calls(Path('cache/chr22.crossovers.tsv'),{trio[0]:trio[1:]})
vcf=pysam.VariantFile('cache/chr22.phased.vcf.gz')
bams={s:pysam.AlignmentFile(f'cache/{f}.haplotagged.bam') for s,f in zip(trio,('kid','dad','mom'))}
# Independently walk CIGAR operations to count high-quality spanning primary pairs.
def anchor_bases(r, coords):
    seq,qual=r.query_sequence,r.query_qualities
    x,y=r.reference_start,0
    bases={}
    if not seq or qual is None:return bases
    for op,n in r.cigartuples:
        if op in (0,7,8):
            for z in coords:
                if x<=z<x+n and qual[y+z-x]>=20 and seq[y+z-x] in 'ACGT':
                    bases[z]=seq[y+z-x]
        if op in (0,2,3,7,8):x+=n
        if op in (0,1,4,7,8):y+=n
        if x>coords[-1]:break
    return bases

def group(s,name):
    return hashlib.sha256((s+'|'+name).encode()).digest()[0] % 2
def spanning(s,l,r,part=None):
    coords=(l-1,r-1)
    pairs=defaultdict(set)
    observations=defaultdict(set)
    for pos in coords:
        for read in bams[s].fetch('chr22',pos,pos+1):
            name=read.query_name
            if read.flag & (4|256|512|1024) or read.mapping_quality<20: continue
            if part is not None and group(s,name)!=part:continue
            if pos==coords[1] and read.reference_start<=coords[0]:continue
            bases=anchor_bases(read,coords)
            for x,b in bases.items():observations[name,x].add(b)
            if not read.is_supplementary and len(bases)==2:
                pairs[name].add('-'.join(bases[x] for x in coords))
    return Counter(next(iter(v)) for k,v in pairs.items()
                   if len(v)==1 and all(len(observations[k,x])==1 for x in coords))

def check(haps,pairs):
    a,b=[x.split('-') for x in haps]
    opposite=[a[0]+'-'+b[1],b[0]+'-'+a[1]]
    result='insufficient'
    for typ,h in [('as_phased',haps),('reversed',opposite)]:
        if min(pairs[x] for x in h)>=3 and sum(pairs[x] for x in h)>=0.90*sum(pairs.values()):
            result=typ
    return result

controls=[]
for a,b,l,r,role in [(20959352,20961970,20959352,20961970,'father'),
                      (20959352,20961970,20958141,20961970,'father'),
                      (45101306,45102024,45101306,45102122,'mother'),
                      (45101306,45102024,45100575,45102306,'mother'),
                      (45229289,45229317,45229289,45229319,'mother'),
                      (45229289,45229317,45229262,45229319,'mother')]:
    i=int(role=='mother')
    p=trio[i+1]
    h=audit.predicted(vcf,p,'chr22',l,r)
    ch=audit.predicted(vcf,trio[0],'chr22',l,r)
    pairs=spanning(p,l,r)
    cp=spanning(trio[0],l,r)
    controls.append(dict(parent=role,raw_left=a,raw_right=b,left=l,right=r,phased='/'.join(h),
        parent_pairs=json.dumps(pairs),phase_check=check(h,pairs),transmitted=ch[i],
        child_pairs=json.dumps(cp),child_support=cp[ch[i]],child_total=sum(cp.values())))
table(Path('controls.tsv'),controls,list(controls[0]))
# Split the transmitting parent's molecules, keeping child and other parent's evidence fixed.
class Partition:
    def __init__(self,s):self.s=s
    def fetch(self,*args):
        return (r for r in bams[self.s].fetch(*args) if group(self.s,r.query_name)==0)
report=json.load(open('runs/2-evidence/audit/filter.qc.json'))
out=[]
for c in raw:
    x=next((r for r in report['calls'] if r['event_id']==c['event_id']),None)
    if x is None:continue
    if not x.get('anchors'):continue
    p=c['parent_id']
    left,right=x['position1'],x['position2']
    h=x['parent_haplotypes']
    ch=audit.predicted(vcf,trio[0],'chr22',left,right)
    sites,pairs=audit.evidence(Partition(p),p,'chr22',left,right,SETTINGS)
    data=audit.classify(c,sites+[s for s in x['anchors'] if s['sample']!=p],
        {**x['clean_primary_pair_counts'],p:pairs},h,ch,SETTINGS)
    independent=spanning(p,left,right,1)
    assert Counter(pairs)+independent==Counter(x['clean_primary_pair_counts'][p])
    out.append(dict(event_id=c['event_id'],left=left,right=right,all_reads=decide(x)[0],training=decide(data)[0],
        train_pairs=json.dumps(pairs),held_pairs=json.dumps(independent),
        held_phase=check(h,independent)))
table(Path('holdout.tsv'),out,list(out[0]))
print(Counter((r['all_reads'],r['training'],r['held_phase']) for r in out))
