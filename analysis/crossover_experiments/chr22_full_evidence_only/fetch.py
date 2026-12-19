import csv, io, struct, time, urllib.request, os, json
from pathlib import Path
import pysam
from compare import audit
from report_whatshap_crossovers import switches
base='http://127.0.0.1:8000/'
sizes={p:int(n) for s,n,p in list(csv.reader(open(os.environ.get('CHR22_INVENTORY', '../files.tsv')),delimiter='\t'))[1:] if s=='200'}
folder=Path('cache')
folder.mkdir(exist_ok=True)
def get(p,start,end):
    assert 0<=start<end<=sizes[p] and end-start<=8388608
    for trial in range(4):
        t=time.monotonic()
        try:
            req=urllib.request.Request(base+p,headers={'Range':f'bytes={start}-{end-1}'})
            with urllib.request.urlopen(req,timeout=60) as r:
                assert r.status==206 and r.headers['Content-Range']==f'bytes {start}-{end-1}/{sizes[p]}'
                b=r.read()
                assert len(b)==end-start
            with open('transfer.tsv','a') as f:
                print(p,start,end,len(b),time.monotonic()-t,sep='\t',file=f)
            return b
        except Exception:
            if trial==3: raise
            time.sleep(2)
def small(p):
    path=folder/Path(p).name
    if not path.exists():
        path.write_bytes(get(p,0,sizes[p]))
    assert path.stat().st_size==sizes[p]
    return path

def linear(idx,ref):
    f=io.BytesIO(idx.read_bytes())
    def num(): return struct.unpack('<I',f.read(4))[0]
    assert f.read(4)==b'BAI\1' and num()>ref>=0
    for i in range(ref+1):
        for _ in range(num()):
            num()
            f.seek(16*num(),1)
        n=num()
        arr=struct.unpack('<%dQ'%n,f.read(8*n))
    return arr

def cache_bam(role,positions):
    p=f'per_chrom_calling/chr22/haplotagged/{role}.haplotagged.bam'
    idx=small(p+'.bai')
    n=sizes[p]
    path=folder/Path(p).name
    meta=folder/(role+'.ranges.json')
    ranges=json.loads(meta.read_text()) if meta.exists() and path.exists() else []
    def fill(a,b):
        b=min(n,b)
        for x,y in sorted(ranges):
            if y<=a or x>=b:continue
            if x>a:fill(a,x)
            a=max(a,y)
        if a>=b:return
        with open(path,'r+b' if path.exists() else 'wb') as f:
            f.seek(a); f.write(get(p,a,b))
        ranges.append([a,b])
        meta.write_text(json.dumps(ranges))
    fill(0,131072); fill(n-28,n)
    with pysam.AlignmentFile(str(path)) as bam:
        offsets=linear(idx,bam.get_tid('chr22'))
    for j,pos in enumerate(positions):
        a=offsets[(pos-1)>>14]>>16
        assert a>0
        b=a+(1000000 if role=='kid' else 3000000)
        for attempt in range(16):
            fill(a,b)
            idx.touch()
            try:
                with pysam.AlignmentFile(str(path)) as bam:
                    count=sum(1 for r in bam.fetch('chr22',pos-1,pos))
                break
            except (OSError,ValueError) as e:
                if attempt==15:raise
                b+=2000000
        print(role,j+1,pos,count,sum(y-x for x,y in ranges),flush=True)
    idx.touch()
if __name__=='__main__':
    t=time.monotonic()
    for p in sizes:
        if ('/model/' in p and '.hap' in p) or 'chr22.phased.vcf.gz' in p or p.endswith(('chr22.crossovers.tsv','chr22.recombination.txt')):
            small(p)
    for name in ['chr22.crossovers.tsv','chr22.recombination.txt']:
        assert (folder/name).read_bytes()==Path('..',name).read_bytes()
    ped=Path(str(Path(__file__).resolve().parents[3] / 'hpc/trio/ceph1463.ped'))
    raw=audit.read_calls(folder/'chr22.crossovers.tsv',audit.families(ped))
    import compare
    with pysam.VariantFile(str(folder/'chr22.phased.vcf.gz')) as vcf:
        if not hasattr(compare, 'marker_pairs'):
            ready = [call for call, _, _ in audit.phase_candidates(vcf, raw, audit.Settings(), [], 2000, {})]
            keys = ('position1', 'position2')
        else:
            _, spans, _, markers = compare.phase_data(
                folder/'chr22.phased.vcf.gz', 'chr22', ('NA12879','NA12877','NA12878'))
            compare.marker_pairs.select(raw, spans, markers)
            ready = [call for call in raw if call['selection'] == 'eligible']
            keys = ('audit_left', 'audit_right')
    positions = sorted({call[key] for call in ready for key in keys})
    print('eligible',len(ready),'positions',len(positions),flush=True)
    pysam.set_verbosity(0)
    for role in ['kid','dad','mom']:cache_bam(role,positions)
    print('elapsed',time.monotonic()-t)
