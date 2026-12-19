from pathlib import Path
import urllib.request as u, urllib.error,xml.etree.ElementTree as ET,csv,collections
from report_whatshap_crossovers import switches, nearest_gaps
base='http://127.0.0.1:8000/'
def get(p,a,b):
 with u.urlopen(u.Request(base+p,headers={'Range':f'bytes={a}-{b}'}),timeout=20) as r:
  assert r.status==206
  return r.read()
if __name__=='__main__':
 session='igv/chr22/trio.xml'
 xml=get(session,0,30000)
 Path('trio.xml').write_bytes(xml)
 paths=[session]+[u.urljoin(base+session,e.attrib['path'])[len(base):] for e in ET.fromstring(xml).findall('./Resources/Resource')]
 phase='per_chrom_phased/chr22.'
 maps='per_chrom_hap_maps/chr22/'
 meth='per_chrom_methylation/chr22/'
 paths+=[phase+x for x in ['phased.vcf.gz','recombination.txt','crossovers.tsv']]+[maps+x for x in ['paternal.hap-map.tsv','maternal.hap-map.tsv','merged-hap-map.tsv','inferred-crossovers.tsv']]+[meth+'trio.model.qc.json',meth+'trio.dna-methylation.all_cpgs.bed.gz']
 paths += [f'per_chrom_calling/chr22/model/{r}.{h}.bed.gz' for r in ['kid','dad','mom'] for h in ['hap1','hap2','combined']]
 paths+=['ceph1463.ped','trio.ped','per_chrom_phased/trio.ped','chr22.segdup.bed','hg38-blacklist.v2.bed.gz','chr22.low-coverage.bed','chr22.marker-deserts.bed','crossover-filter/whatshap/segdup-mask.bed']
 with open('files.tsv','w') as f:
  print('HTTP','bytes','results_relative_path',sep='\t',file=f)
  for p in dict.fromkeys(paths):
   for x in [p]+([p+'.bai'] if p.endswith('.bam') else [p+'.tbi'] if p.endswith('.gz') else []):
    try:
     with u.urlopen(u.Request(base+x,method='HEAD'),timeout=10) as r: n=int(r.headers['Content-Length'])
    except urllib.error.HTTPError as e:
     print(e.code,'',x,sep='\t',file=f);print(e.code,x);continue
    print(200,n,x,sep='\t',file=f)
    if x.endswith(('.tsv','.txt','.json')) and n<100000:
     Path(Path(x).name).write_bytes(get(x,0,n-1))
 calls=list(switches(Path('chr22.recombination.txt')))
 rows=list(csv.DictReader(open('chr22.crossovers.tsv'),delimiter='\t'))
 gaps=nearest_gaps(calls)
 assert collections.Counter(tuple(str(d[k]) for k in calls[0]) for d in calls)==collections.Counter(tuple(d[k] for k in calls[0]) for d in rows)
 assert all(d['#child_id']=='NA12879' and d['chromosome']=='chr22' and int(d['nearest_gap_bp'])==gaps[d['event_id']] and int(d['clustered'])==int(gaps[d['event_id']]<=10000) for d in rows)
 print('PASS raw records',len(Path('chr22.recombination.txt').read_text().splitlines())-1,'switches',len(rows),collections.Counter((r['parent'],r['clustered']) for r in rows))
 print(Path('trio.model.qc.json').read_text())
