from inventory import *
import pysam,tempfile,struct,gzip,io
sizes={p:int(n) for s,n,p in list(csv.reader(open('files.tsv'),delimiter='\t'))[1:] if s=='200'}
pos=35000000
def offset(data,ref):
 f=io.BytesIO(gzip.decompress(data) if data[:2]==b'\x1f\x8b' else data)
 def num():return struct.unpack('<I',f.read(4))[0]
 magic=f.read(4);count=num()
 if magic==b'TBI\1':
  f.read(24);ref=f.read(num()).split(b'\0').index(b'chr22')
 for i in range(ref+1):
  for _ in range(num()):num();f.seek(16*num(),1)
  n=num(); arr=struct.unpack('<%dQ'%n,f.read(8*n))
 return arr[pos>>14]>>16 if len(arr)>pos>>14 else 0
def test(p,d):
 bam=p.endswith('.bam');vcf=p.endswith('.vcf.gz')
 n=sizes[p];ip=p+('.bai' if bam else '.tbi');idx=get(ip,0,sizes[ip]-1)
 path=Path(d)/Path(p).name
 Path(d,Path(ip).name).write_bytes(idx)
 with path.open('wb') as f:
  f.write(get(p,0,min(n,131072)-1))
  if n>131072:
   f.seek(n-28);f.write(get(p,n-28,n-1))
 ref=0
 if bam:
  with pysam.AlignmentFile(str(path)) as h:
   ref=h.get_tid('chr22');sm={x.get('SM') for x in h.header.to_dict()['RG']}
   print('HEADER',p,sm,h.get_reference_length('chr22'))
 if n>131072:
  start=offset(idx,ref)
  with path.open('r+b') as f:
   f.seek(start);f.write(get(p,start,min(n,start+(6500000 if bam else 180000))-1))
 Path(d,Path(ip).name).touch()
 with (pysam.AlignmentFile if bam else pysam.VariantFile if vcf else pysam.TabixFile)(str(path)) as h:
  if vcf:print('HEADER',p,list(h.header.samples),h.header.contigs['chr22'].length,'PS' in h.header.formats)
  if '/model/' in p or 'all_cpgs' in p:print('FIELDS',p,h.header[-1][:350])
  rows=list(h.fetch('chr22',pos,pos+10000))
  print('PASS',p,len(rows),rows[0][:90] if rows and not bam and not vcf else '')
for p in sizes:
 if p.endswith(('.bam','.gz')) and ('/model/' in p or p.endswith('.bam') or 'phased.vcf' in p or 'hap-map-blocks' in p or 'bit-vector' in p or 'all_cpgs' in p):
  try:
   with tempfile.TemporaryDirectory() as d:test(p,d)
  except Exception as e:print('FAIL',p,repr(e))
