import pysam,sys,subprocess,time
from pathlib import Path
t=time.monotonic()
dest=Path(sys.argv[1])
dest.mkdir()
vcf=Path('../cache/chr22.phased.vcf.gz')
corrected=dest/'corrected.vcf.gz'
with pysam.VariantFile(str(vcf)) as source, pysam.VariantFile(str(corrected),'wz',header=source.header) as out:
    for r in source.fetch('chr22',45000000,45500000):
        mom=r.samples['NA12878']
        if r.pos>=45229317 and mom.phased and mom.get('PS')==10595745:
            mom['GT']=mom['GT'][::-1]
            mom.phased=True
        out.write(r)
pysam.tabix_index(str(corrected),preset='vcf')
with pysam.AlignmentFile('window.bam') as b, pysam.AlignmentFile(str(dest/'stripped.bam'),'wb',header=b.header) as out:
    for r in b:
        assert 45000000<=r.reference_start<r.reference_end<=45500000
        for tag in ['HP','PS','PC']:
            if r.has_tag(tag):r.set_tag(tag,None)
        out.write(r)
pysam.index(str(dest/'stripped.bam'))
for name,path in [('original',vcf),('corrected',corrected)]:
    if name=='original' and len(sys.argv)<3:continue
    out=dest/(name+'.bam')
    subprocess.run([sys.executable,'-m','whatshap','haplotag','--reference',str(Path(__file__).resolve().parents[5]/'trio_dev_data/input/chr22.fa'),'--sample','NA12878','--output-threads','4','--output',str(out),str(path),str(dest/'stripped.bam')],check=True)
    pysam.index(str(out))
print('retag elapsed',time.monotonic()-t)
