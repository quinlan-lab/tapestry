from fetch import *
t=time.monotonic()
pysam.set_verbosity(0)
# The target contains the entire span of reads crossing the informative bracket.
lo,hi=45206954,45248528
pad=25000
positions=list(range(lo-pad,hi+pad,8000))+[hi+pad]
cache_bam('mom',positions)
pysam.set_verbosity(3)
with pysam.AlignmentFile('cache/mom.haplotagged.bam') as b:
    with pysam.AlignmentFile('window.bam','wb',header=b.header) as out:
        for read in b.fetch('chr22',lo-pad,hi+pad):out.write(read)
pysam.index('window.bam')
print('elapsed_s',time.monotonic()-t)
