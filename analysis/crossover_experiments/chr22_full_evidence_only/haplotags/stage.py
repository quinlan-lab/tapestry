from pathlib import Path
import time
import pysam

def windows():
    # A midpoint in each of ten equal strata across the whole chromosome.
    for i in range(10):
        center=(2*i+1)*50818468//20
        yield i+1,center-5000,center+5000

if __name__=='__main__':
    from fetch import cache_bam
    start=time.monotonic()
    pysam.set_verbosity(0)
    for role in ('kid','dad','mom'):
        cache_bam(role,[lo+1 for _,lo,hi in windows()], width=10000)
    print('elapsed',time.monotonic()-start)
