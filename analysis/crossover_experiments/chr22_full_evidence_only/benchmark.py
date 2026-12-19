import sys, time, resource, subprocess, json, csv, hashlib
from pathlib import Path
import compare
root=Path('runs')
root.mkdir(exist_ok=True)
for i,mode in enumerate(['split','evidence']*3,1):
    out=root/f'{i}-{mode}'
    cmd=[sys.executable,str(compare.HERE/'compare.py'),'--mode',mode,'--output',out,
         '--crossovers','cache/chr22.crossovers.tsv','--vcf','cache/chr22.phased.vcf.gz',
         '--ped',str(Path(__file__).resolve().parents[3] / 'hpc/trio/ceph1463.ped'),'--models','cache','--bams','cache','--min-coverage','5']
    t=time.monotonic()
    p=subprocess.Popen(cmd)
    _,code,usage=__import__('os').wait4(p.pid,0)
    p.returncode=__import__('os').waitstatus_to_exitcode(code)
    wall=time.monotonic()-t
    if code:raise RuntimeError(code)
    data=json.loads((out/'timing.json').read_text())
    data.update(data.pop(mode))
    row=dict(run=i,mode=mode,wall_s=wall,cpu_s=usage.ru_utime+usage.ru_stime,
             peak_MiB=usage.ru_maxrss/1048576,**data)
    with open('benchmark.tsv','a' if i!=1 else 'w') as f:
        w=csv.DictWriter(f,list(row),delimiter='\t')
        if i==1:w.writeheader()
        w.writerow(row)
    print(row,flush=True)
for mode in ['split','evidence']:
    folders=sorted(root.glob('*-'+mode))
    for path in (folders[0]/mode).iterdir():
        hashes=set()
        for f in folders:
            with (f/mode/path.name).open('rb') as h:
                hashes.add(hashlib.file_digest(h,'sha256').hexdigest())
        print(mode,path.name,hashes)
        assert len(hashes)==1
