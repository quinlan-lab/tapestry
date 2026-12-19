import sys, time, resource, subprocess, json, csv, hashlib, os
from pathlib import Path
import compare
root=Path('full')
root.mkdir(exist_ok=True)
def execute(cmd,cwd=None):
    t=time.monotonic()
    p=subprocess.Popen(cmd,cwd=cwd)
    _,code,usage=os.wait4(p.pid,0)
    p.returncode=os.waitstatus_to_exitcode(code)
    if code:raise RuntimeError(code)
    return time.monotonic()-t,usage.ru_utime+usage.ru_stime,usage.ru_maxrss/1048576

guest="""import subprocess,resource,json
subprocess.run(['aligned_bam_to_cpg_scores','--bam','corrected.bam','--output-prefix','corrected','--threads','4','--min-coverage','10','--min-mapq','1','--pileup-mode','model'],check=True)
r=resource.getrusage(resource.RUSAGE_CHILDREN)
json.dump([r.ru_utime+r.ru_stime,r.ru_maxrss/1024],open('usage.json','w'))
"""
for i,mode in enumerate(['split','evidence']*3,1):
    out=root/f'{i}-{mode}'
    start=time.monotonic()
    steps=[execute([sys.executable,str(compare.HERE/'compare.py'),'--mode',mode,'--output',out,
         '--crossovers','cache/chr22.crossovers.tsv','--vcf','cache/chr22.phased.vcf.gz',
         '--ped',str(Path(__file__).resolve().parents[3] / 'hpc/trio/ceph1463.ped'),'--models','cache','--bams','cache','--min-coverage','5'])]
    cpu=peak=0
    if mode=='evidence':
        with (out/mode/'junctions.tsv').open() as f:
            assert [r['event_id'] for r in csv.DictReader(f,delimiter='\t') if r['outcome']=='continuity']==['NA12879:chr22:45229289-45229317:mother']
        dest=(out/'correction').resolve()
        steps.append(execute([sys.executable,str(Path(__file__).resolve().parent/'markers/correction/retag.py'),dest],'correction'))
        steps.append(execute(['docker','run','--pull=never','--rm','--network','none','--platform','linux/amd64',
             '-v',str(dest)+':/work','-w','/work','--entrypoint','python3','ghcr.io/quinlan-lab/tapestry:dev','-c',guest]))
        cpu,peak=json.loads((dest/'usage.json').read_text())
        steps.append(execute([sys.executable,str(Path(__file__).resolve().parent/'markers/correction/overlay.py'),dest,(out/mode).resolve()],'correction'))
    wall=time.monotonic()-start
    data=json.loads((out/'timing.json').read_text())
    data.update(data.pop(mode))
    row=dict(run=i,mode=mode,wall_s=wall,cpu_s=sum(x[1] for x in steps)+cpu,
             peak_MiB=max([peak]+[x[2] for x in steps]),**data)
    for k,j in [('retag_s',1),('regenerate_s',2),('overlay_s',3)]:row[k]=steps[j][0] if len(steps)>j else 0
    with open('full.tsv','a' if i!=1 else 'w') as f:
        w=csv.DictWriter(f,list(row),delimiter='\t')
        if i==1:w.writeheader()
        w.writerow(row)
    print(row,flush=True)
    for path in (out/mode).iterdir():
        with path.open('rb') as a, (Path('runs')/out.name/mode/path.name).open('rb') as b:
            assert hashlib.file_digest(a,'sha256').digest()==hashlib.file_digest(b,'sha256').digest()
    if mode=='evidence':
        with (dest/'mother.cpg.tsv').open('rb') as a, open('correction/check/mother.cpg.tsv','rb') as b:
            assert hashlib.file_digest(a,'sha256').digest()==hashlib.file_digest(b,'sha256').digest()
    print('PASS matching hashes',i)
