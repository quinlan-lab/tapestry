from compare import *
from statistics import median
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
results=[]
for method,path in [('previous','../stage3/benchmark.tsv'),('markers','benchmark.tsv'),('end_to_end','full.tsv')]:
    for mode in MODES:
        runs=[r for r in read(path) if r['mode']==mode]
        assert len(runs)==3
        for key in ('wall_s','cpu_s','peak_MiB','prepare_s','audit_s','map_s','model_load_s','cpg_s','retag_s','regenerate_s','overlay_s'):
            if key not in runs[0]:continue
            values=[float(r[key]) for r in runs]
            results.append(dict(series=method,mode=mode,metric=key,median=round(median(values),4),
                                minimum=round(min(values),4),maximum=round(max(values),4)))
table(Path('benchmark-comparison.tsv'),results,list(results[0]))
rows=[]
for method,path in [('previous','../stage3/metrics.tsv'),('markers','metrics.tsv'),('end_to_end','metrics.tsv')]:
    for r in read(path):
        if method=='end_to_end' and r['mode']=='evidence':
            role=r['parent']
            f=Path('full/2-evidence')
            frame=pl.read_csv(f/('correction' if role=='mother' else 'evidence')/(role+'.cpg.tsv'),separator='\t',infer_schema_length=100000)
            other=pl.read_csv(f/('correction/mother.cpg.tsv' if role=='father' else 'evidence/father.cpg.tsv'),separator='\t',infer_schema_length=100000)
            assert frame['start'].equals(other['start'])
            r.update(scored=frame['delta_pp'].count(),positive=(frame['delta_pp']>0).sum(),
                     both_scored=(frame['delta_pp'].is_not_null()&other['delta_pp'].is_not_null()).sum(),
                     positive_opposite_nonpositive=((frame['delta_pp']>0)&(other['delta_pp']<=0)).sum())
        rows.append(dict(series=method,**r))
table(Path('outcomes.tsv'),rows,list(rows[0]))
changes=read('correction/check/window.tsv')
pairs=[(float(r['old_delta_pp']),float(r['delta_pp'])) for r in changes if r['old_delta_pp'] and r['delta_pp']]
print('Positive to nonpositive',sum(a>0 and b<=0 for a,b in pairs),'Nonpositive to positive',sum(a<=0 and b>0 for a,b in pairs))
print('Median absolute shift', median(abs(x-y) for x,y in pairs))
