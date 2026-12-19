from compare import *
from statistics import median
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
bench=read('benchmark.tsv')
timings=[]
for mode in MODES:
    for k in ['wall_s','cpu_s','peak_MiB','prepare_s','audit_s','model_load_s','map_s','cpg_s']:
        values=[float(r[k]) for r in bench if r['mode']==mode]
        timings.append(dict(mode=mode,metric=k,median=round(median(values),4),minimum=round(min(values),4),maximum=round(max(values),4)))
table(Path('times.tsv'),timings,list(timings[0]))
metrics=[]
regions=[]
frames={}
for mode,folder in [('split',Path('runs/1-split')),('evidence',Path('runs/2-evidence'))]:
    p=folder/mode
    intervals=read(p/'intervals.tsv')
    junctions=read(p/'junctions.tsv')
    print(mode,Counter(r['audit_status'] for r in junctions))
    print(Counter(r['reasons'] for r in junctions if not r['reasons'].startswith('FLAG') and ';' not in r['reasons']))
    frames[mode]={s:pl.read_csv(p/(s+'.cpg.tsv'),separator='\t',infer_schema_length=100000) for s in LABELS}
    for side,other in [('father','mother'),('mother','father')]:
        frame=frames[mode][side]
        opp=frames[mode][other]
        assert frame['start'].equals(opp['start'])
        assert frame.drop('clustered','linked_label','block').equals(frames['split'][side].drop('clustered','linked_label','block'))
        subset=[r for r in intervals if r['parent']==side]
        assert subset[0]['start']=='0' and subset[-1]['end']=='50818468'
        assert all(x['end']==y['start'] for x,y in zip(subset,subset[1:]))
        co=[r for r in junctions if r['parent']==side and r['outcome']=='crossover']
        matches=sum(round(float(r['concordance'])*int(r['markers'])) for r in subset if r['local_label'])
        total=sum(int(r['markers']) for r in subset if r['local_label'])
        extra=next(r for r in read(folder/'summary.tsv') if r['parent']==side)
        complete=0
        groups=defaultdict(list)
        for row in subset:
            if row['block']: groups[row['block']].append(row)
        for name,rows in groups.items():
            start,end=rows[0]['start'],rows[-1]['end']
            closed=any(c['bracket_end']==start for c in co) and any(c['bracket_start']==end for c in co)
            complete+=closed
            x=frame.filter(pl.col('block')==name)
            assert len({r['linked_label'] for r in rows if r['local_label']})==1
            regions.append(dict(mode=mode,parent=side,start=start,end=end,block=name,
                label=rows[0]['linked_label'],markers=sum(int(r['markers']) for r in rows),closed_by_calls=int(closed),model_loci=x.height,
                scored=x['delta_pp'].count(),positive=(x['delta_pp']>0).sum()))
        clusters=[c for c in read(p/'clusters.tsv') if c['parent']==side]
        metrics.append(dict(**extra,nonempty_pairs=sum(int(r['gap_bp'])>0 for r in clusters),
             complete_between_calls=complete,marker_matches=matches,marker_count=total,
             concordance=matches/total,positive=(frame['delta_pp']>0).sum(),
             both_scored=(frame['delta_pp'].is_not_null() & opp['delta_pp'].is_not_null()).sum(),
             positive_opposite_nonpositive=((frame['delta_pp']>0)&(opp['delta_pp']<=0)).sum()))
table(Path('metrics.tsv'),metrics,list(metrics[0]))
table(Path('blocks.tsv'),regions,list(regions[0]))
print('PASS all shared coordinates and scores identical, both maps partition chr22')
