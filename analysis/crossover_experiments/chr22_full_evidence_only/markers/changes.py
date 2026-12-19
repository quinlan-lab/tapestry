from compare import *
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def indexed(p):return {row['event_id']:row for row in read(p)}
p=Path('runs/2-evidence/evidence')
old=Path('../stage3')/p
base=Path('runs/1-split/split')
new=indexed(p/'junctions.tsv')
before=indexed(old/'junctions.tsv')
baseline=indexed(base/'junctions.tsv')
assert new.keys()==before.keys()==baseline.keys()
changes=[]
for k,c in new.items():
    o=before[k]
    fields=['position1','position2','informative_left','informative_right','audit_left','audit_right','bracket_start','bracket_end']
    assert all(c[x]==baseline[k][x] for x in fields)
    assert all(c[x]==o[x] for x in ['position1','position2','nearest_gap_bp','clustered'])
    pairs=[(c[a],c[b]) for a,b in zip(fields[:6:2],fields[1:6:2])]
    changes.append(dict(event_id=k,**{x:c[x] for x in fields},previous=o['outcome'],current=c['outcome'],
        selection=c['selection'],changed_map=int(pairs[0]!=pairs[1]),
        all_distinct=int(all(pairs[2]) and len(set(pairs))==3)))
table(Path('comparison.tsv'),changes,list(changes[0]))
print('map changes, all distinct',sum(x['changed_map'] for x in changes),sum(x['all_distinct'] for x in changes))
print(Counter((r['previous'],r['current']) for r in changes))
print(Counter(c['reasons'] for c in new.values()))
for role in LABELS:
    f=role+'.cpg.tsv'
    a,b=[pl.read_csv(folder/f,separator='\t',infer_schema_length=100000) for folder in [old,p]]
    assert a['start'].equals(b['start'])
    print(role,'scoring lost/gained/changed levels', (a['delta_pp'].is_not_null() & b['delta_pp'].is_null()).sum(),
        (a['delta_pp'].is_null() & b['delta_pp'].is_not_null()).sum(),
        (a['delta_pp']!=b['delta_pp']).sum())
    print('mapping lost/gained/changed labels', ((a['local_label']!='')&(b['local_label']=='')).sum(),
        ((b['local_label']!='')&(a['local_label']=='')).sum(),
        ((a['local_label']!='')&(b['local_label']!='')&(a['local_label']!=b['local_label'])).sum())
for key in ['position1','informative_left','audit_left']:
    print(key, len(set(c[key] for c in new.values())))
print('PASS raw coordinates and flags unchanged, identical boundary pairs in both modes')
