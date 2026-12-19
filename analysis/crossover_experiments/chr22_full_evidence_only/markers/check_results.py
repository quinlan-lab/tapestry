from compare import *
from pathlib import Path
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
p=Path('runs/2-evidence/evidence')
r=read(p/'junctions.tsv')
b=read('runs/1-split/split/junctions.tsv')
assert len(r)==len(b)==62
for x,y in zip(r,b):
    for k in ['event_id','position1','position2','informative_left','informative_right',
              'audit_left','audit_right','bracket_start','bracket_end']:
        assert x[k]==y[k]
    assert int(x['informative_left'])-1==int(x['bracket_start'])<int(x['bracket_end'])==int(x['informative_right'])
    assert int(x['informative_left'])<=int(x['position1'])<int(x['position2'])<=int(x['informative_right'])
    if x['selection']=='eligible':
        assert int(x['audit_left'])<=int(x['informative_left'])
        assert int(x['audit_right'])>=int(x['informative_right'])
    else:assert x['outcome']=='unresolved'
    for neighbor in r:
        if neighbor['parent']!=x['parent']:continue
        if int(neighbor['position2'])<=int(x['position1']):
            assert int(neighbor['position2'])<=int(x['audit_left'] or x['informative_left'])
        if int(neighbor['position1'])>=int(x['position2']):
            assert int(neighbor['position1'])>=int(x['audit_right'] or x['informative_right'])
print('PASS 62 matching pairs and uncertainty spans. All selections respect neighboring same-parent brackets.')
for x in read(p/'clusters.tsv'):
    parts=[z for z in read(p/'short-intervals.tsv') if z['left']==x['left'] and z['right']==x['right']]
    assert sum(int(z['end'])-int(z['start']) for z in parts)==int(x['raw_end'])-int(x['raw_start'])
print('PASS raw short gaps preserved including every widened portion.')
for x in r:
    if int(x['position1']) in (20959352,45101306,45229289):
        expected='continuity' if x['position1']=='45229289' else 'crossover'
        assert x['outcome']==expected
        hold=next(z for z in read('holdout.tsv') if z['event_id']==x['event_id'])
        print(x['event_id'],x['outcome'],hold['training'],hold['held_phase'])
print('PASS three primary control outcomes')
for role in LABELS:
    gaps=[z for z in read(p/'short-intervals.tsv') if z['parent']==role]
    print(role,'original short gap assigned and unassigned', [sum(int(z['loci']) for z in gaps if bool(z['local_label'])==a) for a in [True,False]])
