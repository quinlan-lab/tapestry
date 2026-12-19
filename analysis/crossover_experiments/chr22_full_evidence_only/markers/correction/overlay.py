"""Apply only reproduced, corrected mother calls overlapping the switch window."""
from compare import *
import sys
dest=Path(sys.argv[1])
run=Path(sys.argv[2])
lo,hi=45206954,45248528
def hp(r):
    return r.get_tag('HP') if r.has_tag('HP') else 0
def reads(p):
    with pysam.AlignmentFile(str(p)) as b:return list(b)
published=reads('window.bam')
original=reads('check/original.bam')
corrected=reads(dest/'corrected.bam')
assert len(published)==len(original)==len(corrected)
changes=[]
for a,b,c in zip(published,original,corrected):
    assert a.query_name==b.query_name==c.query_name and hp(a)==hp(b)
    left=a.reference_start<45229288 and hp(a)!=hp(c)
    right=a.reference_end>45229317 and hp(a)!=(3-hp(c) if hp(c) else 0)
    if left or right:
        assert lo<=a.reference_start and a.reference_end<=hi
        changes.append((left,right))
print('reads',len(published),'changed on left/right',len(changes),sum(a for a,b in changes),sum(b for a,b in changes))
def model(prefix,i):
    with pysam.TabixFile(f'{prefix}.hap{i}.bed.gz') as f:
        return {int(r.split()[1]):r for r in f.fetch('chr22',lo,hi)}
for i in [1,2]:
    assert model('../cache/mom',i)==model('check/original',i)
    assert model('check/original',i).keys()==model(dest/'corrected',i).keys()
# The left local D and right local C both correspond to HP2 in the corrected window.
corrected_model=model(dest/'corrected',2)
data=pl.read_csv(run/'mother.cpg.tsv',separator='\t',infer_schema_length=100000)
parent=pl.DataFrame([dict(start=k,new_cov=int(line.split()[5]),new_level=float(line.split()[3])/100)
                     for k,line in corrected_model.items()])
selected=data.filter(pl.col('start').is_between(lo,hi-1) & (pl.col('local_label')!=''))
assert set(selected['local_label'])=={'C','D'} and set(selected['linked_label'])=={'D'}
assert set(selected['block'])=={'mother-24'}
frame=data.join(parent,on='start',how='left',maintain_order='left')
use=(pl.col('new_cov').is_not_null() & (pl.col('local_label')!=''))
frame=frame.with_columns(pl.when(use).then(pl.col('new_'+field)).otherwise(pl.col('parent_'+field)).alias('parent_'+field) for field in ('level','cov'))
ok=pl.all_horizontal(*[(pl.col(s+'_cov')>=5)&pl.col(s+'_level').is_between(0,1) for s in ('child','parent')])
frame=frame.with_columns(pl.when(ok).then((pl.col('child_level')-pl.col('parent_level'))*100).alias('delta_pp'))
assert frame.height==data.height
frame.drop('new_cov','new_level').write_csv(dest/'mother.cpg.tsv',separator='\t')
diff=frame.with_columns(data['delta_pp'].alias('old_delta_pp'),data['parent_cov'].alias('old_cov'),
                        data['parent_level'].alias('old_level')).filter(pl.col('new_cov').is_not_null())
diff.write_csv(dest/'window.tsv',separator='\t')
print('parental level changes', (diff['parent_level']!=diff['old_level']).sum(),
      'scored before/after',diff['old_delta_pp'].count(),diff['delta_pp'].count(),
      'common changed', (diff['old_delta_pp']!=diff['delta_pp']).sum(),
      'lost', (diff['old_delta_pp'].is_not_null()&diff['delta_pp'].is_null()).sum(),
      'gained', (diff['old_delta_pp'].is_null()&diff['delta_pp'].is_not_null()).sum())
other=pl.read_csv(run/'father.cpg.tsv',separator='\t',infer_schema_length=100000)
assert frame['start'].equals(other['start'])
print('scored',frame['delta_pp'].count(),'positive',(frame['delta_pp']>0).sum(),
      'jointly scored',(frame['delta_pp'].is_not_null()&other['delta_pp'].is_not_null()).sum(),
      'positive maternal alone', ((frame['delta_pp']>0)&(other['delta_pp']<=0)).sum(),
      'positive paternal alone', ((other['delta_pp']>0)&(frame['delta_pp']<=0)).sum())
