from pathlib import Path
import csv
import json
from html import escape
from collections import Counter

out = Path.cwd()
with (out/'snapshot-index.tsv').open() as f:
    rows = list(csv.DictReader(f,delimiter='\t'))
with (out.parent/'chr22.crossovers.tsv').open() as f:
    raw = {r['event_id']:r for r in csv.DictReader(f,delimiter='\t')}

def pair(left, right):
    return '–'.join(f'{int(p):,}' if p else '—' for p in (left,right))

notes = {
    'REVIEW_LOW_COVERAGE':'low anchor coverage',
    'REVIEW_INSUFFICIENT_PARENT_SPANNING_READS':'too few spanning molecules matching at least one VCF-predicted parental allele pair',
    'FLAG_PARENT_PHASE_DISAGREEMENT':'parental reads disagree with the VCF phase',
    'FLAG_CHILD_PHASE_DISAGREEMENT':'child reads disagree with the VCF phase',
    'REVIEW_CHILD_PHASE_DISAGREEMENT':'child phase disagreement at limited coverage',
    'REVIEW_INSUFFICIENT_CHILD_SPANNING_READS':'too few child reads with the predicted transmitted pair',
    'FLAG_ALIGNMENT_AMBIGUITY':'conflicting alignment evidence',
}
def interpretation(r):
    if r['event_id'] == 'NA12879:chr22:10707534-10709579:mother':
        return ('Unresolved due to allele-pair disagreement. At audit SNVs 10,706,416 and '
                '10,709,579, the VCF predicts maternal pairs T–T and G–G. Among 241 '
                'qualifying maternal molecules spanning both markers, 95 carried T–T, '
                '146 carried G–T and zero carried G–G. At the right SNV alone, 266 '
                'quality-filtered primary maternal alignments carried G. Of these, 209 '
                'aligned with a deletion over the left SNV and 57 started after it. '
                'This makes the two-marker count selective for right-anchor T. '
                'The image groups reads by their '
                'published HP tags. Those groups do not count the allele pairs at the two '
                'orange audit markers. None of the 72 qualifying child molecules carried '
                'the predicted transmitted pair T–G.')
    if r['current_outcome']=='crossover':
        note = 'The audit supported a crossover at this bracket.'
        if r['held_out_parent_phase']=='as_phased':
            note += ' The held-out parental subset supported the VCF phase.'
        else:
            note += ' The held-out parental subset had insufficient support.'
    elif r['current_outcome']=='continuity':
        note = ('The audit supported a maternal phase-label switch. Reciprocal maternal pairs had '
                '28 and 22 spanning reads. The held-out subset also supported reversed phase. '
                'The maternal model tracks shown here are the original published versions.')
    elif r['audited']=='0':
        side = 'left' if not r['read_audit_left'] else 'right'
        if not r['read_audit_left'] and not r['read_audit_right']:
            side = 'left or right'
        note = f'Unresolved. No compatible {side} audit SNV within the permitted flank search.'
    else:
        why = [notes.get(x,x.replace('_',' ').lower()) for x in r['audit_reasons'].split(';') if x]
        note = 'Unresolved. The audit found ' + ', '.join(why) + '.'
        if r['held_out_parent_phase']=='as_phased':
            note += ' The held-out parental subset alone supported the VCF phase.'
    if r['audited']=='1':
        if r['current_outcome']!='continuity':
            a,b = json.loads(r['parental_phased_pair_read_counts'])
            note += f' The two VCF parental patterns had {a} and {b} spanning reads.'
        note += f" The predicted child pair had {r['child_transmitted_pair_reads']} spanning reads."
    gap = raw[r['event_id']]['nearest_gap_bp']
    if raw[r['event_id']]['clustered']=='1' and gap:
        distance = int(gap)
        note += (f' The nearest raw candidate is {distance:,} bp away.' if distance
                 else ' The raw bracket shares an anchor with or overlaps a neighboring candidate.')
    if r['original_left'] in ('18737667','18738519'):
        note += ' The two paternal brackets around 18.74 Mb are 754 bp apart. The intervening tract has one informative marker.'
    return note

fields = [(k,interpretation(k)) for k in rows]
with (out/'interpretations.tsv').open('w') as f:
    writer = csv.writer(f,delimiter='\t')
    writer.writerow(['event_id','snapshot','view','outcome','interpretation'])
    writer.writerows((r['event_id'],r['image'],r['view'],r['current_outcome'],note) for r,note in fields)
parts = []
for r,note in fields:
    n = r['image'].split('_',1)[0]
    state = {'continuity':'Phase switch','crossover':'Supported crossover','unresolved':'Unresolved'}[r['current_outcome']]
    src = 'images/'+r['image']
    anchor = pair(r['original_left'],r['original_right'])
    info = pair(r['informative_left'],r['informative_right'])
    audit = pair(r['read_audit_left'],r['read_audit_right'])
    charts = ''.join(f'<a href="{p.relative_to(out).as_posix()}">{label}</a> ' for label,p in
                     [(side.title()+' anchor detail',out/'images'/f"{r['image'][:-4]}_{side}.png")
                      for side in ('left','right')] if p.exists())
    parts.append(f'''<section id="candidate-{n}" class="{r['current_outcome']}">
<h2>{n} · {r['parent'].title()} · chr22:{anchor}</h2>
<p><strong>{state}</strong> · {escape(r['view'])}</p>
<p>{escape(note)}</p>
<p>WhatsHap {anchor} · Informative {info} · Audit {audit}</p>
<p>{charts}</p>
<a href="{src}"><img loading="lazy" src="{src}" alt="IGV view for {escape(r['event_id'])}"></a>
</section>''')
page = '''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>WhatsHap candidates on chr22</title>
<style>
body{font:16px/1.45 system-ui,sans-serif;margin:32px auto;padding:0 20px;max-width:1500px;color:#202632;background:#f4f6f9}
a{color:#214982} h2{font-size:1.15rem} img{width:100%;display:block;border:1px solid #d6dbe4}
section{background:white;margin:20px 0;padding:16px;border-left:4px solid #8a95a6}
section.crossover{border-color:#257645}section.continuity{border-color:#7553a1}
nav{display:flex;flex-wrap:wrap;gap:.4rem} nav a{padding:.25em;background:white}
</style>
<h1>WhatsHap candidates on chr22</h1>
<p>62 parent-specific predictions, including 7 read-supported crossovers, 1 supported phase switch and 54 unresolved candidates. Coordinates are 1-based. Click a snapshot for the full-size PNG.</p>
<p>Views use the child and transmitting parent from the published trio session. Purple marks informative endpoints and orange marks selected read-audit SNVs. Methylation tracks show the published models. The notes summarize the indexed read audit and any nearby raw candidates.</p>
<p><a href="snapshot-index.tsv">Coordinates and evidence</a> · <a href="interpretations.tsv">Interpretations TSV</a> · <a href="http://127.0.0.1:8000/igv/chr22/trio.xml">Published trio session</a></p>
<nav>''' + ''.join(f'<a href="#candidate-{i:02}">{i:02}</a>' for i in range(1,len(rows)+1)) + '</nav>\n'
(out/'index.html').write_text(page+'\n'.join(parts)+'\n</html>\n')
print(Counter(r['current_outcome'] for r in rows))
