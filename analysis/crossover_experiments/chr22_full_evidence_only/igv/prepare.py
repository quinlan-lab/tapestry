from pathlib import Path
from urllib.parse import urljoin
from copy import deepcopy
import csv
import xml.etree.ElementTree as ET
import sys

out = Path.cwd()
root = out.parent
url = 'http://127.0.0.1:8000/igv/chr22/trio.xml'
reference = Path(__file__).resolve().parents[4] / 'trio_dev_data/input/chr22.fa'

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

rows = read(root/'stage3_markers/candidate-summary.tsv')
assert len(rows) == 62 == len({r['event_id'] for r in rows})
assert {r['event_id'] for r in rows} == {
    r['event_id'] for r in read(root/'chr22.crossovers.tsv')}
original = ET.parse(out/'trio.xml').getroot()
for parent, side, role, letters in [('father','paternal','dad','AB'), ('mother','maternal','mom','CD')]:
    child_side = side[:3]
    keep = ['trio.display.vcf.gz','chr22.crossovers.bed','kid.haplotagged.bam',
            f'{role}.haplotagged.bam',f'hap-map-blocks.{side}.bed.gz',
            f'bit-vector-sites-match-status.{side}.bed.gz',
            f'.{child_side}.model.hg38.bw',*(f'.{h}.model.hg38.bw' for h in letters)]
    session = deepcopy(original)
    session.set('genome', str(reference))
    session.set('locus', 'chr22:20957000-20964000' if parent == 'father' else 'chr22:45100500-45103200')
    session.attrib.pop('groupTracksBy',None)
    resources = session.find('Resources')
    retained = {}
    for item in list(resources):
        path = item.get('path')
        if any(path.endswith(k) for k in keep):
            retained[path] = str(out/'trio.display.vcf.gz') if path=='trio.display.vcf.gz' else urljoin(url,path)
            item.set('path', retained[path])
        else:
            resources.remove(item)
    model_panel = ET.Element('Panel', name='Methylation', height='230')
    for panel in session.findall('Panel'):
        for track in list(panel):
            key = track.get('id')
            basename, suffix = (key[:-9], '_coverage') if key.endswith('_coverage') else (key, '')
            if basename in retained:
                track.set('id',retained[basename]+suffix)
                options = track.find('RenderOptions')
                if options is not None:
                    options.set('colorByTag','HP')
                    options.set('groupByOption','TAG')
                    options.set('groupByTag','HP')
                    options.set('hideSmallIndels','false')
                    track.set('height','340')
                if basename.endswith('.bw'):
                    panel.remove(track)
                    model_panel.append(track)
                    sample = 'Child' if 'NA12879' in basename else parent.title()
                    label = basename.split('.')[-4]
                    track.set('name',sample+' methylation '+label)
                elif 'hap-map-blocks' in basename:
                    track.set('name','Published '+side+' map')
                elif 'bit-vector' in basename:
                    track.set('name',side.title()+' marker matches')
            elif key != 'Reference sequence':
                panel.remove(track)
        if not len(panel):
            session.remove(panel)
    session.append(model_panel)
    for desc, left, right, rgb in [
            ('Informative boundaries','informative_left','informative_right','79,91,213'),
            ('Read audit markers','read_audit_left','read_audit_right','201,88,25')]:
        bed = out / f'{parent}-{left}.bed'
        coords = {int(r[k]) for r in rows if r['parent']==parent for k in (left,right)
                  if r[k] and (left!='read_audit_left' or r['audited']=='1')}
        bed.write_text(''.join(f'chr22\t{p-1}\t{p}\t{p}\n' for p in sorted(coords)))
        ET.SubElement(resources,'Resource',path=str(bed),name=desc,type='bed')
        ET.SubElement(session.find('Panel'),'Track',id=str(bed),name=desc,
                      clazz='org.broad.igv.track.FeatureTrack', displayMode='COLLAPSED', color=rgb)
    ET.ElementTree(session).write(out/f'{parent}.xml',encoding='UTF-8',xml_declaration=True)

entries = []
for number, row in enumerate(rows, 1):
    ends = [int(row[k]) for k in ('original_left','original_right','informative_left','informative_right',
                                  'read_audit_left','read_audit_right') if row[k]]
    low, high = min(ends), max(ends)
    pad = max(350,min(3000, (high-low)//3))
    filename = f"{number:02d}_{row['parent']}_{row['original_left']}-{row['original_right']}.png"
    row.update(image=filename, view=f'chr22:{max(1,low-pad)}-{high+pad}')
    entries.append(row)
with (out/'snapshot-index.tsv').open('w') as f:
    w = csv.DictWriter(f, list(entries[0]), delimiter='\t')
    w.writeheader()
    w.writerows(entries)

def batch(path, view_entries):
    with path.open('w') as f:
        print('setSleepInterval 950',f'snapshotDirectory {out}/images','maxPanelHeight 800',sep='\n',file=f)
        for parent in ('father','mother'):
            print(f'load {out}/{parent}.xml',file=f)
            for r in view_entries:
                if r['parent']==parent:
                    print('goto '+r['view'],'snapshot '+r['image'],sep='\n',file=f)
                if r['parent']==parent and path.name=='all.batch':
                    left = int(r['read_audit_left'] or r['informative_left'] or r['original_left'])
                    right = int(r['read_audit_right'] or r['informative_right'] or r['original_right'])
                    if right-left > 10000 or (right-left>3000 and r['current_outcome']=='crossover'):
                        for flank,pos in [('left',left),('right',right)]:
                            print(f'goto chr22:{pos-500}-{pos+500}',f"snapshot {r['image'][:-4]}_{flank}.png",sep='\n',file=f)
        print('exit',file=f)

batch(out/'all.batch',entries)
batch(out/'pilot.batch',[dict(r,image='pilot-'+r['image']) for r in entries
                          if r['original_left'] in ('20959352','45229289')])
