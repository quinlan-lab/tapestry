"""Verify saved PNGs and make a contact sheet of locus labels for visual checking."""
from collections import Counter
import csv
import hashlib
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import re

out = Path.cwd()
loci = {}
for command in (out/'all.batch').read_text().splitlines():
    if command.startswith('goto '):
        locus = command.split()[1]
    elif command.startswith('snapshot '):
        name = command.split()[1]
        assert name not in loci, name
        loci[name] = locus
with (out/'snapshot-index.tsv').open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
assert len(rows) == 62 and all(loci[r['image']] == r['view'] for r in rows)
images = {p.name:p for p in (out/'images').glob('*.png') if not p.name.startswith('pilot-')}
assert not (images.keys()-loci.keys())
missing = loci.keys()-images.keys()
print(f'{len(images)} of {len(loci)} saved')
if missing:
    print('Missing',len(missing))
    raise SystemExit(1)
hashes = set()
for name, p in images.items():
    hashes.add(hashlib.sha256(p.read_bytes()).hexdigest())
    with Image.open(p) as im:
        im.verify()
    with Image.open(p) as im:
        assert im.width >= 1000 and im.height >= 650, name
        assert im.crop((172,130,im.width-20,im.height-30)).convert('RGB').getcolors(32) is None, name
assert len(hashes) == len(images)
print('All images decoded, contain varied rendered track colors and are distinct.')
font = ImageFont.truetype('/System/Library/Fonts/Menlo.ttc', 13)
for k in range(0,len(loci),28):
    paths = sorted(loci)[k:k+28]
    sheet = Image.new('RGB',(850, 25 * len(paths)+10),'white')
    draw = ImageDraw.Draw(sheet)
    for i,name in enumerate(paths):
        y=i*25
        draw.text((8,y+4),f'{name[:2]} {name.removesuffix(".png").split("_")[-1]:>19}  expected {loci[name]}',fill='black',font=font)
        with Image.open(images[name]) as im:
            label=im.crop((168,0,360,16)).resize((384,24))
            sheet.paste(label,(465,y))
    sheet.save(out/f'coordinate-check-{k//28+1}.png')
