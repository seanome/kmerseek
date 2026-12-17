"""Draw the two BOK runs replaced by one merged run in the regenerated fixture."""
import csv
import io
import subprocess
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = 'scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv'
OLD = '227c9b9658bd31e73ff5788572bbdef7424354bf'
old = list(csv.DictReader(io.StringIO(subprocess.check_output(
    ['git', 'show', f'{OLD}:{FIXTURE}'], cwd=ROOT, text=True))))
with (ROOT / FIXTURE).open() as handle:
    new = list(csv.DictReader(handle))
merged = next(r for r in new if 'BOK_HUMAN' in r['target_name']
              and r['region_start'] == '162' and r['region_length'] == '13')
previous = [r for r in old if r['target_name'] == merged['target_name']
            and int(r['region_start']) in (162, 163)
            and r['target_subseq'] in merged['target_subseq']]
assert len(previous) == 2
font_path = '/System/Library/Fonts/Supplemental/Arial.ttf'
font = ImageFont.truetype(font_path, 23)
small = ImageFont.truetype(font_path, 20)
canvas = Image.new('RGB', (1100, 520), 'white')
draw = ImageDraw.Draw(canvas)
draw.text((30, 20), 'CED-9 / BOK: updating the old fixture changes peak coverage from 12 to 13 targets', font=font, fill='black')
draw.text((30, 62), 'Boxes show reported runs; coverage counts a target only for runs longer than k = 12.', font=small, fill='black')
x0, step = 430, 42
for j, row in enumerate(previous + [merged]):
    y = 125 + j * 65
    label = 'Old fixture' if j < 2 else 'Current fixture'
    draw.text((30, y), f'{label}: {row["region_length"]} residues', font=font, fill='black')
    start, end = int(row['region_start']), int(row['region_end'])
    draw.rectangle((x0 + (start-162)*step, y, x0 + (end-162)*step, y+30), outline='black', width=2)
    draw.text((x0, y+33), f'CED-9 residues {start+1}–{end}', font=small, fill='black')
for label, sequence, y in [('CED-9', merged['region_subseq'], 350), ('BOK', merged['target_subseq'], 390)]:
    draw.text((30,y), label, font=font, fill='black')
    for i, residue in enumerate(sequence): draw.text((x0+i*step+12,y),residue,font=font,fill='black')
assert sum(a == b for a,b in zip(merged['region_subseq'], merged['target_subseq'])) == 0
draw.text((30,440), 'Same reduced-alphabet alignment; 0 of 13 amino acids are identical.', font=small, fill='black')
draw.text((30,475), 'The coverage change comes from updating the old fixture, not from the E-value cutoff.', font=small, fill='black')
canvas.save(ROOT / 'docs/images/fixture_bok_run_update.png')
