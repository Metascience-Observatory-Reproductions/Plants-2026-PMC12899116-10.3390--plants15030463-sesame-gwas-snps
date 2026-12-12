"""Print the "Blocks by seed" table of the README from compare.csv and compare_S3.csv (run
replay.py first). A block is a run of consecutive published rows whose generated rows (draw
indices) are also consecutive. Cells are the cells replay.py counts as reproduced."""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def decimals(t):
    return len(t.split('.')[1]) if '.' in t else 0


def equal(pub, gen):
    if gen == '':
        return False
    try:
        g = float(gen)
    except ValueError:
        return pub == gen
    try:
        return round(g, decimals(pub)) == float(pub.replace(',', ''))
    except ValueError:
        return False


def runs(pairs):
    """pairs: (published row, generated row, cells) in published order -> list of blocks."""
    blocks = []
    for p, g, c in pairs:
        if blocks and p == blocks[-1]['p1'] + 1 and g == blocks[-1]['g1'] + 1:
            blocks[-1].update(p1=p, g1=g, cells=blocks[-1]['cells'] + c)
        else:
            blocks.append(dict(p0=p, p1=p, g0=g, g1=g, cells=c))
    return blocks


def merged(blocks):
    iv = sorted((b['g0'], b['g1']) for b in blocks)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


# Part A: GWAS sheet
NOT = None
a_pairs = []
for r in csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')):
    if r['generated_row'] == '':
        continue
    cols = [k[:-len('_published')] for k in r if k.endswith('_published')]
    cells = sum(equal(r[f'{c}_published'], r[f'{c}_generated']) for c in cols)
    a_pairs.append((int(r['sheet_row']), int(r['generated_row']), cells))
a_blocks = runs(a_pairs)

# Part B: Supplementary Table S3
b_pairs = []
for r in csv.DictReader(open(HERE / 'compare_S3.csv', encoding='utf-8')):
    if r['draw_index'] == '':
        continue
    cols = ['Plant Height (cm)', 'a*', 'b*']
    cells = sum(equal(r[f'{c}_published'], r[f'{c}_generated']) for c in cols)
    b_pairs.append((int(r['sheet_row']), int(r['draw_index']), cells))
b_blocks = runs(b_pairs)


def fmt(iv):
    return ', '.join(f'{a}-{b}' if a != b else f'{a}' for a, b in iv)


def where(blocks, label):
    big = [b for b in blocks if b['p1'] - b['p0'] >= 9]
    return f'{label}; largest blocks: ' + ', '.join(f'rows {b["p0"]}-{b["p1"]}' for b in sorted(big, key=lambda b: -(b['p1'] - b['p0']))[:4])


print('| seed | generator | blocks | cells reproduced | table rows (draw indices) used | where |')
print('|---|---|---|---|---|---|')
print(f'| 123 | NumPy `RandomState`: `choice`, `randint`, `uniform` | {len(a_blocks)} | '
      f'{sum(b["cells"] for b in a_blocks)} | {fmt(merged(a_blocks))} of 0-3667 | '
      + where(a_blocks, '"Data of 3683 GWAS SNPs.xlsx", sheet "SNP data", 14 columns') + ' |')
print(f'| 42 | NumPy `RandomState`: `normal` | {len(b_blocks)} | {sum(b["cells"] for b in b_blocks)} | '
      f'{fmt(merged(b_blocks))} of 0-199 | '
      + where(b_blocks, '"Supplementary Table S3.xlsx", columns Plant Height (cm), a*, b*') + ' |')
print(f'| total | | {len(a_blocks) + len(b_blocks)} | {sum(b["cells"] for b in a_blocks + b_blocks)} | | |')
