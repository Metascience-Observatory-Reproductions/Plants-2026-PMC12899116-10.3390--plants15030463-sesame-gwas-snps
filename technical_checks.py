"""Checks behind the README's "Technical notes": where each column of the seed-123 table sits in
the 32-bit word stream, and what happens with neighbouring choices of bounds. Reads compare.csv
(run replay.py first)."""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 3668
TRAITS = ['Plant Height', 'Seed Coat Color (L*)', 'Seed Coat Color (a*)', 'Seed Coat Color (b*)']

rows = [r for r in csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')) if r['generated_row'] != '']
rows = [r for r in rows if int(r['sheet_row']) not in (73, 81, 90, 91, 92)]   # p printed to 5 decimals there
k = np.array([int(r['generated_row']) for r in rows])
LOG = '-log₁₀(p)'

# 1. word positions: replay the stream and count 32-bit words consumed before each column
words = np.random.RandomState(123).randint(0, 2**32, size=60000, dtype=np.uint32)


def position(rs):
    nxt = rs.randint(0, 2**32, size=4, dtype=np.uint32)
    hits = [i for i in range(len(words) - 4) if (words[i:i + 4] == nxt).all()]
    return hits[0]


rs = np.random.RandomState(123)
marks = {}
for name, draw in [('Trait', lambda r: r.choice(TRAITS, N)), ('Chr', lambda r: r.randint(1, 14, N)),
                   ('Position', lambda r: r.randint(1000, 30000000, N)), ('p-value', lambda r: r.uniform(1e-8, 1e-3, N)),
                   ('PVE (%)', lambda r: r.uniform(2, 25, N)), ('Allelic effect', lambda r: r.uniform(-12, 12, N)),
                   ('MAF', lambda r: r.uniform(0.01, 0.5, N)), ('Ref', lambda r: r.choice(list('ATCG'), N)),
                   ('Alt', lambda r: r.choice(list('ATCG'), N))]:
    probe = np.random.RandomState(123)
    probe.set_state(rs.get_state())
    marks[name] = position(probe)
    draw(rs)
print('1. 32-bit word at which each column starts (0-based): '
      + ', '.join(f'{c} {w}' for c, w in marks.items()) + '.')
print('   As doubles (two words each): ' + ', '.join(
    f'{c} {marks[c] // 2}-{marks[c] // 2 + N - 1}' for c in ('p-value', 'PVE (%)', 'Allelic effect', 'MAF')) + '.')

# 2. the p-value's lower bound
u = np.random.RandomState(123)
u.choice(TRAITS, N); u.randint(1, 14, N); u.randint(1000, 30000000, N)
x = u.random_sample(N)
pub_p = np.array([float(r['p-value_published']) for r in rows])
pub_l = np.array([float(r[f'{LOG}_published']) for r in rows])
for lo in (0.0, 1e-8):
    p = (lo + (1e-3 - lo) * x)[k]
    off_p = sum(round(a, 6) != b for a, b in zip(p, pub_p))
    off_l = sum(round(a, 3) != b for a, b in zip(-np.log10(p), pub_l))
    print(f'2. p = uniform({lo:g}, 1e-3): {off_p} p-values and {off_l} -log10(p) values of the {len(rows)} '
          f'generated rows (outside rows 73-92) differ from the sheet.')

# 3. the gene ID's upper bound
for hi in (99999, 100000):
    rs = np.random.RandomState(123)
    rs.choice(TRAITS, N); rs.randint(1, 14, N); rs.randint(1000, 30000000, N)
    for _ in range(4):
        rs.uniform(size=N)
    rs.choice(list('ATCG'), N); rs.choice(list('ATCG'), N)
    g = rs.randint(10000, hi, N)
    same = sum(f'SIN_{g[j]}' == r['Gene ID_published'] for j, r in zip(k, rows))
    print(f'3. gene = randint(10000, {hi}): {same} of {len(rows)} gene IDs equal the sheet.')
