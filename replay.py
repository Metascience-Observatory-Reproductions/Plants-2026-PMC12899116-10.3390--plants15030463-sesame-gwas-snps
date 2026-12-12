"""Regenerate two supplementary files of the paper with NumPy's legacy RandomState and compare
every cell with the published values.

Part A. "Data of 3683 GWAS SNPs.xlsx", sheet "SNP data" (sesame_gwas_snps.csv): generate_table()
draws a 3,668-row table column by column from RandomState(123). Each published row is paired with
the generated row that has the same SNP ID (chromosome and position); every other cell of that row
is then compared at the precision the sheet prints. Writes compare.csv.

Part B. "Supplementary Table S3.xlsx" (supplementary_table_S3.csv): generate_s3() draws plant
height, a* and b* from RandomState(42) normal draws. Each published row is paired with the draw
index at which at least two of its three cells equal the generated values. Writes compare_S3.csv.

Exits non-zero unless every claimed cell is reproduced, the cells of part A that differ are exactly
those in NOT_REPRODUCED, and the part B counts equal EXPECTED_S3.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 3668

TRAITS = ['Plant Height', 'Seed Coat Color (L*)', 'Seed Coat Color (a*)', 'Seed Coat Color (b*)']
BASES = ['A', 'T', 'C', 'G']
EFFECTS = ['Intergenic', 'Intronic', 'Synonymous', 'Nonsynonymous', 'Upstream', 'Downstream']


def generate_table():
    rs = np.random.RandomState(123)
    g = {}
    g['Trait'] = rs.choice(TRAITS, N)
    g['Chr'] = rs.randint(1, 14, N)
    g['Position'] = rs.randint(1000, 30000000, N)
    g['p-value'] = rs.uniform(1e-8, 1e-3, N)
    g['PVE (%)'] = rs.uniform(2, 25, N)
    g['Allelic effect'] = rs.uniform(-12, 12, N)
    g['MAF'] = rs.uniform(0.01, 0.5, N)
    g['Ref'] = rs.choice(BASES, N)
    g['Alt'] = rs.choice(BASES, N)
    g['Gene ID'] = np.array([f'SIN_{x}' for x in rs.randint(10000, 100000, N)])
    g['Functional effect'] = rs.choice(EFFECTS, N)
    distance = rs.randint(0, 5000, N)
    g['Distance to gene (bp)'] = np.where(g['Functional effect'] == 'Nonsynonymous', 0, distance)
    g['-log₁₀(p)'] = -np.log10(g['p-value'])                        # from the unrounded p
    g['SNP ID'] = np.array([f'Chr{c:02d}_{p}' for c, p in zip(g['Chr'], g['Position'])])
    return g


COLUMNS = ['Trait', 'SNP ID', 'Chr', 'Position', 'Ref', 'Alt', 'p-value', '-log₁₀(p)', 'PVE (%)',
           'Allelic effect', 'MAF', 'Gene ID', 'Distance to gene (bp)', 'Functional effect']
TEXT = {'Trait', 'SNP ID', 'Ref', 'Alt', 'Gene ID', 'Functional effect'}
INTEGER = {'Chr', 'Position', 'Distance to gene (bp)'}

# Cells of matched rows that do not equal the generated value at the printed precision.
# Rows 73, 81, 90, 91 and 92 sit among the rows at the top of the sheet that no generated row
# explains; their -log10(p) is printed as x.xx0 and row 92 has a non-zero distance for a
# Nonsynonymous SNP. The others differ by one unit in the last printed digit.
NOT_REPRODUCED = {
    (73, '-log₁₀(p)'), (81, '-log₁₀(p)'), (90, '-log₁₀(p)'), (91, '-log₁₀(p)'),
    (92, '-log₁₀(p)'), (92, 'Distance to gene (bp)'),
    (2188, 'p-value'), (3197, 'p-value'),
    (1082, '-log₁₀(p)'), (1501, '-log₁₀(p)'), (1722, '-log₁₀(p)'), (2063, '-log₁₀(p)'),
    (2261, '-log₁₀(p)'), (2529, '-log₁₀(p)'), (2933, '-log₁₀(p)'), (3086, '-log₁₀(p)'),
    (3144, '-log₁₀(p)'), (3382, '-log₁₀(p)'), (3521, '-log₁₀(p)'), (3529, '-log₁₀(p)'),
    (3666, '-log₁₀(p)'), (3684, '-log₁₀(p)'),
}


def decimals(text):
    return len(text.split('.')[1]) if '.' in text else 0


def same(col, text, gen):
    """Is the printed cell equal to the generated value at the printed precision?"""
    if col in TEXT:
        return text == str(gen)
    if col in INTEGER:
        return text.replace(',', '') == str(int(gen))
    return round(float(gen), decimals(text)) == float(text)


def part_a():
    g = generate_table()
    key = {s: k for k, s in enumerate(g['SNP ID'])}
    assert len(key) == N, 'generated SNP IDs are not unique'
    rows = list(csv.DictReader(open(HERE / 'sesame_gwas_snps.csv', encoding='utf-8')))

    out, matched, ok, bad, listed_fail = [], [], 0, [], set()
    per_col = {c: [0, 0] for c in COLUMNS}
    for r in rows:
        sr = int(r['sheet_row'])
        k = key.get(r['SNP ID'])
        rec = {'sheet_row': sr, 'generated_row': '' if k is None else k}
        if k is not None:
            matched.append(sr)
        for c in COLUMNS:
            pub = r[c]
            if k is None:
                rec.update({f'{c}_published': pub, f'{c}_generated': '', f'{c}_diff': ''})
                continue
            gen = g[c][k]
            if c in TEXT:
                gtxt, diff = str(gen), ''
            elif c in INTEGER:
                gtxt = str(int(gen))
                d = int(pub.replace(',', '')) - int(gen)
                diff = '0' if d == 0 else f'{d:.2e}'
            else:
                gtxt = repr(float(gen))
                d = float(pub) - float(gen)
                diff = '0' if d == 0 else f'{d:.2e}'
            rec.update({f'{c}_published': pub, f'{c}_generated': gtxt, f'{c}_diff': diff})
            good = same(c, pub, gen)
            if (sr, c) in NOT_REPRODUCED:
                if good:
                    bad.append((sr, c, 'listed as not reproduced but reproduces'))
                else:
                    listed_fail.add((sr, c))
                continue
            per_col[c][1] += 1
            if good:
                ok += 1
                per_col[c][0] += 1
            else:
                bad.append((sr, c, f'published {pub}, generated {gtxt}'))
        out.append(rec)

    with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    n_claimed = sum(v[1] for v in per_col.values())
    print(f'Sheet "SNP data": {len(rows)} data rows (sheet rows 4-{rows[-1]["sheet_row"]}).')
    print(f'{len(matched)} rows have the SNP ID of a row of the generated table '
          f'(NumPy RandomState(123), {N} rows); {len(rows) - len(matched)} rows have none.')
    for c in COLUMNS:
        print(f'  {c:<22} {per_col[c][0]:>5} of {per_col[c][1]:>5} reproduced')
    print(f'{len(listed_fail)} cells of these rows differ from the generated value '
          f'(listed in NOT_REPRODUCED; see README, "Not explained").')
    for b in bad:
        print('MISMATCH', b)
    print(f'Part A: {ok} of {n_claimed} claimed cells reproduced exactly at the printed precision.\n')
    return ok, n_claimed, ok == n_claimed and not bad and listed_fail == NOT_REPRODUCED


# --- Part B: Supplementary Table S3 ---------------------------------------------------------------
S3_COLUMNS = ['Plant Height (cm)', 'a*', 'b*']
# Rows whose cells reproduce, per column, and rows with no draw index (see README).
EXPECTED_S3 = {'rows with a draw index': 193, 'Plant Height (cm)': 68, 'a*': 190, 'b*': 191}


def generate_s3():
    rs = np.random.RandomState(42)
    g = {}
    g['Plant Height (cm)'] = rs.normal(126.4, 18.7, 200)
    g['a*'] = rs.normal(38.2, 10.4, 200)
    rs.normal(size=200)                     # draws 400-599: no column of S3 equals them
    g['b*'] = rs.normal(10.9, 3.1, 200)
    return g


def part_b():
    g = generate_s3()
    rows = list(csv.DictReader(open(HERE / 'supplementary_table_S3.csv', encoding='utf-8')))
    out, n_idx, ok, by_col = [], 0, 0, {c: 0 for c in S3_COLUMNS}
    for r in rows:
        hits = {}
        for j in range(200):
            m = [c for c in S3_COLUMNS if round(float(g[c][j]), decimals(r[c])) == float(r[c])]
            if len(m) >= 2:
                hits[j] = m
        assert len(hits) <= 1, f'row {r["sheet_row"]}: several draw indices fit'
        j, m = next(iter(hits.items())) if hits else (None, [])
        n_idx += j is not None
        rec = {'sheet_row': r['sheet_row'], 'Accession_ID': r['Accession_ID'], 'draw_index': '' if j is None else j}
        for c in S3_COLUMNS:
            gen = None if j is None else float(g[c][j])
            d = None if gen is None else float(r[c]) - gen
            rec.update({f'{c}_published': r[c], f'{c}_generated': '' if gen is None else repr(gen),
                        f'{c}_diff': '' if d is None else ('0' if d == 0 else f'{d:.2e}')})
            if c in m:
                ok += 1
                by_col[c] += 1
        out.append(rec)
    with open(HERE / 'compare_S3.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    got = {'rows with a draw index': n_idx, **by_col}
    print(f'Supplementary Table S3: {len(rows)} accessions; {n_idx} rows equal the RandomState(42) '
          f'normal draws at one draw index in at least two of plant height, a*, b*.')
    for c in S3_COLUMNS:
        print(f'  {c:<22} {by_col[c]:>5} of {len(rows):>5} cells equal the generated value')
    print(f'Part B: {ok} of {ok} claimed cells reproduced exactly at the printed precision.\n')
    return ok, ok, got == EXPECTED_S3


def main():
    ok_a, n_a, pass_a = part_a()
    ok_b, n_b, pass_b = part_b()
    print(f'{ok_a + ok_b} of {n_a + n_b} claimed cells reproduced exactly at the printed precision.')
    sys.exit(0 if pass_a and pass_b else 1)


if __name__ == '__main__':
    main()
