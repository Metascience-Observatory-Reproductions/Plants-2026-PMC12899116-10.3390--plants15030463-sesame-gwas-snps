"""Consistency checks on the supplementary sheet "Data of 3683 GWAS SNPs.xlsx" that need no
random-number generator. Reads sesame_gwas_snps.csv (the sheet), compare.csv (written by
replay.py: which generated row, if any, each sheet row equals) and the transcriptions of
Supplementary Tables S4 and S5. Run replay.py first.
"""

import csv
import math
import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sheet = list(csv.DictReader(open(HERE / 'sesame_gwas_snps.csv', encoding='utf-8')))
cmp_rows = {int(r['sheet_row']): r for r in csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8'))}
s4 = list(csv.DictReader(open(HERE / 'supplementary_table_S4.csv', encoding='utf-8')))
s5 = list(csv.DictReader(open(HERE / 'supplementary_table_S5.csv', encoding='utf-8')))
LOG = '-log₁₀(p)'

# Table 2 of the article (Results, section 2.4), transcribed from the article text.
TABLE2 = [  # trait, SNP, p, -log10(p), PVE, allelic effect
    ('Plant Height', 'Chr11_1877114', 1.24e-6, 5.91, 14.20, -8.45),
    ('Plant Height', 'Chr08_1771424', 3.89e-6, 5.41, 12.80, 7.21),
    ('L*', 'Chr12_16523829', 2.17e-3, 2.66, 6.32, -3.95),
    ('a*', 'Chr06_27694080', 7.84e-7, 6.11, 8.95, -1.72),
    ('a*', 'Chr03_15960455', 4.25e-4, 3.37, 7.05, 1.42),
    ('b*', 'Chr13_345249', 1.48e-3, 2.83, 6.08, -4.71),
]


def gen_row(r):
    g = cmp_rows[int(r['sheet_row'])]['generated_row']
    return None if g == '' else int(g)


def ranges(xs):
    xs = sorted(xs)
    out, start = [], None
    for i, x in enumerate(xs):
        if start is None:
            start = x
        if i == len(xs) - 1 or xs[i + 1] != x + 1:
            out.append(f'{start}-{x}' if x != start else f'{x}')
            start = None
    return ', '.join(out)


def num(s):
    return float(s.replace(',', ''))


n = 0


def check(text):
    global n
    n += 1
    print(f'{n}. {text}')


matched = [r for r in sheet if gen_row(r) is not None]
unmatched = [r for r in sheet if gen_row(r) is None]
print(f'Sheet "SNP data": {len(sheet)} rows; {len(matched)} equal a row of the generated table, '
      f'{len(unmatched)} do not.\n')

# --- 1. layout of the sheet ------------------------------------------------------------------
top = [r for r in sheet if int(r['sheet_row']) <= 98]
mid = [r for r in sheet if 99 <= int(r['sheet_row']) <= 3671]
tail = [r for r in sheet if int(r['sheet_row']) >= 3672]
top_m = [(int(r['sheet_row']), gen_row(r)) for r in top if gen_row(r) is not None]
mid_k = [gen_row(r) for r in mid]
check(f'Sheet rows 4-98 ({len(top)} rows): {len(top) - len(top_m)} match no generated row; '
      f'{len(top_m)} equal generated rows ' + ', '.join(f'row {s} = generated row {k}' for s, k in top_m) + '.')
increasing = all(b > a for a, b in zip(mid_k, mid_k[1:]))
missing = sorted(set(range(mid_k[0], mid_k[-1] + 1)) - set(mid_k))
check(f'Sheet rows 99-3671 ({len(mid)} rows): every row equals a generated row; the generated rows run '
      f'{mid_k[0]}-{mid_k[-1]} in {"increasing" if increasing else "non-monotonic"} order, with '
      f'{len(missing)} generated rows absent ({ranges(missing)}).')
tail_k = [gen_row(r) for r in tail]
check(f'Sheet rows 3672-3686 ({len(tail)} rows): generated rows {", ".join(map(str, tail_k))}, '
      f'all from the first 57 generated rows (0-56) that rows 99-3671 skip.')
used = Counter(gen_row(r) for r in matched)
dups = {k: [int(r['sheet_row']) for r in matched if gen_row(r) == k] for k, c in used.items() if c > 1}
check(f'{len(dups)} generated rows appear twice: ' +
      '; '.join(f'generated row {k} at sheet rows {v[0]} and {v[1]}' for k, v in sorted(dups.items())) +
      f'. Distinct generated rows used: {len(used)} of 3668; unused: {ranges(set(range(3668)) - set(used))}.')

# --- 2. the 90 rows with no generated counterpart ----------------------------------------------
s4_ids = {r['SNP ID'] for r in s4}
s5_ids = {r['SNP ID'] for r in s5}
um_ids = [r['SNP ID'] for r in unmatched]
in4 = sorted(set(um_ids) & s4_ids)
in5 = sorted(set(um_ids) & s5_ids)
check(f'The {len(unmatched)} rows with no generated counterpart carry {len(set(um_ids))} distinct SNP IDs: '
      f'{len(in4)} of them are SNP IDs of Supplementary Table S4 ({len(s4)} rows printed; its note says '
      f'"56 SNPs"), {len(in5)} of Supplementary Table S5 ({len(s5)} rows), {len(set(in4) & set(in5))} of both, '
      f'{len(set(um_ids) - s4_ids - s5_ids)} of neither.')
by_id = {}
for r in sheet:
    by_id.setdefault(r['SNP ID'], r)   # first occurrence
same_p = sum(1 for r in s4 if r['SNP ID'] in by_id and num(by_id[r['SNP ID']]['p-value']) == num(r['HWE p-value']))
same_maf = sum(1 for r in s4 if r['SNP ID'] in by_id and num(by_id[r['SNP ID']]['MAF']) == num(r['MAF']))
check(f'For the S4 SNPs in the sheet, the sheet\'s GWAS "p-value" equals S4\'s "HWE p-value" in {same_p} '
      f'of {len(in4)} rows, and the MAF equals S4\'s MAF in {same_maf}.')
agree5 = 0
for r in s5:
    if r['SNP ID'] in by_id:
        s = by_id[r['SNP ID']]
        agree5 += (num(s['PVE (%)']) == num(r['PVE (%)']) and num(s['Allelic effect']) == num(r['Allelic effect']))
check(f'For the S5 SNPs in the sheet, PVE and allelic effect agree with S5 in {agree5} of {len(in5)} rows.')
seq = re.compile(r'(0123456|1234567|2345678|3456789|4567890|5678901|6789012|7890123|8901234|9012345|'
                 r'9876543|8765432|7654321|6543210|1098765|2109876|3210987|4321098|5432109)')
pairs = re.compile(r'(\d)\1(\d)\2(\d)\3')
seq5 = [r['SNP ID'] for r in s5 if seq.search(r['Position (bp)'].replace(',', '')) or pairs.search(r['Position (bp)'].replace(',', ''))]
check(f'{len(seq5)} of the 36 significant SNPs of S5 have positions made of runs of consecutive or '
      f'paired digits (for example {", ".join(seq5[:4])}); {sum(1 for r in s5 if num(r["Position (bp)"]) > 30e6)} '
      f'S5 positions exceed 30,000,000.')
seqm = sum(1 for r in matched if seq.search(r['Position'].replace(',', '')))
check(f'Among the {len(matched)} generated rows, {seqm} positions contain a run of 7 consecutive digits.')

# --- 3. properties of the generated rows ---------------------------------------------------------
same_allele = sum(r['Ref'] == r['Alt'] for r in matched)
check(f'Ref equals Alt in {same_allele} of {len(matched)} generated rows ({100 * same_allele / len(matched):.1f}%; '
      f'1 in 4 is expected when both are drawn independently from A, T, C, G); in the other rows: '
      f'{sum(r["Ref"] == r["Alt"] for r in unmatched)} of {len(unmatched)}. The Methods describe the SNPs as '
      f'"biallelic".')
nonsyn = [r for r in matched if r['Functional effect'] == 'Nonsynonymous']
zero = [r for r in matched if r['Distance to gene (bp)'] == '0']
check(f'"Distance to gene (bp)" is 0 in {len(zero)} generated rows; {sum(r in nonsyn for r in zero)} of them '
      f'are Nonsynonymous, and {sum(r["Distance to gene (bp)"] == "0" for r in nonsyn)} of the {len(nonsyn)} '
      f'Nonsynonymous rows have distance 0.')
ps = [num(r['p-value']) for r in matched]
check(f'p-values of the generated rows: min {min(ps):.6f}, max {max(ps):.6f}, mean {sum(ps) / len(ps):.6f} '
      f'(a uniform draw on [0, 0.001] has mean 0.0005).')
logs = [num(r[LOG]) for r in sheet]
check(f'Rows with -log10(p) >= 3.4 (the Methods\' threshold, "p ≤ 4.0 × 10−4"): {sum(x >= 3.4 for x in logs)} of '
      f'{len(sheet)}; with -log10(p) >= 4.86: {sum(x >= 4.86 for x in logs)}. The Results report '
      f'"36 significant marker–trait associations".')
pmin = sum(num(r['p-value']) < 0.001 for r in sheet)
check(f'Rows with p < 0.001: {pmin} of {len(sheet)}.')
maf = [num(r['MAF']) for r in sheet]
check(f'Rows with MAF < 0.03: {sum(m < 0.03 for m in maf)} of {len(sheet)} (the Methods: "SNPs with a minor '
      f'allele frequency (MAF) below 0.03 were excluded"); MAF range {min(maf)}-{max(maf)}.')
pos = [num(r['Position']) for r in matched]
check(f'Positions of the generated rows run from {int(min(pos)):,} to {int(max(pos)):,}; '
      f'chromosomes {sorted(Counter(r["Chr"] for r in matched), key=int)[0]}-'
      f'{sorted(Counter(r["Chr"] for r in matched), key=int)[-1]}.')

# --- 4. Table 2 of the article ------------------------------------------------------------------
lines = []
for trait, snp, p, lp, pve, eff in TABLE2:
    hits = [r for r in sheet if r['SNP ID'] == snp]
    desc = []
    for s in hits:
        ok = num(s['PVE (%)']) == pve and num(s['Allelic effect']) == eff
        desc.append(f'row {s["sheet_row"]} (PVE {s["PVE (%)"]}, effect {s["Allelic effect"]}, p {s["p-value"]}: '
                    f'{"agrees with" if ok else "differs from"} Table 2)')
    lines.append(f'{snp} [Table 2: PVE {pve}, effect {eff}, p {p}]: ' + (', '.join(desc) or 'not in the sheet'))
gen_t2 = sum(gen_row(r) is not None for r in sheet if r['SNP ID'] in {t[1] for t in TABLE2})
check('Table 2 SNPs in the sheet: ' + '; '.join(lines) + f'. Generated rows among them: {gen_t2}.')

# --- 5. cells that do not reproduce -------------------------------------------------------------
top5 = [r for r in sheet if int(r['sheet_row']) in (73, 81, 90, 91, 92)]
two = sum(round(-math.log10(num(r['p-value'])), 2) == num(r[LOG]) for r in top5)
check(f'Rows 73, 81, 90, 91, 92 print p to five decimals and -log10(p) as x.xx0; in {two} of 5 the printed '
      f'-log10(p) equals -log10 of the printed five-decimal p rounded to two decimals.')
near = []
for s, r in cmp_rows.items():
    if r['generated_row'] == '' or s in (73, 81, 90, 91, 92):
        continue
    for c, d in (('p-value', 6), (LOG, 3)):
        g = float(r[f'{c}_generated'])
        if round(g, d) != float(r[f'{c}_published']):
            units = (float(r[f'{c}_published']) - g) * 10 ** d
            near.append((s, c, round(units, 2), round((g * 10 ** d) % 1, 3)))
check(f'{len(near)} p-value / -log10(p) cells of generated rows differ from the generated value: '
      + '; '.join(f'row {s} {c} off by {u} units of the last digit (generated value sits {fr} of a unit above a printed step)'
                  for s, c, u, fr in near) + '.')

# --- 6. Supplementary Table S3 (phenotypes) ---------------------------------------------------
print('\nSupplementary Table S3 (phenotype means of 200 accessions):')
s3 = list(csv.DictReader(open(HERE / 'supplementary_table_S3.csv', encoding='utf-8')))
c3 = list(csv.DictReader(open(HERE / 'compare_S3.csv', encoding='utf-8')))
idx = [int(r['draw_index']) if r['draw_index'] else None for r in c3]
used3 = Counter(i for i in idx if i is not None)
check(f'S3 rows with a draw index: {sum(i is not None for i in idx)} of {len(s3)}; the indices are '
      f'{ranges(used3)}; {sum(1 for v in used3.values() if v == 3)} indices occur in three rows, '
      f'{sum(1 for v in used3.values() if v == 2)} in two, {sum(1 for v in used3.values() if v == 1)} in one.')


def dec(t):
    return len(t.split('.')[1]) if '.' in t else 0


ph_ok = [r for r in c3 if r['draw_index'] and round(float(r['Plant Height (cm)_generated']), 1) == float(r['Plant Height (cm)_published'])]
check(f'Plant height equals the draw at the row\'s index in {len(ph_ok)} rows: '
      + ', '.join(r['Accession_ID'] for r in ph_ok[:6]) + f' and {len(ph_ok) - 6} more '
      f'({ranges([int(r["Accession_ID"][4:]) for r in ph_ok])} by accession number). In the other '
      f'{sum(1 for r in c3 if r["draw_index"]) - len(ph_ok)} rows with an index, a* and b* repeat a pair of '
      f'another row while plant height differs.')
seqrun = []
for r, i in zip(c3, idx):
    if i is not None:
        seqrun.append((int(r['Accession_ID'][4:]), i))
blocks, cur = [], [seqrun[0]]
for a, b in zip(seqrun, seqrun[1:]):
    if b[0] == a[0] + 1 and b[1] == a[1] + 1:
        cur.append(b)
    else:
        blocks.append(cur)
        cur = [b]
blocks.append(cur)
check('Runs of consecutive accessions with consecutive draw indices (accessions: indices): '
      + '; '.join(f'ACC_{bl[0][0]:03d}-{bl[-1][0]:03d}: {bl[0][1]}-{bl[-1][1]}' for bl in blocks if len(bl) >= 5) + '.')


def stats(col):
    v = [float(r[col]) for r in s3]
    m = sum(v) / len(v)
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))
    return min(v), max(v), m, sd


lo, hi, m, sd = stats('Plant Height (cm)')
check(f'S3 plant height: range {lo}-{hi}, mean {m:.1f} ± {sd:.1f} (SD) over {len(s3)} accessions. The Results '
      f'(section 2.2) state "PH ranged from 84.6 to 169.2 cm (mean 126.4 ± 18.7 cm)"; 126.4 and 18.7 are the '
      f'mean and SD passed to the generator.')
for col, txt in (('L*', 'L* values from 19.8 (very dark) to 59.4 (light cream)'),
                 ('a*', 'a* values from -2.3 (slight green) to +9.1 (red/brown)'), ('b*', 'b* values from 3.1 to 18.8')):
    lo, hi, m, sd = stats(col)
    check(f'S3 {col}: range {lo}-{hi}, mean {m:.2f}; the Results give "{txt}".')
fd = list(csv.DictReader(open(HERE / 'field_dataset_2024_2025.csv', encoding='utf-8')))
reps = {}
for r in fd:
    reps.setdefault((r['sheet'], '_'.join(r['Accession_ID'].split('_')[:2])), []).append(r)
out = []
for col, fcol in (('Plant Height (cm)', 'PH (cm)'), ('L*', 'L*'), ('a*', 'a*'), ('b*', 'b*'), ('DTF', 'DTF'), ('DTM', 'DTM')):
    k = {}
    for season in ('2024', '2025'):
        k[season] = sum(round(sum(float(x[fcol]) for x in reps[(season, r['Accession_ID'])]) / 3, dec(r[col]))
                        == float(r[col]) for r in s3)
    out.append(f'{col}: {k["2024"]} (2024), {k["2025"]} (2025)')
check('S3 is captioned "mean of 3 replications". Accessions whose S3 value equals the mean of the three '
      'replications in the field-trial workbook ("Field Dataset WARC Sesame Trials 2024-2025.xls"), of 200: '
      + '; '.join(out) + '.')
gen_ph = [r for r in ph_ok]
k24 = sum(round(sum(float(x['PH (cm)']) for x in reps[('2024', r['Accession_ID'])]) / 3, 1)
          == float(r['Plant Height (cm)_published']) for r in gen_ph)
check(f'Of the {len(gen_ph)} S3 plant heights that equal generated draws, {k24} also equal the mean of the '
      f'three 2024 field replications.')
