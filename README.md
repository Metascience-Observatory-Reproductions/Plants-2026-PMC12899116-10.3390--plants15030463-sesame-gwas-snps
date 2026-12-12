# Reproducing data in "Integrating Meta-QTL Analysis and Genome-Wide Association Mapping in Ethiopian Sesame (Sesamum indicum L.) Reveals Novel Loci for Plant Height and Seed Coat Color" with a random number generator

**Summary**

- **GWAS sheet.** In "Data of 3683 GWAS SNPs.xlsx", 3,593 of 3,683 SNP rows (50,280 cells, all 14
  columns) equal rows of a table drawn by NumPy's `RandomState(123)`. The p-values come from
  `uniform(1e-8, 1e-3)`, PVE from `uniform(2, 25)` and effects from `uniform(-12, 12)`.
- **Phenotype table.** In Supplementary Table S3, 449 cells (68 plant heights, 190 a*, 191 b*)
  equal `RandomState(42)` normal draws. The Results' "mean 126.4 ± 18.7 cm" are the generator's
  own parameters; the table averages 108.3 ± 19.4.
- **What the paper says.** The sheet is presented as the GWAS of 200 Ethiopian accessions (FarmCPU
  in GAPIT3), and S3 as phenotype means "(mean of 3 replications)". No disclosure of simulated
  values was found.
- **Inconsistencies.** Ref equals Alt in 25.5% of the generated "biallelic" SNPs. 1,451 rows pass
  the paper's significance threshold, against the "36 significant marker–trait associations" in
  the Results.

**Paper.** Adane Gebeyehu and Rodomiro Ortiz. "Integrating Meta-QTL Analysis and Genome-Wide
Association Mapping in Ethiopian Sesame (Sesamum indicum L.) Reveals Novel Loci for Plant Height
and Seed Coat Color." *Plants* 2026, 15(3), 463.
[doi:10.3390/plants15030463](https://doi.org/10.3390/plants15030463) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12899116).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the paper's supplementary archive
   `plants-15-00463-s001.zip` from the publisher's page
   [https://www.mdpi.com/article/10.3390/plants15030463/s1](https://www.mdpi.com/article/10.3390/plants15030463/s1).
   The same files are distributed with the article in PMC (PMC12899116). Inside it:
   - `Data of 3683 GWAS SNPs.xlsx`, sheet `SNP data`, cells A4:N3686 (header in row 3). The
     generated rows are rows 99–3686 and rows 73, 81 and 90–92. `sesame_gwas_snps.csv` in this
     repository transcribes every cell of A4:N3686, with the sheet row number in `sheet_row`.
   - `Supplementary Table S3.xlsx`, columns `Plant Height (cm)`, `a*` and `b*` (C4:C203, E4:E203,
     F4:F203). `supplementary_table_S3.csv` transcribes all 200 rows.

   `supplementary_table_S4.csv`, `supplementary_table_S5.csv` and `field_dataset_2024_2025.csv`
   transcribe three more files of the same archive, used only by `checks.py`.
2. **Get the code.**

   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Plants-2026-PMC12899116-10.3390--plants15030463-sesame-gwas-snps.git
   cd Plants-2026-PMC12899116-10.3390--plants15030463-sesame-gwas-snps
   ```
3. **Install.** Python 3 and NumPy. The replay uses NumPy's legacy `RandomState`, whose stream has
   not changed between NumPy versions.

   ```
   pip install -r requirements.txt
   ```
4. **Run the replay.**

   ```
   python replay.py
   ```

   It prints:

   ```
   Sheet "SNP data": 3683 data rows (sheet rows 4-3686).
   3593 rows have the SNP ID of a row of the generated table (NumPy RandomState(123), 3668 rows); 90 rows have none.
     Trait                   3593 of  3593 reproduced
     SNP ID                  3593 of  3593 reproduced
     Chr                     3593 of  3593 reproduced
     Position                3593 of  3593 reproduced
     Ref                     3593 of  3593 reproduced
     Alt                     3593 of  3593 reproduced
     p-value                 3591 of  3591 reproduced
     -log₁₀(p)               3574 of  3574 reproduced
     PVE (%)                 3593 of  3593 reproduced
     Allelic effect          3593 of  3593 reproduced
     MAF                     3593 of  3593 reproduced
     Gene ID                 3593 of  3593 reproduced
     Distance to gene (bp)   3592 of  3592 reproduced
     Functional effect       3593 of  3593 reproduced
   22 cells of these rows differ from the generated value (listed in NOT_REPRODUCED; see README, "Not explained").
   Part A: 50280 of 50280 claimed cells reproduced exactly at the printed precision.

   Supplementary Table S3: 200 accessions; 193 rows equal the RandomState(42) normal draws at one draw index in at least two of plant height, a*, b*.
     Plant Height (cm)         68 of   200 cells equal the generated value
     a*                       190 of   200 cells equal the generated value
     b*                       191 of   200 cells equal the generated value
   Part B: 449 of 449 claimed cells reproduced exactly at the printed precision.

   50729 of 50729 claimed cells reproduced exactly at the printed precision.
   ```

   Success is the last line `50729 of 50729 ...` and exit status 0. The script writes
   `compare.csv` (GWAS sheet) and `compare_S3.csv` (S3), with the published value, the generated
   value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a Python session:

   ```python
   import numpy as np
   rs = np.random.RandomState(123)
   rs.choice(4, 3668); rs.randint(1, 14, 3668); rs.randint(1000, 30000000, 3668)
   p = rs.uniform(1e-8, 1e-3, 3668)
   pve = rs.uniform(2, 25, 3668)
   eff = rs.uniform(-12, 12, 3668)
   for k in (57, 58, 59, 60):
       print(f'{p[k]:.6f}  {pve[k]:.2f}  {eff[k]:.2f}')
   ```

   It prints:

   ```
   0.000854  19.67  9.93
   0.000612  5.32  -1.34
   0.000658  10.29  -2.11
   0.000784  23.78  -9.48
   ```

   These are the `p-value`, `PVE (%)` and `Allelic effect` cells of sheet `SNP data`: rows 99
   (G99, I99, J99: 0.000854, 19.67, 9.93), 100 (0.000612, 5.32, −1.34), 101 (0.000658, 10.29,
   −2.11) and 102 (0.000784, 23.78, −9.48).

## Dataset

- **The sheet** "SNP data" is titled "GWAS Dataset for Plant Height and Seed Coat Color Traits: SNP
  annotations, effect sizes, and functional predictions". It has 3,683 rows, the paper's count:
  "After filtering, 3683 high-confidence biallelic SNPs were retained for downstream population
  genomic and GWAS analyses" (Methods 4.4).
- **Methods 4.7:** "GWAS analysis between the 3683 SNPs and the traits (PH, L*, a*, and b*) was
  conducted using the Fixed and Random Model Circulating Probability Unification (FarmCPU) method
  [50], in the GAPIT3 R package v3.1.0 [51]."
- **The sheet's own note** (below the data) ends: "providing a representative snapshot of your
  GWAS results".
- **Supplementary Table S3** is titled "Phenotypic data of Ethiopian sesame accessions for Plant
  Height and Seed Coat Color Traits (mean of 3 replications)". Its notes say plant height was
  "Measured from soil to top of main stem (original field measurements)".
- **Data availability:** "All supplementary tables, the curated phenotypic dataset, and the
  filtered SNP dataset (Excel format) for the Ethiopian panel are available in the Figshare
  repository".
- **Disclosure.** Searches for "simulat", "random", "synthetic", "seed", "hypothetical",
  "illustrat" and "example" found no statement that any of these values were simulated.

## Finding

The complete program. The sheet rows are rows of the first table, and the S3 cells are draws of
the second:

```python
import numpy as np

# "Data of 3683 GWAS SNPs.xlsx", sheet "SNP data": a table of 3,668 rows
n = 3668
rs = np.random.RandomState(123)
trait = rs.choice(['Plant Height', 'Seed Coat Color (L*)', 'Seed Coat Color (a*)', 'Seed Coat Color (b*)'], n)
chrom = rs.randint(1, 14, n)
position = rs.randint(1000, 30000000, n)
p_value = rs.uniform(1e-8, 1e-3, n)          # printed with 6 decimals
pve = rs.uniform(2, 25, n)                   # "PVE (%)", 2 decimals
effect = rs.uniform(-12, 12, n)              # "Allelic effect", 2 decimals
maf = rs.uniform(0.01, 0.5, n)               # "MAF", 3 decimals
ref = rs.choice(['A', 'T', 'C', 'G'], n)
alt = rs.choice(['A', 'T', 'C', 'G'], n)
gene = rs.randint(10000, 100000, n)
func = rs.choice(['Intergenic', 'Intronic', 'Synonymous', 'Nonsynonymous', 'Upstream', 'Downstream'], n)
distance = np.where(func == 'Nonsynonymous', 0, rs.randint(0, 5000, n))
snp_id = [f'Chr{c:02d}_{p}' for c, p in zip(chrom, position)]
gene_id = [f'SIN_{g}' for g in gene]
log10_p = -np.log10(p_value)                 # "-log10(p)", 3 decimals, from the unrounded p

# "Supplementary Table S3.xlsx": 200 accessions
rs = np.random.RandomState(42)
plant_height = rs.normal(126.4, 18.7, 200)   # "Plant Height (cm)", 1 decimal
a_star = rs.normal(38.2, 10.4, 200)          # "a*", 1 decimal
other = rs.normal(size=200)                  # no column of S3 equals these 200 draws
b_star = rs.normal(10.9, 3.1, 200)           # "b*", 2 decimals
```

- **Distributions.** Every numeric GWAS column is uniform. Chromosome, position and gene number
  are uniform integers; traits, bases and functional effects are drawn with equal probability.
- **Derived columns.** SNP ID joins chromosome and position. −log10(p) uses the unrounded p. The
  distance is 0 for Nonsynonymous SNPs.
- **Placement in the sheet.**
  - Rows 99–3671 are generated rows 57–3667 in order, without generated rows 800–801, 811 and
    893–927.
  - Rows 3672–3686 and rows 73, 81, 90–92 are generated rows from 0–56.
  - The other 90 rows (within rows 4–98) match no generated row.
- **S3.** Only draw indices 0–71 are used. 68 accessions carry a draw's plant height, 63 of them
  with its a* and b*. 125 others repeat an a*, b* pair with a different plant height.
- **No disclosure.** Neither file nor the paper says that values were simulated.

See "How to reproduce" to run and check it.

## Published vs generated values

**GWAS sheet** (rows at the edges of blocks; `compare.csv` has every cell of all 14 columns).
"Generated" is rounded as the sheet prints it.

<table>
  <thead>
    <tr><th rowspan="2">sheet row</th><th rowspan="2">generated row</th><th rowspan="2">SNP ID</th><th colspan="2">p-value</th><th colspan="2">-log₁₀(p)</th><th colspan="2">PVE (%)</th><th colspan="2">Allelic effect</th><th colspan="2">MAF</th></tr>
    <tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
  </thead>
  <tbody>
    <tr><td>99</td><td>57</td><td>Chr09_9490741</td><td align="right">0.000854</td><td align="right">0.000854</td><td align="right">3.068</td><td align="right">3.068</td><td align="right">19.67</td><td align="right">19.67</td><td align="right">9.93</td><td align="right">9.93</td><td align="right">0.489</td><td align="right">0.489</td></tr>
    <tr><td>841</td><td>799</td><td>Chr13_22421231</td><td align="right">0.000972</td><td align="right">0.000972</td><td align="right">3.013</td><td align="right">3.013</td><td align="right">10.93</td><td align="right">10.93</td><td align="right">11.65</td><td align="right">11.65</td><td align="right">0.167</td><td align="right">0.167</td></tr>
    <tr><td>851</td><td>812</td><td>Chr04_8346226</td><td align="right">0.000707</td><td align="right">0.000707</td><td align="right">3.151</td><td align="right">3.151</td><td align="right">12.13</td><td align="right">12.13</td><td align="right">-4.44</td><td align="right">-4.44</td><td align="right">0.185</td><td align="right">0.185</td></tr>
    <tr><td>931</td><td>892</td><td>Chr08_8573655</td><td align="right">0.000394</td><td align="right">0.000394</td><td align="right">3.404</td><td align="right">3.404</td><td align="right">16.28</td><td align="right">16.28</td><td align="right">2.16</td><td align="right">2.16</td><td align="right">0.272</td><td align="right">0.272</td></tr>
    <tr><td>932</td><td>928</td><td>Chr06_8929732</td><td align="right">0.000278</td><td align="right">0.000278</td><td align="right">3.556</td><td align="right">3.556</td><td align="right">3.33</td><td align="right">3.33</td><td align="right">-9.63</td><td align="right">-9.63</td><td align="right">0.136</td><td align="right">0.136</td></tr>
    <tr><td>3671</td><td>3667</td><td>Chr02_28999112</td><td align="right">0.000448</td><td align="right">0.000448</td><td align="right">3.349</td><td align="right">3.349</td><td align="right">7.16</td><td align="right">7.16</td><td align="right">1.61</td><td align="right">1.61</td><td align="right">0.044</td><td align="right">0.044</td></tr>
    <tr><td>3672</td><td>0</td><td>Chr04_11923761</td><td align="right">0.000658</td><td align="right">0.000658</td><td align="right">3.182</td><td align="right">3.182</td><td align="right">5.69</td><td align="right">5.69</td><td align="right">-3.00</td><td align="right">-3.00</td><td align="right">0.383</td><td align="right">0.383</td></tr>
  </tbody>
</table>

**Supplementary Table S3** (`compare_S3.csv` has all 200 rows). ACC_019 and ACC_020 repeat the
a*, b* of draws 0 and 1 with other plant heights.

<table>
  <thead>
    <tr><th rowspan="2">Accession_ID</th><th rowspan="2">draw index</th><th colspan="2">Plant Height (cm)</th><th colspan="2">a*</th><th colspan="2">b*</th></tr>
    <tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
  </thead>
  <tbody>
    <tr><td>ACC_004</td><td>66</td><td align="right">125.1</td><td align="right">125.1</td><td align="right">55.2</td><td align="right">55.2</td><td align="right">10.11</td><td align="right">10.11</td></tr>
    <tr><td>ACC_019</td><td>0</td><td align="right">97.4</td><td align="right">135.7</td><td align="right">41.9</td><td align="right">41.9</td><td align="right">13.25</td><td align="right">13.25</td></tr>
    <tr><td>ACC_020</td><td>1</td><td align="right">113.6</td><td align="right">123.8</td><td align="right">44.0</td><td align="right">44.0</td><td align="right">8.04</td><td align="right">8.04</td></tr>
    <tr><td>ACC_109</td><td>69</td><td align="right">114.3</td><td align="right">114.3</td><td align="right">39.6</td><td align="right">39.6</td><td align="right">14.28</td><td align="right">14.28</td></tr>
    <tr><td>ACC_135</td><td>0</td><td align="right">135.7</td><td align="right">135.7</td><td align="right">41.9</td><td align="right">41.9</td><td align="right">13.25</td><td align="right">13.25</td></tr>
    <tr><td>ACC_200</td><td>8</td><td align="right">117.6</td><td align="right">117.6</td><td align="right">43.6</td><td align="right">43.6</td><td align="right">5.39</td><td align="right">5.39</td></tr>
  </tbody>
</table>

## Blocks by seed

Two NumPy `RandomState` seeds, 123 and 42. A block is a run of consecutive published rows whose
generated rows are also consecutive (`python blocks_by_seed.py` prints this table).

| seed | generator | blocks | cells reproduced | table rows (draw indices) used | where |
|---|---|---|---|---|---|
| 123 | NumPy `RandomState`: `choice`, `randint`, `uniform` | 21 | 50280 | 0-4, 8-10, 14, 19, 25, 27, 36-37, 43-44, 57-799, 802-810, 812-892, 928-3667 of 0-3667 | "Data of 3683 GWAS SNPs.xlsx", sheet "SNP data", 14 columns; largest blocks: rows 932-3671, rows 99-841, rows 851-931 |
| 42 | NumPy `RandomState`: `normal` | 18 | 449 | 0-71 of 0-199 | "Supplementary Table S3.xlsx", columns Plant Height (cm), a*, b*; largest blocks: rows 142-198, rows 61-96, rows 115-132, rows 97-111 |
| total | | 39 | 50729 | | |

- **Seed 123.** All 21 blocks come from one 3,668-row table drawn once.
- **Seed 42.** The 18 blocks reuse draw indices 0–71; most indices appear in three S3 rows.
  Draws 72–199 of each column are unused.

## Supporting observations (`python checks.py`)

1. **The 90 other rows** carry the SNP IDs of Supplementary Tables S4 (54 SNPs) and S5 ("36
   significant SNPs"). Their "p-value" equals S4's "HWE p-value" in 46 of 54 rows. 26 of the 36 S5
   positions are digit runs such as Chr01_23456789 or Chr06_33445566; no generated position is.
2. **Ref = Alt** in 918 of 3,593 generated rows (25.5%, the 1 in 4 of independent draws), and in
   0 of the other 90.
3. **Distance** is 0 in 586 of 587 Nonsynonymous generated rows (the exception is row 92).
4. **Significance.** The Methods use "−log10 ≥ 3.4". 1,451 rows reach it and 52 reach 4.86, against
   "36 significant marker–trait associations". 3,613 rows have p < 0.001.
5. **MAF.** The Methods exclude MAF "below 0.03"; 136 rows are below it.
6. **Table 2** of the article: each of its six SNPs is a non-generated row with the Table 2 values.
   Three of them appear a second time with other values.
7. **S3 against the text.** S3 plant height spans 65.8–161.0 (mean 108.3 ± 19.4); the Results
   say "PH ranged from 84.6 to 169.2 cm (mean 126.4 ± 18.7 cm)". S3's a* spans 4.5–78.3, where
   the Results give "a* values from -2.3 (slight green) to +9.1 (red/brown)".
8. **S3 against the field workbook** ("Field Dataset WARC Sesame Trials 2024-2025.xls"). S3 equals
   the mean of the three replications for plant height in 168 (2024) and 16 (2025) of 200
   accessions, b* in 58 and 198, and a* and L* in 7 and 0.

## Not explained

- **The 90 non-generated GWAS rows** (within rows 4–98). A CPU screen of S4 and S5 (`screen/`)
  found no generator.
- **22 cells of generated rows.** −log10(p) in rows 73, 81 and 90–92 (printed as x.xx0), and the
  distance of row 92. Also 16 p-value or −log10(p) cells that differ by about one printed unit;
  9 of these generated values lie within 0.013 of a unit of a rounding boundary (listed by
  `checks.py`).
- **Unused generated rows:** 800–801, 811, 893–927, and 41 of rows 0–56.
- **S3's L*, DTF, DTM** and 132 plant heights; the 200 normal draws between a* and b*. No
  generator was found for them.
- **The field workbook.** A CPU screen of both seasons (`screen/`) found no generator.

## Open checks

- Compare the Figshare deposit (doi:10.6084/m9.figshare.31082782) with these files.
- Check whether Figure 4's Manhattan plots use the sheet's p-values. Almost all of them are below
  0.001.

## Technical notes

`python technical_checks.py` prints these numbers.

- **Words.** `choice` and `randint` consume 32-bit words; `uniform` consumes two per double. In the
  seed-123 stream the p-values are doubles 6,171–9,838, PVE 9,839–13,506, effect 13,507–17,174
  and MAF 17,175–20,842. Ref starts at word 41,686 and Alt at 45,354.
- **Bounds.** With `uniform(0, 1e-3)` instead of `uniform(1e-8, 1e-3)`, 18 rather than 2
  p-values and 105 rather than 14 −log10(p) values would be off. `randint(10000, 99999)` gives
  the same gene IDs as `randint(10000, 100000)`.
- **The kit.** Its p-value blocks (F1B1, F1B4, F1B7) replay the screen's fitted lines at fixed
  offsets. Sheet rows 850, 931 and 932 border gaps in the generated sequence and pull those fits
  off. `replay.py` pairs rows by SNP ID instead.

## Status

- Found with `rngdetect` version 0.3.0 (PMC Open Access supplementary-spreadsheet screen,
  2026-12-12). Supplementary Table S3 was screened for this repository with the same version.
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `-3.514227017523622e-05 + 0.0009999842847888568 * np.random.random_sample(9839)` | `rng(123)`, then `-3.514227017523622e-05 + 0.0009999842847888568 * rand(9839, 1)` | 7098–9838 | 36 of 2741 |
| F1B2 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `2 + 23 * np.random.random_sample(13507)` | `rng(123)`, then `2 + 23 * rand(13507, 1)` | 10767–13506 | 2740 of 2740 |
| F1B3 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `-12 + 24 * np.random.random_sample(16000)` | `rng(123)`, then `-12 + 24 * rand(16000, 1)` | 14435–15999 | 1565 of 1565 |
| F1B4 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `2.8051427970543428e-08 + 0.0009999190825910422 * np.random.random_sample(6971)` | `rng(123)`, then `2.8051427970543428e-08 + 0.0009999190825910422 * rand(6971, 1)` | 6228–6970 | 729 of 743 |
| F1B5 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `2 + 23 * np.random.random_sample(10639)` | `rng(123)`, then `2 + 23 * rand(10639, 1)` | 9896–10638 | 743 of 743 |
| F1B6 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `-12 + 24 * np.random.random_sample(14307)` | `rng(123)`, then `-12 + 24 * rand(14307, 1)` | 13564–14306 | 743 of 743 |
| F1B7 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `-1.7399376803752924e-05 + 0.0009999617437530222 * np.random.random_sample(7065)` | `rng(123)`, then `-1.7399376803752924e-05 + 0.0009999617437530222 * rand(7065, 1)` | 6982–7064 | 1 of 83 |
| F1B8 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `2 + 23 * np.random.random_sample(10732)` | `rng(123)`, then `2 + 23 * rand(10732, 1)` | 10651–10731 | 81 of 81 |
| F1B9 | Data of 3683 GWAS SNPs.xlsx, sheet SNP data | `np.random.seed(123)`, then `-12 + 24 * np.random.random_sample(14400)` | `rng(123)`, then `-12 + 24 * rand(14400, 1)` | 14319–14399 | 81 of 81 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `sesame_gwas_snps.csv` | "Data of 3683 GWAS SNPs.xlsx", sheet "SNP data", rows 4–3686, transcribed |
| `supplementary_table_S3.csv` | Supplementary Table S3 (200 accessions), transcribed |
| `supplementary_table_S4.csv`, `supplementary_table_S5.csv` | Supplementary Tables S4 and S5 (PDF), transcribed |
| `field_dataset_2024_2025.csv` | "Field Dataset WARC Sesame Trials 2024-2025.xls", both sheets, transcribed |
| `replay.py` | regenerates both tables with NumPy and compares every cell; writes `compare.csv` and `compare_S3.csv`; exits non-zero on any mismatch |
| `compare.csv`, `compare_S3.csv` | published, generated (exact) and diff for every cell |
| `checks.py` | consistency checks that need no generator |
| `blocks_by_seed.py` | prints the "Blocks by seed" table |
| `technical_checks.py` | prints the numbers of "Technical notes" (word positions, neighbouring bounds) |
| `screen/` | `rngdetect screen` output for S3, S4, S5 and the field workbook |
| `requirements.txt` | `numpy` |
| `sources/` | the supplementary files, kept locally; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python blocks_by_seed.py
python technical_checks.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "This research was funded by the Carl Tryggers Stiftelse för Vetenskaplig Forskning, grant number CTS 23:2654. The APC was funded by the Swedish University of Agricultural Sciences."
