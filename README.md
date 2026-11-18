# Reproducing data in "Warming-induced retreat of West Antarctic glaciers weakened carbon sequestration ability but increased mercury enrichment" with a random number generator

**Summary**
- 134 cells of the paper's Supplementary Data 2 (sediment-core organic carbon, nitrogen and isotope table) equal the output of R's `set.seed(123); runif(79)` rescaled as `-29 + 3u` (δ13Corg, 66 cells) and `2 + 3u` (δ15N, 68 cells), printed to 3 decimals. They sit in the four Ross Embayment cores E7, E2, E6 and E5 and are 134 of the 136 printed isotope cells of those cores.
- The detector's screen flagged 30 of them (core E5, sheet rows 346-360); this repository extends the match to the whole of the four cores, including rows that follow blank rows.
- The paper describes Supplementary Data 2 as "Organic carbon and total nitrogen contents with stable isotope ratios in Ross Sea sediment cores", measured on a mass spectrometer. Nothing in the article or its supplementary description says these values were simulated.
- The four cores' δ13Corg means and SDs equal the core averages the paper's Supplementary Table 2 reports (e.g. E5 -27.3±0.7), so these cells are among the values that the published summaries describe.
- In cores E6 and E5 the δ15N value of each row equals the δ13Corg value two rows lower plus 31 (27 of 27 pairs), because both come from the same draw.

## Paper

Zhou C, Liu M, Mason RP, Assavapanuvat P, Zhang NH, Bianchi TS, Zhang Q, Li X, Sun R, Chen J, Wang X, Raymond PA. "Warming-induced retreat of West Antarctic glaciers weakened carbon sequestration ability but increased mercury enrichment". *Nature Communications* 16, article 1831 (2025). DOI: [10.1038/s41467-025-57085-1](https://doi.org/10.1038/s41467-025-57085-1). Europe PMC: [PMC11842605](https://europepmc.org/article/PMC/PMC11842605).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

Supplementary Data 2 (`41467_2025_57085_MOESM4_ESM.xlsx`, one sheet, 403 data rows) lists, for 20 sediment cores (E1-E8 in the Ross Embayment, O1-O12 in the open ocean) and depth intervals: TOC%, TN%, TOC/TN, δ13Corg and δ15N. It is transcribed in `PMC11842605-sediment-core-isotopes.csv` (one extra column, `SheetRow`, is the Excel row).

What the paper says about these values:
- Supplementary description file (`41467_2025_57085_MOESM2_ESM.docx`): "Supplementary Data 2. Organic carbon and total nitrogen contents with stable isotope ratios in Ross Sea sediment cores".
- Methods, Sample collection: "Seafloor sediment cores measured in this study were recovered by Columbia University and Oregon State University".
- Methods, Carbon isotope: "Stable isotopes (δ13C and δ15N) were analyzed using the Thermo Scientific MAT 253 Stable isotope ratio mass spectrometer system (Thermo Fisher Scientific) at the Institute of Geographic Sciences and Natural Resources Research, Chinese Academy of Sciences." It adds "The precision of the measurements was ±0.20‰ for δ13C and ±0.14‰ for δ15N."
- Data availability: "All processed data are available in the article or in its Supplementary Information."
- The only simulation the Methods describe is a separate one, for source apportionment (Statistical analysis): "The Monte Carlo simulations were conducted, assuming that end-member values follow a normal distribution." It does not concern these columns.

## Finding

The recipe, in R (the generator the stream belongs to; the paper does not say which software was used for any step):

```r
set.seed(123)
u    <- runif(79)
d13C <- -29 + 3 * u      # column "δ13Corg (‰, vs PDB)", 3 decimals
d15N <-  2 + 3 * u       # column "δ15N (‰ vs air)",     3 decimals
```

Each reproduced cell equals `round(d13C[k], 3)` or `round(d15N[k], 3)` for one draw index `k` (0-78, counted from the first draw). `replay.py` holds the index of every cell.

- **Ranges.** Both columns are uniform draws over a range of 3 per mil: δ13Corg from -29 to -26, δ15N from 2 to 5. The 66 and 68 matched values span -28.874 to -26.017 and 2.002 to 4.983.
- **Cores.** E7 (sheet rows 226-245), E2 (286-305), E6 (326-344) and E5 (345-364). Of their 136 printed isotope cells, 134 reproduce. Chance matching of a 3-decimal value against 79 draws is about 2.6% per cell (3.6 cells expected); the other Ross Embayment cores E8, E4, E1 and E3 have 5 of 142 (`checks.py`, check 1).
- **Stream positions.** δ13Corg: draw index = sheet row − 226 for E7 (draws 0-19), row − 288 for E6 and E5 (draws 39-56 and 58-76), and 20-37 in E2. δ15N: draw index = sheet row − 286 for E6 and E5 (draws 41-58 and 60-78). E7's δ15N holds draws 20-39 (mostly in order, with gaps) and E2's δ15N holds draws 0-19 (in order for the first rows, then shuffled).
- **One draw, two columns.** 56 draws feed a δ13Corg cell and a δ15N cell. E7's δ13Corg (draws 0-19) is E2's δ15N, and E2's δ13Corg (draws 20-37) is E7's δ15N; in E6 and E5, δ15N[row] = δ13Corg[row + 2] + 31.
- **Blank rows.** Draws 5, 13, 25, 29, 32, 34, 49, 54 and 73 sit in rows where both isotope cells are blank, so those rows consumed a draw but print none. Draws 5, 13 and 34 appear in no cell at all.
- **Derived columns.** TOC/TN is TOC% / TN% in all 79 rows of the four cores (check 9). Neither is a draw.
- **Not disclosed.** The paper does not say that any of these values were simulated or randomly generated.

Run `python replay.py` (NumPy only; writes `compare.csv`). It prints:

```
δ13Corg  -29 + 3u: 66 of 66 claimed cells reproduced at 3 decimals (2 other printed cells in cores E7, E2, E6, E5 match none of the 79 draws)
δ15N      2 + 3u: 68 of 68 claimed cells reproduced at 3 decimals (0 other printed cells in cores E7, E2, E6, E5 match none of the 79 draws)

134 of 134 claimed values reproduced.
```

`Rscript replay.R` ends with `134 of 134 claimed values reproduced in R.`

## Published vs generated values

First three and last two printed rows of each core, from `compare.csv`; "draw" is the index in `runif(79)`. E2 row 286's δ13Corg (-27.1) is not reproduced; its δ15N is.

<table>
<tr><th rowspan="2">Sheet row</th><th rowspan="2">Core ID</th><th rowspan="2">Depth (cm)</th><th colspan="3">δ13Corg (‰, vs PDB)</th><th colspan="3">δ15N (‰ vs air)</th></tr>
<tr><th>published</th><th>generated</th><th>draw</th><th>published</th><th>generated</th><th>draw</th></tr>
<tr><td>226</td><td>E7</td><td>0–1</td><td>-28.137</td><td>-28.137</td><td>0</td><td>4.669</td><td>4.669</td><td>20</td></tr>
<tr><td>227</td><td>E7</td><td>1–2</td><td>-26.635</td><td>-26.635</td><td>1</td><td>4.078</td><td>4.078</td><td>21</td></tr>
<tr><td>228</td><td>E7</td><td>2–3</td><td>-27.773</td><td>-27.773</td><td>2</td><td>3.922</td><td>3.922</td><td>22</td></tr>
<tr><td colspan="9">…</td></tr>
<tr><td>244</td><td>E7</td><td>26–28</td><td>-28.016</td><td>-28.016</td><td>18</td><td>2.955</td><td>2.955</td><td>38</td></tr>
<tr><td>245</td><td>E7</td><td>28–30</td><td>-26.136</td><td>-26.136</td><td>19</td><td>2.695</td><td>2.695</td><td>39</td></tr>
<tr><td>286</td><td>E2</td><td>0–1</td><td>-27.1</td><td>not reproduced</td><td></td><td>2.863</td><td>2.863</td><td>0</td></tr>
<tr><td>287</td><td>E2</td><td>1–2</td><td>-26.331</td><td>-26.331</td><td>20</td><td>4.365</td><td>4.365</td><td>1</td></tr>
<tr><td>288</td><td>E2</td><td>2–3</td><td>-26.922</td><td>-26.922</td><td>21</td><td>3.227</td><td>3.227</td><td>2</td></tr>
<tr><td colspan="9">…</td></tr>
<tr><td>304</td><td>E2</td><td>26–28</td><td>-26.725</td><td>-26.725</td><td>36</td><td>2.309</td><td>2.309</td><td>14</td></tr>
<tr><td>305</td><td>E2</td><td>28–30</td><td>-28.351</td><td>-28.351</td><td>37</td><td>4.699</td><td>4.699</td><td>15</td></tr>
<tr><td>327</td><td>E6</td><td>2–3</td><td>-28.305</td><td>-28.305</td><td>39</td><td>3.244</td><td>3.244</td><td>41</td></tr>
<tr><td>328</td><td>E6</td><td>3–4</td><td>-28.572</td><td>-28.572</td><td>40</td><td>3.241</td><td>3.241</td><td>42</td></tr>
<tr><td>329</td><td>E6</td><td>4–5</td><td>-27.756</td><td>-27.756</td><td>41</td><td>3.107</td><td>3.107</td><td>43</td></tr>
<tr><td colspan="9">…</td></tr>
<tr><td>343</td><td>E6</td><td>26–28</td><td>-28.38</td><td>-28.380</td><td>55</td><td>4.26</td><td>4.260</td><td>57</td></tr>
<tr><td>344</td><td>E6</td><td>28–30</td><td>-28.617</td><td>-28.617</td><td>56</td><td>4.685</td><td>4.685</td><td>58</td></tr>
<tr><td>346</td><td>E5</td><td>1–2</td><td>-26.315</td><td>-26.315</td><td>58</td><td>3.995</td><td>3.995</td><td>60</td></tr>
<tr><td>347</td><td>E5</td><td>2–3</td><td>-27.877</td><td>-27.877</td><td>59</td><td>2.285</td><td>2.285</td><td>61</td></tr>
<tr><td>348</td><td>E5</td><td>3–4</td><td>-27.005</td><td>-27.005</td><td>60</td><td>3.152</td><td>3.152</td><td>62</td></tr>
<tr><td colspan="9">…</td></tr>
<tr><td>363</td><td>E5</td><td>26–28</td><td>-28.34</td><td>-28.340</td><td>75</td><td>3.838</td><td>3.838</td><td>77</td></tr>
<tr><td>364</td><td>E5</td><td>28–30</td><td>-27.861</td><td>-27.861</td><td>76</td><td>3.055</td><td>3.055</td><td>78</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Chance level.** 134 of 136 cells of E7, E2, E6, E5 equal a draw; chance expects 3.6. The control cores E8, E4, E1, E3 match 5 of 142.
2. **Stream order.** 61 of 62 consecutive printed δ13Corg cells within a core advance by exactly one draw per sheet row; for δ15N, 51 of 64. Offsets are constant within E7 (−226), E6 and E5 (−288 for δ13Corg, −286 for δ15N).
3. **Shifted copy.** In E6 and E5, δ15N[row] = δ13Corg[row + 2] + 31 holds exactly for 27 of 27 pairs. In rows 241 and 242 of E7, the two columns hold the same draw (15, 16) in the same row.
4. **Shared draws.** 66 draws are held by δ13Corg cells and 66 by δ15N cells; 56 by both.
5. **Distribution.** Matched δ13Corg: mean -27.438, SD 0.843; matched δ15N: mean 3.590, SD 0.854 (a uniform over 3 units has SD 0.866). The script also prints the ranges of cores E8, E4, E1, E3 and O5 for comparison.
6. **Core summaries.** For all eight Ross Embayment cores the sheet's δ13Corg mean±SD, rounded to 1 decimal, equals the value in the paper's Supplementary Table 2 (Supplementary Information, file `41467_2025_57085_MOESM1_ESM.pdf`). The four reproduced cores are E2 -27.0±0.7, E5 -27.3±0.7, E6 -28.1±0.6 and E7 -27.3±0.9.
7. **Unreproduced cells.** E2 δ13Corg row 286 (-27.1) and row 290 (-26.6) match no draw; both are printed with one decimal.
8. **Precision.** In the four cores, δ13Corg has 61 cells with 3 decimals, 5 with 2 and 2 with 1; δ15N has 65 with 3 and 3 with 2 (trailing zeros are dropped in the sheet).
9. **TOC/TN** equals TOC% / TN% in 79 of 79 rows of the four cores.

The saved screen of the whole transcribed sheet (`screen/`) reports only seed 123 `r_mt:uniform` blocks (δ13Corg: 15 and 10 values; δ15N: 15 and 10) and no other generator or seed.

## Not explained

- E2 δ13Corg rows 286 and 290 (above). After row 290 the E2 δ13Corg draw index changes from row − 267 to row − 268, which the recipe does not explain.
- The δ13Corg and δ15N draws of E7 and E2 are shuffled in places (e.g. E2 δ15N rows 294-305), and E7's δ15N rows 241-242 hold draws 15 and 16 (the same draws as the δ13Corg cells in those rows), while the rest of E7's δ15N holds draws 20-39. `replay.py` lists the index of each cell, read off the published values rather than predicted.
- Why 79 draws, why these four cores, and why the other cores (E8, E4, E1, E3 and the O cores) are not reproduced by this stream: 6 of their 396 non-blank isotope cells equal a draw (check 1). The screen found no other seed or generator for them.
- Possible explanations are not tested here. The values could be placeholders, filled-in missing values, or something else.

## Open checks

- Whether the values were ever measured: the original instrument output or an earlier deposit (the Methods cite Pangaea only for lithology) was not examined.
- Whether the figures plot these values: Fig. 2 plots core averages of δ13Corg; the figure was not compared pixel by pixel.
- Supplementary Data 10 (source fractions from the end-member model) lists one row for each core row that has a δ13Corg value; the fractions were not recomputed.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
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
| F1B1 | 41467_2025_57085_MOESM4_ESM.xlsx [Supplementary Data 2], column 'δ13Corg (‰, vs PDB)' | — (R's generator) | R: `set.seed(123)`, then `runif(73, -29, -26.0)` | 58–72 | 15 of 15 |
| F1B2 | 41467_2025_57085_MOESM4_ESM.xlsx [Supplementary Data 2], column 'δ15N (‰ vs air)' | — (R's generator) | R: `set.seed(123)`, then `runif(75, 2, 5.0)` | 60–74 | 15 of 15 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC11842605-sediment-core-isotopes.csv` | Supplementary Data 2 transcribed (all 403 rows) |
| `replay.py` | regenerates the 134 cells with NumPy only, writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks (chance level, stream order, shifted copy, core summaries) |
| `compare.csv` | published, generated and diff for the 79 rows of cores E7, E2, E6, E5 |
| `screen/` | saved `rngdetect screen` output for the whole transcribed sheet |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This study was funded by the National Natural Science Foundation of China (Grant Nos. 42476127 and 41821005) and supported by the High-Performance Computing Platform of Peking University. M.L. was also supported by the Fundamental Research Funds for the Central Universities (Grant No. 7100604309) and Laboratory for Earth Surface Processes, Ministry of Education, Peking University. Q.Z. also acknowledges the funding from the China Postdoctoral Science Foundation (2022M720005) and the Beijing Natural Science Foundation (Grant No. 8244068). C.Z. also acknowledges support from Peking University-BHP Carbon and Climate Wei-Ming PhD Scholars (Grant No. WM202409)."
