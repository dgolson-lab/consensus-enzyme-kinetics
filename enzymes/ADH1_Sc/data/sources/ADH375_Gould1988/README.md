# Gould 1988 raw initial rates (rmg.std)

`Gould1988_rmg_raw_rates.csv` holds every wild-type yeast ADH1 initial rate in R. Gould's raw data file `rmg.std` that uses only ethanol, acetaldehyde, NAD+ and NADH, at every pH in the file. It has 1567 rows from 66 of the file's 113 blocks, covering pH 5.5 to 10.0 at 30 °C. The file came from Bryce Plapp. It holds the data behind Gould's PhD thesis (ADH375, Iowa 1988) and Gould & Plapp 1990 (ADH067).

Source: `notebooks/ADH_characterization/Gould_1990/Gould et al. 1990 raw data/rmg.std`. To rebuild the CSV and rerun the checks, run `scripts/extract_gould_rmg.py`.

## Columns

- `dataset` = Gould1988_rmg; `ref_id` = ADH375; `source_location` = the rmg.std block title; `experiment` = block key (the first word of the title).
- `series`: inhibitor level within a product-inhibition block (e.g. "NADH 0.03 mM"). Blank for blocks with no inhibitor column.
- `direction`: EtOH-ox (ethanol + NAD+) or AcH-red (acetaldehyde + NADH). `varied` = the substrate in column A; `inhibitor` = the species in column I.
- `ethanol_mM`, `acetaldehyde_mM`, `NAD_mM`, `NADH_mM`: concentrations in the cuvette in mM, after the unit corrections below. Species not added = 0.
- `rate`: copied exactly from the file. `rate_units` gives the scale in words. `rate_scale` is the factor: ΔA340/min = rate / rate_scale. Where the scale was assumed, `rate_units` says so.
- `enzyme_nN`: enzyme from a thesis figure caption, where one matches. It is known for 6 blocks only.
- `in_thesis`: `yes` for the **38 blocks (944 non-deleted rates, pH 6.0–9.2)** matched directly to published Gould (1988) thesis figures or tables (6 pixel-verified pH 7.3 thesis-figure blocks [Figs. 5A–D, 7A, 9, excluding 4 unplotted ≥1.5 M ethanol rows in Fig. 9], 5 pH 9.0 product-inhibition blocks [Table 6], 23 pH 6.0–9.2 blocks [Tables 10/19, Fig. 11], and 4 NADD normal-NADH control blocks [Table 18]); `no` for the **28 unprinted/unverifiable blocks** (8 noisy early 1983 preliminary pH 7.3 runs, 3 unplotted/superseded 1986–87 blocks including `KBADH1C`, 7 unpublished extreme-pH runs at pH 5.5/9.5/10, and 10 headerless `PH*E` blocks). Downstream evaluation scripts (`prediction_test/`, `model_refit/`, `model_matrix/`, `gould_raw_data/`) filter to `in_thesis == yes`.
- `thesis_match`: exact Gould (1988) thesis figure/table citation for `in_thesis = yes` rows, or explicit exclusion rationale for `in_thesis = no` rows.
- `deleted_in_file` = yes for points in the block's `*DELETE` list (Gould left them out of his fits). They are kept and only flagged (3 rows).
- `digitized` = no (all values typed by Gould). `notes`: the units of columns A and I and every assumption for that block.

## Conditions

All blocks are at 30 °C (block headers and thesis methods).

| pH | Buffer |
|---|---|
| 7.3 | 82.5–83.3 mM potassium phosphate, 40 mM KCl (the "physiological" buffer) |
| 5.5–9.2 | 10 mM sodium pyrophosphate, titrated with H3PO4, with sodium phosphate added to ionic strength 0.1 (Gould 1990 methods; thesis Table 1) |
| 9.2 "C" blocks, 9.5, 10 | sodium carbonate/bicarbonate, ionic strength 0.1 (methods: carbonate above pH 9.2) |
| 9.0 (blocks ending 9H1) | header: 10 mM sodium pyrophosphate, 0.5 mM EDTA; thesis Table 6 calls it pyrophosphate–phosphate |

The pH-series blocks do not name their buffer, except where a header says "pyrophosphate" or "carbonate". The buffer column gives the buffer the methods prescribe for that pH.

## What is included

| Group (blocks) | pH | Design | Unit corrections and assumptions |
|---|---|---|---|
| 17 pH 7.3 blocks (KAKIQ1 … ETHSATH1) | 7.3 | all four product-inhibition patterns, NADH vs ethanol (KBKIQ), ethanol 2 mM–2 M (ETHSATH1) | Curation copied unchanged from `Gould_1990_rmg_extraction.ipynb`. KQKIA1: A and I labelled mM but are µM. KPKIB1: I labelled µM but is mM. KPKIB3: A labelled µM but is mM. ETHSATH1: ethanol column in M. KPADH1 has no header, so its conditions are assumed from KPADH1C. KBADH1: header ethanol levels do not match the data. KQADH1C header says 5 mM acetaldehyde, but thesis Fig. 5B says 4 mM. The header value is used. |
| KAKIQ55, 60, 65, 70, 75, 80, 85, 92P, 92C, 95, 10 | 5.5–10 | EtOH-ox, NAD+ varied, NADH inhibitor, 200 mM ethanol | A and I in mM (KAKIQ70 header says "all numbers entered as mM"). KAKIQ65 does not state the rate scale; x100 assumed. KAKIQ10 header is a copy of KAKIQ95, so pH 10 comes from the name only. |
| KQKIA55, 6, 65, 7, 75, 8, 85, 92 | 5.5–9.2 | AcH-red, NADH varied, NAD+ inhibitor, 4 mM acetaldehyde (4.16 in KQKIA65) | Headers write NADH as "mM", but the values are µM. KQKIA7 is the exception: its NADH is entered in mM. KQKIA55 header is a copy of KQKIA6. |
| KP55, 6, 65, 7, 75, 8, 85, 92C, 92P, 95, 10 | 5.5–10 | AcH-red, acetaldehyde 0.185–5 mM, 0.21 mM NADH | Rate x1 for pH 5.5–8 as stated. x100 assumed for KP92C, KP92P and KP10 against their headers, and for KP95 (no header). |
| PH6E, 65E, 7E, 75E, 8E, 85E, 7PE, 9E, 95E, 9CE | 6–9.5 | EtOH-ox, ethanol 15–400 mM | **No headers.** Assumed: wild type, ethanol, 2 mM NAD+, rate x100, pH from the name. |
| KQKIA9H1, KPKIB9H1, KBKIP9H1, KBKIP9BH1, KAKIQ9H1 | 9.0 | the four product-inhibition patterns | KQKIA9H1: NAD+ labelled µM but is mM. KBKIP9BH1: acetaldehyde labelled µM but is mM. KPKIB9H1: the inhibitor line reads "mM NAD", but the inhibitor is ethanol. |
| WTV2H6, WTV2H7, WTV2H8, WTV2H92 | 6.0–9.2 | AcH-red, acetaldehyde 1–10 mM, NADH fixed | These are the normal-NADH controls of the NADD isotope pairs (thesis Table 18). WTV2H7 header says pH 6.0, but 7.2 is used (paired WTV2D7 header, same-day assay, Table 18). Buffer is assumed. |

Every unit choice was checked against the data. Every block's no-inhibitor Km falls in a plausible range: Km(NAD+) 0.14–0.9 mM, Km(NADH) 0.03–0.6 mM, Km(acetaldehyde) 0.4–2.3 mM, Km(ethanol) 14–80 mM. The pH trends match thesis Table 10 for wild type.

The pH 7.3 subset reproduces `../gould_raw_data/wild_type_rates_pH7.3.csv` row by row: 582 rows, the same concentrations and rates.

## Excluded blocks (47)

| Blocks | Reason |
|---|---|
| HE604, HE656, HE707, HE757, HE801, HE849, HE897, HE955, HE709 | Probably the Arg-47 (H47R) mutant. No enzyme is named. Apparent Km(ethanol) falls from 145 to 46 mM with pH, and Vmax rises 9-fold from pH 6 to 9.5. Both match thesis Table 10 for Arg-47. Wild type has Km 18–79 mM and a 2-fold Vmax rise. |
| HBUOH605, 660, 709, 758, 804, 850, 895, 956, 708, 92 | Butanol substrate. Their Vmax-vs-pH profile also matches Arg-47. |
| PH6B, PH65B, PH7B, PH75B, PH8B, PH85B, PH7PB, PH9B, PH95B, PH9CB | Butanol substrate (wild type). |
| PYRADH1, PYRADH1B | Pyrazole dead-end inhibition. |
| H1PYRUC, H1PYRUC2, H1PYRUC3, H1PYRUC4 | Pyrazole-vs-NAD+ dead-end series. H1PYRUC itself is the uninhibited part. |
| NP25 | Pyrazole, stopped-flow NAD+ binding (not steady-state rates). |
| TFEETH | Trifluoroethanol dead-end inhibition. |
| KPKIBBT9, KPKIBBT9C, KBKIPBT9, KQKIABT9, KAKIQBT9 | Butanol/butyraldehyde product-inhibition series. Only KPKIBBT9 has a header. |
| QUICK | No header and unknown conditions. It sits within the butanol series. |
| WTV2D89, WTV2D6, WTV2D7, WTV2D8 | Deuterated coenzyme (NADD). |

Some excluded dead-end blocks contain uninhibited rows that are plain wild-type ethanol/NAD+ data at pH 7.3: H1PYRUC (9 rows), the pyrazole = 0 rows of PYRADH1 and PYRADH1B, and the TFE = 0 rows of TFEETH. They could be added later if wanted.

## Doubts

- **PH\*E series:** NAD+ concentration, rate scale, buffer for PH7PE and PH9CE, and even the substrate are inferred, not stated. Its apparent Km(ethanol) (35–80 mM) is higher than the wild-type Kb in thesis Table 10 (18–79 mM, falling faster with pH). The NAD+ level may be lower than 2 mM, or the A column may not be what it seems. Use it with care, or fit it with a free NAD+ level.
- **Rate scale in the KP series:** for KP92C, KP92P and KP10, x100 overrides the header. With x1 the rates would use up the NADH in under two minutes, or jump 25-fold between pH 9.5 and 10. Fits with one free scale per block are unaffected.
- **HE series assigned to Arg-47** from kinetics alone. If it is in fact wild type, it is a second ethanol pH series (probably 10 mM NAD+, ethanol 15–200 mM, as in Gould 1990 Table II).
- **pH taken from the block name, not the header:** KAKIQ10, KQKIA55 and KP10 have copied headers. KP65 and KAKIQ95 give no pH in the header. WTV2H7's header says 6.0.
- The pH 7.3 caveats from the earlier curation still apply: KPADH1's conditions are assumed, KBADH1's header does not match its data, and KBADH1C's rates are about half what its stated enzyme amount predicts.
- Enzyme amounts are unknown for 60 of the 66 blocks, so each block needs its own scale factor in a fit.
