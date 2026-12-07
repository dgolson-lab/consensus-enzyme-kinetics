# Per-paper extraction template: yeast ADH1 literature survey

Read `literature/ADH/ADH_literature_review_approach.md` §3 and §4 before starting. They explain *why* each field
below matters. This template is how those rules are applied to one paper at a time.

## Ground rules

1. **Literature only.** Do not open anything under `models/`, `notebooks/`, `data/` or `src/`, and do not compare
   with any of our own fitted values. The survey must be assembled independently of our data.
   **This includes framing.** Never write "our direction", "our pH", "our temperature", "relevant to our assays",
   "closer to ours" or similar, even though the approach doc mentions the conditions of our own system. Describe
   relevance in literature terms only: "acetaldehyde-reduction direction", "temperature dependence", "pH 7.3".
2. **Only what the paper says.** If a condition is not stated, write `n.s.` Do not infer, do not fill in "typical"
   values. If a paper says "as described previously", record the citation and mark the field `via <ref>`.
3. **Every number gets a location**: Table n / Fig. n / page n (journal page number if printed, else PDF page).
4. **Check numbers against the page image.** Text was extracted from the PDF and older scans garble digits,
   exponents, ± signs, µ/m prefixes and Greek letters. For every value you put in the values CSV, confirm it by
   viewing the PDF page with the Read tool (`pages` parameter). Note any value you could not confirm.
5. **Organism and isozyme on every number.** Many papers report horse-liver ADH, yeast ADH2/ADH3, other organisms or
   mutants alongside yeast ADH1 wild type. Only yeast values go in the values CSV; give each row its source enzyme.
6. **Direction on every kinetic number**: `EtOH-ox` (ethanol + NAD+ →) or `AcH-red` (acetaldehyde + NADH →), or the
   alternative substrate used.
7. **Turnover convention on every kcat/V**: per subunit, per active site, per tetramer, or `n.s.`. If the paper gives
   a specific activity and a molecular mass, say which mass it used.
8. **Values quoted from other papers** go in the CSV with `secondary=yes` and the cited source. They are leads, not
   values. In comparison tables that mix sources: yeast columns taken from another paper → `secondary=yes`;
   non-yeast columns (horse, human, ...) → excluded from the CSV (mention in the md if relevant).
9. **Reviews** (e.g. Leskovac 2002): every value is `secondary=yes`. The main product of a review is §10 — the map
   from each quoted value to its primary source.
10. **Recompute what the paper prints.** Any derived or composite constant (Haldane Keq, KiaKb/Ka, rate constants
   calculated from steady-state constants, specific activity ↔ turnover) — recompute it from the paper's own
   primary numbers and report mismatches in §7.
11. **Page numbers are journal page numbers** where printed; otherwise PDF page, marked `PDF p.n`. Note if the PDF
   starts with the tail of a previous article.

## Output 1: `<ref_id>_<FirstAuthor><Year>.md`

```
# <ref_id> — <Authors> <Year>. <Title>. <Journal> <vol>:<pages>

## 1. Enzyme
- Organism / isozyme / wild type or mutants:
- Source: supplier and catalogue no., or purified from (strain), or recombinant (host, tag)
- Purification / repurification; stated purity; stated specific activity (units, conditions):
- Molecular mass used (subunit / tetramer) and active-site titration, if any:
- Zinc / metal content, if stated:

## 2. Reaction conditions  (one row per distinct assay; n.s. where not stated)
| Assay | Direction | T (°C) | Buffer, pH, ionic strength | Additives (EDTA, KCl, ...) | Substrate ranges | Coenzyme ranges | [E] | Detection (spectro/fluoro; λ, ε used, path length; highest [NADH]) | Rate determination |

## 3. Reagents and handling
- Acetaldehyde handling stated? yes / no / ambiguous (quote partial statements, e.g. "substrates were distilled"):
- Acetaldehyde: source, purification (distilled?), stock preparation, storage, standardisation
  (enzymatic? assumed?), any hydrate correction:
- Ethanol / NAD+ / NADH: source, purity, how concentration was determined:
- Background NADH loss or blank correction:

## 4. Method chain
- "As described previously" → cited paper (and whether it is in our list: check
  `literature/ADH/ADH_merged_references.csv` by author/year/title):

## 5. What was measured and how it was analysed
For each parameter set: kinetic model/mechanism fitted (ordered / random / Theorell-Chance / iso, rate equation,
dead-end complexes, substrate-inhibition term), steady-state vs rapid-equilibrium, fitting method (double
reciprocal / secondary plots / nonlinear, program e.g. Cleland's), how errors are reported.

## 6. Key results (prose, short)
The 3-8 findings that matter for a kinetic model, each with its location.

## 7. Consistency checks
- **Haldane.** Convention for this survey: Keq = [AcH][NADH][H+] / ([EtOH][NAD+]) in M (ethanol-oxidation
  direction, [H+] included). Report: (a) the paper's own Haldane expression verbatim, (b) your recomputation from
  the paper's primary constants with the arithmetic, (c) the reference Keq the paper compares against, with its
  source and stated T and pH, (d) the ratio. If the paper lacks constants for one direction, say so.
- Recompute every derived/composite constant the paper prints (rule 10).
- Specific activity ↔ turnover conversions, unit checks, anything that does not add up.

## 7b. Isotope effects (substrate, coenzyme and solvent)
Record every isotope experiment, in full, even when it is not the paper's main topic:
- **Which label and where**: [1,1-²H₂]ethanol / ethanol-d₅ / [1-²H]acetaldehyde / (4R)- or (4S)-[4-²H]NADH
  (NADD) / tritium / ¹³C; how it was made, its isotopic purity, and how the stereochemistry was assigned.
- **Solvent isotope effects (D₂O)**: mole fraction(s) of D₂O used; whether a **proton inventory** (rate vs
  atom fraction n of D₂O) was measured, at how many n values, and the model fitted (linear = one proton,
  curved/Gross–Butler with fractionation factors φ); how **pD** was set (pH-meter reading + 0.4 or other
  correction, stated or n.s.); whether buffers, coenzymes and substrates were pre-exchanged in D₂O; whether
  viscosity controls (glycerol/sucrose) were used to separate viscosity from isotope effects.
- **Which kinetic parameter** each isotope effect is on (ᴰV, ᴰ(V/K), on which substrate, ᴰKd ...), its
  direction, pH/pD and T, and any intrinsic isotope effect or commitment factors derived from it.
- Record isotope effects in the values CSV with `quantity` = `isotope_effect` (substrate/coenzyme label) or
  `solvent_isotope_effect` (D₂O); put the label and parameter in `symbol_in_paper` (e.g. `D2O(V1/Kb)`,
  `D(V1)`), the D₂O fraction in `limb_or_condition`, and fractionation factors as `ratio_or_derived`.
- **Every isotope dataset that is plotted or tabulated at several D₂O fractions, pD values or temperatures is a
  refittable dataset — list it in §8**, with the number of points and whether raw rates or only ratios are given.

## 8. Refittable datasets
| Fig/Table | What it contains (axes, conditions, number of points) | Why it is worth re-extracting |

## 9. What this assay could not detect
(e.g. product inhibition by a product that is held near zero; acetaldehyde loss; hydrate kinetics)

## 10. References worth chasing
Cited primary papers with yeast ADH data that are NOT in `ADH_merged_references.csv`, with why.

## 11. Ambiguities and unresolved points
Values you could not confirm on the page image, contradictions inside the paper (e.g. abstract vs table),
unclear conventions.

## 12. Cross-paper notes (optional)
Agreements or disagreements with other *literature* papers you have read (never with our own data).
```

## Output 2: `<ref_id>_values.csv`

UTF-8, header row, quoted properly. One row per reported number for **yeast** enzymes (wild type and mutants).

```
ref_id,quantity,symbol_in_paper,value,error,units,enzyme,wt_or_mutant,direction,substrate,cosubstrate,cosubstrate_conc,T_C,pH,buffer,ionic_strength_or_salts,limb_or_condition,mechanism_fitted,turnover_convention,derivation,location,secondary,cited_source,confirmed_on_page_image,notes
```

- `quantity` from this vocabulary where possible: `kcat`, `V/Et`, `specific_activity`, `Km`, `Kd`, `Ki`, `Kis`,
  `Kii`, `Kia`, `Kib`, `Kip`, `Kiq` (Cleland notation as used), `Dalziel_coefficient` (φ0, φ1, φ2, φ12 and primed
  forms; put the symbol in `symbol_in_paper`), `kon`, `koff`, `k_rate_constant`, `kcat/Km`, `Keq`, `pKa`,
  `isotope_effect`, `Ea`, `deltaH`, `deltaS`, `MW_subunit`, `MW_tetramer`, `Zn_per_subunit`, `T_opt`, `pH_opt`,
  `ratio_or_derived` (anything else).
- `direction`: `EtOH-ox`, `AcH-red`, `<alt substrate>-ox/-red`, or `n/a (binding)` / `n/a (dead-end)` /
  `n/a (structural)` for quantities that are not a reaction rate.
- `limb_or_condition`: for pH-profile fits, which limb or limiting value (`low-pH limit`, `high-pH limit`, `pK`);
  otherwise any condition that distinguishes rows (e.g. `[EtOH] > 200 mM`).
- `derivation`: `measured` / `fitted` / `calculated` (from other constants; say which in notes) / `quoted`.
- Values printed as "undefined", "n.d." or "—": include the row with `value` empty and the printed word in notes.
- `notes`: keep short; put a per-table default note in the md (§2 or §6) and refer to it rather than repeating.
  For a named microscopic rate constant use `k_rate_constant` and put the symbol (k1, k-2, ...) in `symbol_in_paper`.
- `enzyme`: e.g. `yeast ADH1 (commercial, Sigma)`, `yeast ADH1 recombinant`, `yeast ADH2`, `yeast ADH (isozyme n.s.)`.
- `confirmed_on_page_image`: `yes` / `no` (say why in notes).
- Keep the paper's own units; do not convert.


---

## Digitized Figure Data Schema (`*_digitized.csv`)

Every CSV containing data points digitized from a published chart MUST preserve full two-stage provenance on every row:

1. **Original chart coordinates & axis units** (for direct verification against `overlays/*.png`):
   - `plot_x`, `plot_x_label` — numeric x-coordinate and axis label/units exactly as plotted on the original figure (e.g., `1/[ethanol] (M^-1)`, `[ethanol] (M)`, `pH`).
   - `plot_y`, `plot_y_label` — numeric y-coordinate and axis label/units exactly as plotted (e.g., `1/v (min/OD)`, `e/v0 (s)`, `log10(V1/Kb)`).
2. **Standardized analysis columns** (consistent SI/biochemical units: `mM`, `s`, `s^-1`, `°C`):
   - Substrate/coenzyme concentrations (`ethanol_mM`, `acetaldehyde_mM`, `NAD_mM`, `NADH_mM`) and `rate` + `rate_units` (or `value` + `units`).
3. **Explicit conversion provenance (`conversion_note`):**
   - Plain-text formula describing exactly how each standardized column was derived from `(plot_x, plot_y)` (e.g., `ethanol_mM = 1000 / plot_x; rate = 1 / plot_y`, plus whether nominal caption concentrations were snapped).
