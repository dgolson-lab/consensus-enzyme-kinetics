# *Saccharomyces cerevisiae* ADH1 Consensus Kinetic Model (`ADH1_Sc`)

Accompanying repository for **Olson & Plapp (2026), *"A consensus kinetic model for yeast ADH1"*** (UniProt `P00330`, EC `1.1.1.1`).

## Primary Deliverable Models (`models/`)

- **`models/ADH1_Sc.ant`** — Unified, self-contained Antimony library containing all **15 models** described in the manuscript (shared equilibrium, temperature, pH-spline, protein-to-active-site helper, and rate-law functions, followed by the primary consensus models and all published comparison models). Loading `models/ADH1_Sc.ant` directly in Tellurium (`te.loada`) loads **`ADH1_Sc` (M4)** by default: Haldane-consistent Ordered Bi-Bi rate law across pH 6.0–9.2 and 15–43 °C with pH-dependent partial ethanol inhibition ($K_{ib}(7.3) = 49.6\text{ mM}$, $-0.143$/pH, $K_{ib2} = 181\text{ mM}$), acetaldehyde inhibition ($K_{ip} = 5.37\text{ mM}$), and dead-end $E\cdot\text{EtOH}$ ($K_{eb} = 874\text{ mM}$). Achieves **23% RMS error** (**24% paper-left-out**) across 33 literature datasets (1,567 data points) vs. 67–108% for published BioModels/literature models.
- **`models/ADH1_Sc.xml` & `models/ADH1_Sc_constants_only.xml`** — Validated SBML Level 3 Version 2 exports of the final consensus model (**M4**) and Stage 1 constants-only core (**M0**).
- **Published comparison models inside `models/ADH1_Sc.ant` (Section 6)** — All single-paper steady-state Cleland (`ADH1_Gould1990`, `ADH1_Ganzhorn1987`, `ADH1_Pal2009_Scb`, `ADH1_Dickenson1975`), BioModels glycolysis (`ADH1_Teusink2000`, `ADH1_Pritchard2002`, `ADH1_Conant2007`, `ADH1_Bruck2008`, `ADH1_vanEunen2012`, `ADH1_Smallbone2013`, `ADH1_Hynne2001`), and elementary-step (`ADH1_Leskovac2002_elementary`, `ADH1_Gould1988_elementary`) models from Tables 3, 6, 7, S4, and Figures 3 & 9.

## Curated Literature Data (`data/`)

- **`data/screening/`** — Bibliographic screening (`ADH_merged_references.csv`, BRENDA & UniProt exports, `paper_quality.csv` Tier A/B/C grading across 57 sources).
- **`data/summary/`** — Consolidated factual CSVs (`ADH_all_values.csv`, `constants.csv`, `goldberg_keq.csv`, `equilibrator_adh_training_data.csv`, `enzyme_stability.csv`, `existing_models.csv`).
- **`data/sources/<ref_id>_<FirstAuthor><Year>/`** — 60 per-paper/thesis folders containing human-verified `values.csv` tables, digitized rate CSVs, affine axis calibrations (`calib/*.json`), and verification overlays (`overlays/*.png`).

## Reproducing All Analyses

```bash
# Validate all 15 Antimony models (in ADH1_Sc.ant) and 2 SBML Level 3 Version 2 files (requires tellurium)
python models/verify_models.py

# Run all 16 analysis, fitting, benchmarking, and figure-generation steps
python run_all.py
```

Outputs are written to `results/` (CSV/JSON) and `figures/` (PNG/SVG/PDF).
