# *Saccharomyces cerevisiae* ADH1 Consensus Kinetic Model (`ADH1_Sc`)

Accompanying repository for **Olson & Plapp (2026), *"A consensus kinetic model for yeast ADH1"*** (UniProt `P00330`, EC `1.1.1.1`).

## Primary Deliverable Models (`models/`)

- **`models/ADH1_Sc.ant` / `models/ADH1_Sc.xml`** — Final consensus kinetic model (**M4**): Haldane-consistent Ordered Bi-Bi rate law across pH 6.0–9.2 and 15–43 °C with pH-dependent partial ethanol inhibition ($K_{ib}(7.3) = 49.6\text{ mM}$, $-0.143$/pH, $K_{ib2} = 181\text{ mM}$), acetaldehyde inhibition ($K_{ip} = 5.37\text{ mM}$), and dead-end $E\cdot\text{EtOH}$ ($K_{eb} = 874\text{ mM}$). Achieves **23% RMS error** (**24% paper-left-out**) across 33 literature datasets (1,567 data points) vs. 67–108% for published BioModels/literature models.
- **`models/ADH1_Sc_constants_only.ant` / `.xml`** — Stage 1 constants-only core model (**M0**).
- **`models/published/`** — Standalone Antimony (`.ant`) implementations of all published steady-state, BioModels, and elementary-step comparison models described in Tables 3, 6, 7, S4, and Figures 3 & 9.

## Curated Literature Data (`data/`)

- **`data/screening/`** — Bibliographic screening (`ADH_merged_references.csv`, BRENDA & UniProt exports, `paper_quality.csv` Tier A/B/C grading across 57 sources).
- **`data/summary/`** — Consolidated factual CSVs (`ADH_all_values.csv`, `constants.csv`, `goldberg_keq.csv`, `equilibrator_adh_training_data.csv`, `enzyme_stability.csv`, `existing_models.csv`).
- **`data/sources/<ref_id>_<FirstAuthor><Year>/`** — 60 per-paper/thesis folders containing human-verified `values.csv` tables, digitized rate CSVs, affine axis calibrations (`calib/*.json`), and verification overlays (`overlays/*.png`).

## Reproducing All Analyses

```bash
# Validate all 14 Antimony models and 2 SBML Level 3 Version 2 files (requires tellurium)
python models/verify_models.py

# Run all 16 analysis, fitting, benchmarking, and figure-generation steps
python run_all.py
```

Outputs are written to `results/` (CSV/JSON) and `figures/` (PNG/SVG/PDF).
