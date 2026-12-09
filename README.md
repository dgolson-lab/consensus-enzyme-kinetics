# Consensus Enzyme Kinetics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25022181.svg)](https://doi.org/10.5281/zenodo.25022181)

Curated primary literature datasets, thermodynamically consistent executable kinetic models (**Antimony** `.ant` and **SBML Level 3 Version 2** `.xml`), and reproducible analysis pipelines for central-metabolism enzymes.

- **Archival Zenodo DOI (all versions / latest):** `https://doi.org/10.5281/zenodo.25022181` (`v0.9.0`: `https://doi.org/10.5281/zenodo.25022182`)

Each enzyme lives in a self-contained directory under `enzymes/` so new enzymes can be added using the same curation, thermodynamic-consistency, model-benchmarking, and validation standards.

## Enzymes Included

| Enzyme | Organism | UniProt / EC | Primary Models | Status |
|---|---|---|---|---|
| [`ADH1_Sc`](enzymes/ADH1_Sc/) | *Saccharomyces cerevisiae* | P00330 / EC 1.1.1.1 | `ADH1_Sc.ant`, `ADH1_Sc.xml` | Manuscript in preparation (*The FEBS Journal*) |

## Repository Structure

```text
consensus-enzyme-kinetics/
├── README.md                  # Framework overview and enzyme index
├── LICENSE                    # MIT (code) + CC BY 4.0 (curated data & models)
├── CITATION.cff               # Citation metadata
├── requirements.txt           # Shared Python dependencies
├── templates/                 # Reusable data-extraction schemas
└── enzymes/
    └── ADH1_Sc/               # Self-contained Saccharomyces cerevisiae ADH1 package
        ├── models/            # Consensus models + Antimony versions of all published models
        ├── data/              # Screening logs, summary CSVs, and per-source folders
        ├── analysis/          # Numbered reproducible scripts (01–07)
        ├── results/           # Generated summary CSV tables
        └── figures/           # Generated publication figures
```

## Quick Start

```bash
pip install -r requirements.txt
python enzymes/ADH1_Sc/models/verify_models.py
python enzymes/ADH1_Sc/run_all.py
```

## Licensing & Attribution

- **Code:** MIT License (see [`LICENSE`](LICENSE)).
- **Curated datasets, Antimony/SBML models, and documentation:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Third-party verification overlays** (`data/sources/*/overlays/`): Excluded from CC BY 4.0; underlying original figure panels remain copyright of their respective publishers.
