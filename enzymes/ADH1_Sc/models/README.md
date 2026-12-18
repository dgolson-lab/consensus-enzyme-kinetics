# Yeast ADH1 Kinetic Models (`ADH1_Sc`)

All 15 Antimony kinetic models described in the manuscript live in one self-contained file, **`ADH1_Sc.ant`**, accompanied by SBML Level 3 Version 2 exports of the two primary consensus models (`ADH1_Sc.xml` and `ADH1_Sc_constants_only.xml`). All models use consistent units (`mM`, `s`, `°C`, `kJ mol⁻¹`). The primary consensus model (`ADH1_Sc.xml`) is deposited in BioModels under accession **[MODEL2612160001](https://www.ebi.ac.uk/biomodels/MODEL2612160001)**.

Run `python verify_models.py` to validate all 15 Antimony models, modular imports, the protein-to-active-site helper function, Haldane equilibrium zero-flux, and both SBML exports in Tellurium.

## Files

| File | Description |
|---|---|
| `ADH1_Sc.ant` | **Unified self-contained Antimony library (15 models):** Shared equilibrium (`Keq`), temperature, pH-spline, protein-to-active-site helper, and modular rate-law functions, followed by the primary consensus models and all published comparison models. `model *ADH1_Sc` is marked as the default model loaded by `te.loada("ADH1_Sc.ant")`. |
| `ADH1_Sc.xml` | **Primary consensus model (M4), SBML Level 3 Version 2:** Hierarchical multi-study core (pH 6.0–9.2, 15–43 °C, Haldane-enforced corrected $K_{\text{eq}}$) plus globally refitted partial ethanol inhibition ($K_{ib}(7.3)=49.6\text{ mM}$, $-0.143$/pH, $K_{ib2}=181\text{ mM}$), acetaldehyde inhibition ($K_{ip}=5.37\text{ mM}$), and dead-end $E\cdot\text{EtOH}$ ($K_{eb}=874\text{ mM}$). |
| `ADH1_Sc_constants_only.xml` | **Stage 1 constants-only consensus core (M0), SBML Level 3 Version 2:** Identical core, pH splines, Arrhenius energies, and thermodynamics prior to global inhibition refitting. |
| `verify_models.py` | Automated Tellurium + libAntimony validation suite for all 15 models and both SBML files. |

## Models Included in `ADH1_Sc.ant`

- **Section 5 — Primary Consensus Models (2):**
  - `ADH1_Sc` *(default, marked `*`)* — Final consensus model (**M4**).
  - `ADH1_Sc_constants_only` — Stage 1 constants-only core (**M0**).
- **Section 6A — Single-Paper Steady-State Cleland Models (4):**
  - `ADH1_Gould1990`, `ADH1_Ganzhorn1987`, `ADH1_Pal2009_Scb`, `ADH1_Dickenson1975`
- **Section 6B — Public-Repository (BioModels) Yeast Glycolysis Models (7):**
  - `ADH1_Teusink2000` (`BIOMD0000000064`), `ADH1_Pritchard2002` (`BIOMD0000000172`), `ADH1_Conant2007` (`BIOMD0000000176`), `ADH1_Bruck2008` (`MODEL1011010000`), `ADH1_vanEunen2012` (`MODEL1403250001`), `ADH1_Smallbone2013` (`MODEL1303260014` / `BIOMD0000000503`), `ADH1_Hynne2001` (`BIOMD0000000061`)
- **Section 6C — Elementary-Step Mechanistic Models (2):**
  - `ADH1_Leskovac2002_elementary` (Leskovac et al. 2002 Table 4 KINSIM/FITSIM constants), `ADH1_Gould1988_elementary` (minimal 8-step Ordered Bi-Bi fit to Gould 1988 192 thesis-verified pH 7.3 rates)

## Quick Start

```python
import antimony, tellurium as te

# Default consensus model (M4)
r = te.loada("ADH1_Sc.ant")
r.pH = 7.0; r.T_C = 25.0
res = r.simulate(0, 60, 100)

# Any other model in ADH1_Sc.ant (e.g., M0 or a published comparison model)
antimony.clearPreviousLoads()
antimony.loadAntimonyFile("ADH1_Sc.ant")
r_m0 = te.loadSBMLModel(antimony.getSBMLString("ADH1_Sc_constants_only"))
```
