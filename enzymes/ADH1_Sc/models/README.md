# Yeast ADH1 Kinetic Models (`ADH1_Sc`)

All models use consistent units (`mM`, `s`, `°C`, `kJ mol⁻¹`) unless noted. Run `python verify_models.py` to validate every Antimony and SBML file in Tellurium.

## Consensus Models (Recommended)

| File | Description |
|---|---|
| `ADH1_Sc.ant` / `ADH1_Sc.xml` | **Primary consensus model (M4):** Hierarchical multi-study core (pH 6.0–9.2, 15–43 °C, Haldane-enforced corrected $K_{\text{eq}}$) plus globally refitted partial ethanol inhibition ($K_{ib}(7.3)=49.6\text{ mM}$, $-0.143$/pH, $K_{ib2}=181\text{ mM}$), acetaldehyde inhibition ($K_{ip}=5.37\text{ mM}$), and dead-end $E\cdot\text{EtOH}$ ($K_{eb}=874\text{ mM}$). |
| `ADH1_Sc_constants_only.ant` / `.xml` | **Stage 1 constants-only consensus core (M0):** Same core, pH splines, Arrhenius energies, and thermodynamics prior to global inhibition refitting. |

## Published & Reference Models (`published/`)

Standalone Antimony (`.ant`) implementations of every published and comparison model described in the manuscript (Tables 3, 6, 7, S4, and Figures 3 & 9):

- **Steady-state experimental references:** `Ganzhorn1987.ant`, `Gould1990.ant`, `Dickenson1975.ant`
- **BioModels / yeast glycolysis models:** `Teusink2000_BIOMD0000000064.ant`, `Pritchard2002_BIOMD0000000172.ant`, `Conant2007_BIOMD0000000176.ant`, `Bruck2008_MODEL1011010000.ant`, `vanEunen2012_MODEL1403250001.ant`, `Smallbone2013_MODEL1303260014.ant` (also Messiha 2014 `BIOMD0000000503`), `Hynne2001_BIOMD0000000061.ant`
- **Elementary-step models:** `Leskovac2002_Table4_elementary.ant` (Table 4 KINSIM/FITSIM constants), `Gould1988_elementary_fit.ant` (minimal 8-step Ordered Bi-Bi fit to Gould's 192 thesis-verified pH 7.3 rates; Table 7)
