"""Shared directory paths for the ADH1_Sc analysis pipeline."""
from pathlib import Path
import sys

ANALYSIS_DIR = Path(__file__).resolve().parent
ENZYME_DIR = ANALYSIS_DIR.parent
DATA_DIR = ENZYME_DIR / "data"
SCREENING_DIR = DATA_DIR / "screening"
SUMMARY_DIR = DATA_DIR / "summary"
SOURCES_DIR = DATA_DIR / "sources"
MODELS_DIR = ENZYME_DIR / "models"
RESULTS_DIR = ENZYME_DIR / "results"
FIGURES_DIR = ENZYME_DIR / "figures"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

SOURCE_FILES = {
    "Abuin2008_fig2_digitized.csv": "ADH162_Abuin2008/Abuin2008_fig2_digitized.csv",
    "Backlin1958_equilibria.csv": "ADH378_Backlin1958/Backlin1958_equilibria.csv",
    "Dickenson1975a_T1-3_constants.csv": "ADH010_Dickenson1975/Dickenson1975a_T1-3_constants.csv",
    "Dickenson1978_figs_digitized.csv": "ADH377_Dickenson1978/Dickenson1978_figs_digitized.csv",
    "Dickinson1973_figs_digitized.csv": "ADH008_Dickinson1973/Dickinson1973_figs_digitized.csv",
    "Gould1988_rmg_raw_rates.csv": "ADH375_Gould1988/Gould1988_rmg_raw_rates.csv",
    "Gould1988_T10_T19_constants.csv": "ADH375_Gould1988/Gould1988_T10_T19_constants.csv",
    "wild_type_rates_pH7.3.csv": "ADH375_Gould1988/wild_type_rates_pH7.3.csv",
    "Gould1990_fig1_digitized.csv": "ADH067_Gould1990/Gould1990_fig1_digitized.csv",
    "Hayes1954_equilibria.csv": "ADH001_Hayes1954/Hayes1954_equilibria.csv",
    "Klinman1975_TII_constants.csv": "ADH015_Klinman1975/Klinman1975_TII_constants.csv",
    "MuellerHill1964_figs_digitized.csv": "ADH373_MuellerHill1964/MuellerHill1964_figs_digitized.csv",
    "Plapp2023_S1_constants.csv": "ADH351_Plapp2023/Plapp2023_S1_constants.csv",
    "Plapp2024_S4S_constants.csv": "ADH357_Plapp2024/Plapp2024_S4S_constants.csv",
    "Plapp2024_T2_isotope_effects.csv": "ADH357_Plapp2024/Plapp2024_T2_isotope_effects.csv",
    "ADH357_Fig3A_pL_profiles.csv": "ADH357_Plapp2024/ADH357_Fig3A_pL_profiles.csv",
    "ADH357_Fig4_proton_inventory.csv": "ADH357_Plapp2024/ADH357_Fig4_proton_inventory.csv",
    "Wratten1963_figs_digitized.csv": "ADH003_Wratten1963/Wratten1963_figs_digitized.csv",
}


def source_csv(name: str) -> Path:
    if name in SOURCE_FILES:
        return SOURCES_DIR / SOURCE_FILES[name]
    raise KeyError(f"Unknown source CSV: {name}")


def add_stage_paths() -> None:
    for d in [
        ANALYSIS_DIR,
        ANALYSIS_DIR / "02_hierarchical_fit",
        ANALYSIS_DIR / "04_existing_models",
        ANALYSIS_DIR / "06_global_refit",
    ]:
        s = str(d)
        if s not in sys.path:
            sys.path.insert(0, s)
