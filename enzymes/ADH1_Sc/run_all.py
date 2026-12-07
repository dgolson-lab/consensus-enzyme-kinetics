"""Run the complete reproducible ADH1_Sc analysis pipeline end-to-end."""
import subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

STEPS = [
    ("01a Thermodynamics comparison", "analysis/01_thermodynamics/compare_keq.py"),
    ("01b Figure 1 (Keq vs T & I)", "analysis/01_thermodynamics/make_fig1_keq.py"),
    ("01c Figure S1 (eQuilibrator audit)", "analysis/01_thermodynamics/plot_equilibrator_outlier.py"),
    ("02a Hierarchical pH/T regression (Figs 5-6, Fig S2, Table 4-5)", "analysis/02_hierarchical_fit/analyse.py"),
    ("02b pH curve cross-validation (Table S2)", "analysis/02_hierarchical_fit/choose_pH_curve.py"),
    ("02c Rate-level vs constant-level fit (Table S3)", "analysis/02_hierarchical_fit/rate_level_fit.py"),
    ("02d All 30 sources normalized & vs pH (Fig 7, Fig S3)", "analysis/02_hierarchical_fit/plot_all_sources.py"),
    ("02e Unnormalized sources (Fig 4)", "analysis/02_hierarchical_fit/plot_unnormalized_sources.py"),
    ("03a Buffer & ionic strength comparison (Fig S4)", "analysis/03_buffer_and_stability/compare_buffers.py"),
    ("03b Enzyme stability synthesis (Fig S6)", "analysis/03_buffer_and_stability/make_stability.py"),
    ("04  Published models comparison (Fig 3, Table 3, Table S4)", "analysis/04_existing_models/compare_existing_models.py"),
    ("05  Elementary vs steady-state on Gould pH 7.3 (Table 7)", "analysis/05_elementary_vs_ss/fit_elementary_vs_ss.py"),
    ("06a Blind prediction of raw & digitized rates", "analysis/06_global_refit/predict_rate_datasets.py"),
    ("06b Global inhibition refit M1-M4 (Table 8)", "analysis/06_global_refit/fit_inhibition.py"),
    ("06c Full joint constants+rates check (Table 8)", "analysis/06_global_refit/fit_joint.py"),
    ("07  33-dataset head-to-head benchmark matrix (Fig 9)", "analysis/07_model_matrix/model_dataset_matrix.py"),
]


def main() -> None:
    try:
        import equilibrator_api  # noqa: F401
        has_eq = True
    except ImportError:
        has_eq = False

    for label, rel in STEPS:
        if (rel.endswith("compare_keq.py") or rel.endswith("make_fig1_keq.py")) and not has_eq:
            print(f"\n>>> [{label}] SKIPPED (optional package 'equilibrator_api' not installed)")
            continue
        script = HERE / rel
        print(f"\n>>> [{label}] {rel}")
        r = subprocess.run([sys.executable, str(script)], cwd=str(HERE))
        if r.returncode != 0:
            raise SystemExit(f"FAILED: {rel} (exit {r.returncode})")
    print("\nAll analysis pipeline steps completed cleanly!")


if __name__ == "__main__":
    main()
