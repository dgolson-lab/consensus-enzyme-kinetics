"""Quantitative benchmark comparing published yeast ADH1 kinetic models against the consensus model
and Gould's 582 held-out raw initial rates -> model_benchmark_summary.csv, fig9_existing_models_comparison.png.

Every published model is evaluated using its exact SBML / published rate law (verified directly from
EBI BioModels XML files BIOMD0000000064, BIOMD0000000061, BIOMD0000000172, BIOMD0000000176,
MODEL1011010000, MODEL1403250001, MODEL1303260014, BIOMD0000000503, plus Gould & Plapp 1990
and Dickenson & Dickinson 1975a).
"""

from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
pass
import fitlib as F

# Reference thermodynamic Keq (ethanol oxidation, dimensionless) at pH 7.3 and 6.8, 30 C
KEQ_H_30 = F.KEQ25 * 10 ** (F.DH * (F.xT(30) - F.xT(25)))  # ~1.39e-11 M
KEQ_73_30 = KEQ_H_30 / (10 ** -7.3)  # ~2.78e-4
KEQ_68_30 = KEQ_H_30 / (10 ** -6.8)  # ~8.79e-5


def consensus_params(pH: float = 7.3, T_C: float = 30.0) -> dict:
    m = F.consensus()
    c = {}
    for k in ("V1", "V2", "Ka", "Kb", "Kp", "Kq", "Kiq"):
        a, b = F.PARTS[k]
        c[k] = float(10 ** (m.pred(a, pH, T_C)[0] - (m.pred(b, pH, T_C)[0] if b else 0.0)))
    keq_h = F.KEQ25 * 10 ** (F.DH * (F.xT(T_C) - F.xT(25)))
    c["Keq"] = float(keq_h / (10 ** -pH))
    c["Kia"] = float(c["V1"] * c["Kp"] * c["Kiq"] / (c["V2"] * c["Kb"] * c["Keq"]))
    c["Kip"] = 5.37
    c["Kib"] = float(49.6 * 10 ** (-0.143 * (pH - 7.3)))
    c["Kib2"] = 181.0
    c["Keb"] = 874.0
    return c


def eval_ordered_bibi(c: dict, E: np.ndarray, P: np.ndarray, Q: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Signed ethanol-oxidation rate (mM/s or s-1). E=EtOH, P=AcH, Q=NADH, A=NAD+ (mM)."""
    V1, V2 = c["V1"], c["V2"]
    Ka, Kb, Kia = c["Ka"], c["Kb"], c["Kia"]
    Kp, Kq, Kiq = c["Kp"], c["Kq"], c["Kiq"]
    Kip, Kib, Kib2, Keq = c["Kip"], c["Kib"], c["Kib2"], c["Keq"]
    Keb = c.get("Keb", 1e12)
    r = V1 / (V2 * Keq)
    f_eb = 1.0 + E / Keb
    den = (
        (Kia * Kb + Ka * E) * f_eb
        + Kb * A
        + A * E
        + r * (Kq * P * f_eb + Kp * Q + P * Q)
        + r * Kq * A * P / Kia
        + Ka * E * Q / Kiq
        + A * E * P / Kip
        + r * E * P * Q / (Kib * (1.0 + E / Kib2))
    )
    return V1 * (A * E - P * Q / Keq) / den


def eval_teusink_family(c: dict, E: np.ndarray, P: np.ndarray, Q: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Exact BIOMD0000000064 / BIOMD0000000172 / MODEL1403250001 single-Vmax Ordered Bi-Bi equation.

    Note: In the single-Vmax form used by Teusink (2000), Pritchard (2002), Conant (2007),
    Bruck (2008), and van Eunen (2012), V2 is implicitly fixed to V1 * (Kiq * Kp) / (Kia * Kb * Keq).
    """
    V1 = c["V1"]
    Ka, Kb, Kia = c["Ka"], c["Kb"], c["Kia"]
    Kp, Kq, Kiq = c["Kp"], c["Kq"], c["Kiq"]
    Kip, Kib, Keq = c["Kip"], c["Kib"], c["Keq"]
    num = (V1 / (Kia * Kb)) * (A * E - P * Q / Keq)
    den = (
        1.0
        + A / Kia
        + (Ka * E) / (Kia * Kb)
        + (Kq * P) / (Kiq * Kp)
        + Q / Kiq
        + (A * E) / (Kia * Kb)
        + (Kq * A * P) / (Kia * Kiq * Kp)
        + (Ka * E * Q) / (Kia * Kb * Kiq)
        + (P * Q) / (Kiq * Kp)
        + (A * E * P) / (Kia * Kb * Kip)
        + (E * P * Q) / (Kib * Kiq * Kp)
    )
    return num / den


def eval_smallbone(c: dict, E: np.ndarray, P: np.ndarray, Q: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Exact MODEL1303260014 / BIOMD0000000503 single-kcat_red Ordered Bi-Bi equation (returned as ox-positive)."""
    V2 = c["V2"]
    Ka, Kb, Kia = c["Ka"], c["Kb"], c["Kia"]
    Kp, Kq, Kiq = c["Kp"], c["Kq"], c["Kiq"]
    Kip, Kib, Keq_red = c["Kip"], c["Kib"], 1.0 / c["Keq"]
    # Positive in SBML is reduction: (AcH*NADH/(Kp*Kiq) - EtOH*NAD/(Kp*Kiq*Keq_red)) / den
    num_red = V2 * ((P * Q) / (Kp * Kiq) - (E * A) / (Kp * Kiq * Keq_red))
    den = (
        1.0
        + Q / Kiq
        + (P * Kq) / (Kiq * Kp)
        + (E * Ka) / (Kia * Kb)
        + A / Kia
        + (P * Q) / (Kiq * Kp)
        + (Q * E * Ka) / (Kiq * Kia * Kb)
        + (P * A * Kq) / (Kiq * Kia * Kp)
        + (E * A) / (Kb * Kia)
        + (P * Q * E) / (Kiq * Kib * Kp)
        + (P * E * A) / (Kip * Kia * Kb)
    )
    return -num_red / den  # ox positive to match convention


def eval_hynne(c: dict, E: np.ndarray, P: np.ndarray, Q: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Exact BIOMD0000000061 irreversible random/MM Bi-Bi rate law (ox positive -> always <= 0)."""
    return -c["V2"] * P * Q / ((c["Kq"] + Q) * (c["Kp"] + P))


def main():
    cons_73 = consensus_params(7.3, 30.0)
    cons_68 = consensus_params(6.8, 30.0)

    # Exact parameter sets from BioModels SBML & primary papers
    teusink = dict(
        V1=810.0 / 60.0,  # mM/s (in vivo capacity; scale-free for shape benchmark)
        V2=(810.0 / 60.0) * (0.031 * 1.11) / (0.92 * 17.0 * 6.9e-5),
        Ka=0.17, Kb=17.0, Kia=0.92, Kp=1.11, Kq=0.11, Kiq=0.031, Kip=1.1, Kib=90.0, Kib2=1e9, Keq=6.9e-5,
    )
    smallbone = dict(
        V2=176.0,
        V1=176.0 * (0.92 * 17.0) / (0.031 * 0.4622 * (1.0 / 6.9e-5)),
        Ka=0.17, Kb=17.0, Kia=0.92, Kp=0.4622, Kq=0.11, Kiq=0.031, Kip=1.1, Kib=90.0, Kib2=1e9, Keq=6.9e-5,
    )
    gould = dict(
        V1=360.0, V2=1800.0, Ka=0.16, Kb=21.0, Kia=0.95, Kp=0.74, Kq=0.094, Kiq=0.031, Kip=1.5, Kib=120.0, Kib2=1e9,
        Keq=360.0 * 0.74 * 0.031 / (1800.0 * 21.0 * 0.95),
    )
    dickenson = dict(
        V1=417.0, V2=3850.0, Ka=0.108, Kb=26.0, Kia=0.27, Kp=0.84, Kq=0.084, Kiq=0.013, Kip=1e9, Kib=1e9, Kib2=1e9,
        Keq=417.0 * 0.84 * 0.013 / (3850.0 * 26.0 * 0.27),
    )
    hynne = dict(V1=0.0, V2=89.8023 / 60.0, Kp=0.71, Kq=0.10)

    # Load Gould's thesis-verified raw rates (6 wild-type experiments at pH 7.3, 30 C; 192 rates)
    raw_path = _P.source_csv("wild_type_rates_pH7.3.csv")
    rows = [r for r in csv.DictReader(open(raw_path, encoding="utf-8")) if r.get("in_thesis") == "yes"]
    exps = {}
    exp_dir = {}
    for r in rows:
        exps.setdefault(r["experiment"], []).append(
            [float(r[k]) for k in ("Ethanol", "Acetaldehyde", "NADH", "NAD", "v")]
        )
        exp_dir[r["experiment"]] = r["direction"]
    exps = {k: np.array(v).T for k, v in exps.items()}

    model_specs = [
        ("Consensus (this study)", cons_73, eval_ordered_bibi, 7.3, 30.0, "#00b894"),
        ("Gould & Plapp (1990)", gould, eval_ordered_bibi, 7.3, 30.0, "#257de0"),
        ("Dickenson & Dickinson (1975a)", dickenson, eval_ordered_bibi, 7.05, 25.0, "#6c5ce7"),
        ("Teusink (2000) / van Eunen (2012)*", teusink, eval_teusink_family, 6.8, 30.0, "#f47230"),
        ("Smallbone (2013) / Messiha (2013)", smallbone, eval_smallbone, 6.8, 30.0, "#e74c3c"),
        ("Hynne et al. (2001) [red only]", hynne, eval_hynne, 6.8, 25.0, "#7f8c8d"),
    ]

    summary_rows = []
    for name, c, fn, pH_m, T_m, _ in model_specs:
        # 1. Gould 582 raw-rate benchmark (free scale per experiment, matching gould_raw_data/compare_models.py)
        exp_folds_all = []
        exp_folds_ox = []
        exp_folds_red = []
        for k, d in exps.items():
            pred = np.abs(fn(c, d[0], d[1], d[2], d[3]))
            if np.all(pred < 1e-12):
                continue
            e = np.log(d[4]) - np.log(pred + 1e-15)
            e = e - np.median(e)
            fval = float(np.exp(np.sqrt(np.mean(e ** 2))))
            exp_folds_all.append(fval)
            if exp_dir[k] == "fwd":
                exp_folds_ox.append(fval)
            else:
                exp_folds_red.append(fval)

        all_err_pct = 100.0 * (np.exp(np.sqrt(np.mean(np.log(exp_folds_all) ** 2))) - 1.0)
        ox_err_pct = (
            100.0 * (np.exp(np.sqrt(np.mean(np.log(exp_folds_ox) ** 2))) - 1.0)
            if exp_folds_ox
            else float("nan")
        )
        red_err_pct = (
            100.0 * (np.exp(np.sqrt(np.mean(np.log(exp_folds_red) ** 2))) - 1.0)
            if exp_folds_red
            else float("nan")
        )

        # 2. V2/V1 implied ratio
        v2_v1 = (c["V2"] / c["V1"]) if c["V1"] > 0 else float("inf")

        # 3. Inhibition of acetaldehyde reduction at 1000 mM ethanol (10 mM AcH, 0.2 mM NADH)
        v0 = abs(float(fn(c, np.array([0.0]), np.array([10.0]), np.array([0.2]), np.array([0.0]))[0]))
        v1M = abs(float(fn(c, np.array([1000.0]), np.array([10.0]), np.array([0.2]), np.array([0.0]))[0]))
        inh_1M = v0 / v1M if v1M > 0 else float("inf")

        # 4. Keq_H (M) implied at stated pH
        keq_h = c["Keq"] * (10 ** -pH_m) if "Keq" in c else 0.0

        summary_rows.append(
            {
                "model": name,
                "pH_T": f"pH {pH_m}, {T_m:g} C",
                "V2_over_V1": f"{v2_v1:.2f}" if np.isfinite(v2_v1) else "inf",
                "Keq_H_pM": f"{keq_h * 1e12:.1f}" if keq_h > 0 else "0 (irrev)",
                "EtOH_1M_fold_drop": f"{inh_1M:.2f}",
                "Gould_all_err_pct": f"{all_err_pct:.1f}",
                "Gould_ox_err_pct": f"{ox_err_pct:.1f}" if np.isfinite(ox_err_pct) else "N/A",
                "Gould_red_err_pct": f"{red_err_pct:.1f}" if np.isfinite(red_err_pct) else "N/A",
                "n_exps_predicted": len(exp_folds_all),
            }
        )

    out_csv = _P.RESULTS_DIR / "model_benchmark_summary.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    print("=== EXISTING YEAST ADH1 KINETIC MODEL BENCHMARK ===")
    for r in summary_rows:
        print(
            f"{r['model']:<36s} | V2/V1={r['V2_over_V1']:>6s} | KeqH={r['Keq_H_pM']:>9s} pM "
            f"| 1M EtOH drop={r['EtOH_1M_fold_drop']:>5s}x | Gould err={r['Gould_all_err_pct']:>5s}% "
            f"(ox={r['Gould_ox_err_pct']}, red={r['Gould_red_err_pct']}, n={r['n_exps_predicted']}/{len(exps)})"
        )

    # ---------- Main Figure 2: 2-panel quantitative model comparison ----------
    G = "#555555"
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.edgecolor": "#bbbbbb",
            "xtick.color": G,
            "ytick.color": G,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#eeeeee",
            "axes.axisbelow": True,
        }
    )

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.8, 4.8))

    # Panel A: Implied V2/V1 catalytic ratio (showing the Teusink/BioModels 31.9x distortion)
    a_labels = [
        "Consensus\n(pH 7.3, 30 °C)",
        "Consensus\n(pH 6.8, 30 °C)",
        "Gould & Plapp\n(1990)",
        "Dickenson\n(1975a)",
        "Smallbone (2013)\n/ Messiha (2013)",
        "Teusink (2000)\n/ van Eunen (2012)*",
    ]
    a_vals = [
        cons_73["V2"] / cons_73["V1"],
        cons_68["V2"] / cons_68["V1"],
        gould["V2"] / gould["V1"],
        dickenson["V2"] / dickenson["V1"],
        smallbone["V2"] / smallbone["V1"],
        teusink["V2"] / teusink["V1"],
    ]
    a_cols = ["#00b894", "#55efc4", "#257de0", "#6c5ce7", "#e74c3c", "#f47230"]
    y_pos = np.arange(len(a_labels))
    bars = axA.barh(y_pos, a_vals, color=a_cols, edgecolor="white", height=0.60)
    axA.axvspan(4.5, 10.5, color="#00b894", alpha=0.11, label="Measured range (pH 6.8–7.3)")
    for bar, v in zip(bars, a_vals):
        axA.text(
            v + 0.65,
            bar.get_y() + bar.get_height() / 2,
            f"{v:.1f}×",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color="#222222",
        )
    axA.set_yticks(y_pos)
    axA.set_yticklabels(a_labels, fontsize=8.6)
    axA.invert_yaxis()
    axA.set_xlim(0, 38.5)
    axA.set_xlabel("Implied catalytic ratio V₂ / V₁", fontsize=9.5)
    axA.set_title("A. Forward/reverse catalytic ratio distortion", loc="left", fontweight="bold", fontsize=10.5)
    axA.legend(frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=8.2, loc="upper right")

    # Panel B: High-ethanol product inhibition of saturating acetaldehyde reduction (0 to 1100 mM ethanol)
    etoh_grid = np.linspace(0.0, 1100.0, 220)
    P_sat = np.full_like(etoh_grid, 1.0e4)
    Q_sat = np.full_like(etoh_grid, 1.0e3)
    A_zero = np.zeros_like(etoh_grid)

    # Shaded experimental pH envelope from Dickenson & Dickinson 1978 Table 1 (25 C, pH 5.95 to pH 8.0)
    dd_pH595 = (1.0 + etoh_grid / 225.0) / (1.0 + etoh_grid / 80.0)
    dd_pH800 = (1.0 + etoh_grid / 165.0) / (1.0 + etoh_grid / 32.0)
    axB.fill_between(
        etoh_grid,
        dd_pH800,
        dd_pH595,
        color="#888888",
        alpha=0.14,
        label="Dickenson & Dickinson 1978 (pH 5.95–8.0, 25 °C)",
        zorder=1,
    )

    curve_specs = [
        ("Consensus ADH1_Sc (partial: $K_{ib}$=49.6, $K_{ib2}$=181 mM)", cons_73, eval_ordered_bibi, "#00b894", "-", 2.5),
        ("Gould & Plapp 1990 (complete: $K_{ib}$=120 mM)", gould, eval_ordered_bibi, "#257de0", "--", 1.9),
        ("Teusink 2000 / Smallbone 2013 ($K_{ib}$=90 mM)", teusink, eval_teusink_family, "#f47230", "-.", 2.0),
        ("Hynne 2001 (no EtOH inhibition)", hynne, eval_hynne, "#7f8c8d", ":", 1.9),
    ]
    for lab, c, fn, col, ls, lw in curve_specs:
        rates = np.abs(fn(c, etoh_grid, P_sat, Q_sat, A_zero))
        axB.plot(etoh_grid, rates / rates[0], ls=ls, color=col, lw=lw, label=lab, zorder=3)

    # Experimental datasets near neutral pH:
    # 1. Dickenson & Dickinson 1978 Fig. 3a (25 C, pH 7.05; 8 measured ethanol concentrations, 32-1080 mM)
    dd78_25_B = np.array([32.4, 64.8, 97.2, 130.0, 270.0, 540.0, 810.0, 1080.0])
    dd78_25_r = np.array([0.654, 0.559, 0.500, 0.466, 0.362, 0.313, 0.286, 0.292])
    axB.scatter(
        dd78_25_B,
        dd78_25_r,
        color="#191919",
        edgecolor="white",
        linewidth=0.6,
        marker="D",
        s=44,
        zorder=6,
        label="Dickenson & Dickinson 1978 (pH 7.05, 25 °C)",
    )

    # 2. Dickenson & Dickinson 1978 Table 2 (13.5 C, pH 7.05; direct tabulated phi0',app at 0, 0.54, 1.08 M)
    dd78_13_B = np.array([540.0, 1080.0])
    dd78_13_r = np.array([0.00054 / 0.0019, 0.00054 / 0.0021])
    axB.scatter(
        dd78_13_B,
        dd78_13_r,
        facecolor="white",
        edgecolor="#191919",
        linewidth=1.3,
        marker="s",
        s=44,
        zorder=6,
        label="Dickenson & Dickinson 1978 (pH 7.05, 13.5 °C)",
    )

    # 3. Gould 1988 / Gould & Plapp 1990 raw rates (30 C, pH 7.3; thesis Fig. 7A / KPADH1C extrapolated V2_app, NADH-corrected)
    gould_B = np.array([63.0, 125.0, 250.0])
    gould_r = np.array([0.644, 0.552, 0.466])
    axB.scatter(
        gould_B,
        gould_r,
        facecolor="#ffffff",
        edgecolor="#257de0",
        linewidth=1.3,
        marker="o",
        s=44,
        zorder=5,
        label="Gould 1988 raw rates (pH 7.3, 30 °C)",
    )

    axB.set_xlabel("Ethanol concentration (mM)", fontsize=9.5)
    axB.set_ylabel(r"Relative max acetaldehyde-reduction rate ($V_{2,\mathrm{app}} / V_2$)", fontsize=9.5)
    axB.set_ylim(0, 1.10)
    axB.set_xlim(-15, 1125)
    axB.set_title("B. High-ethanol product inhibition (saturating substrates)", loc="left", fontweight="bold", fontsize=10.5)
    axB.legend(frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=7.5, loc="upper right", bbox_to_anchor=(0.99, 0.90))

    fig.suptitle(
        "Quantitative comparison of published yeast ADH1 kinetic models",
        x=0.015,
        ha="left",
        fontsize=11.5,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig_path = _P.FIGURES_DIR / "fig3_existing_models.png"
    fig.savefig(fig_path, dpi=300, facecolor="white")
    ms_fig_dir = _P.FIGURES_DIR
    if ms_fig_dir.exists():
        pass
        fig.savefig(ms_fig_dir / "fig3_existing_models.svg", facecolor="white")
    plt.close(fig)
    print(f"\nSaved {out_csv}, {fig_path}, and manuscript/figures/fig2_existing_models.png")


if __name__ == "__main__":
    main()
