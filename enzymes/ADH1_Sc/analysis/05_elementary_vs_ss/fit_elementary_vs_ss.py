"""Reproducible comparison of unconstrained steady-state Ordered Bi-Bi vs. minimal
8-step elementary-step Ordered Bi-Bi mechanism fitted directly to Gould's (1988)
raw wild-type ADH1 initial velocities at pH 7.3, 30 C -> elementary_vs_ss_summary.csv.

Primary dataset: the 6 pixel-verified thesis-figure experiments (192 rates, in_thesis == 'yes':
KAADH1 [Fig. 5A], KQADH1C [Fig. 5B], KPADH1C [Fig. 5C], KBADH1 [Fig. 5D], KBKIQ [Fig. 7A],
and ETHSATH1 [Fig. 9, <1.5 M ethanol]). Also reports the unfiltered 17-block (582-rate)
check for traceability against earlier exploratory notes.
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
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
pass
import fitlib as F

KEQ = float(F.KEQ25 * 10 ** (F.DH * (F.xT(30) - F.xT(25))) / 10 ** -7.3)  # ~2.81e-4 at pH 7.3, 30 C
V1_FIXED = 360.0  # s^-1 (Gould & Plapp 1990 Table I; scales are free per experiment so only ratios identify)

GOULD_START = dict(
    V1=V1_FIXED, V2=1800.0, Ka=0.160, Kb=21.0, Kp=0.74, Kq=0.094,
    Kiq=0.031, Kip=1.5, Kib=120.0, Kib2=1e9, Keq=KEQ,
)
FREE_SS = ["Ka", "Kb", "Kp", "Kq", "Kiq", "Kip", "Kib"]


def rate_ordered_bibi(c: dict, E: np.ndarray, P: np.ndarray, Q: np.ndarray, A: np.ndarray) -> np.ndarray:
    """Signed ethanol-oxidation turnover (s^-1). E=EtOH, P=AcH, Q=NADH, A=NAD+ (mM)."""
    V1, V2 = c["V1"], c["V2"]
    Ka, Kb = c["Ka"], c["Kb"]
    Kp, Kq, Kiq = c["Kp"], c["Kq"], c["Kiq"]
    Kip, Kib, Kib2, Keq = c["Kip"], c["Kib"], c.get("Kib2", 1e9), c["Keq"]
    Kia = c.get("Kia") or (V1 * Kp * Kiq / (V2 * Kb * Keq))
    r = V1 / (V2 * Keq)
    den = (
        Kia * Kb + Kb * A + Ka * E + A * E
        + r * (Kq * P + Kp * Q + P * Q)
        + r * Kq * A * P / Kia
        + Ka * E * Q / Kiq
        + A * E * P / Kip
        + r * E * P * Q / (Kib * (1.0 + E / Kib2))
    )
    return V1 * (A * E - P * Q / Keq) / den


def elem_to_ss(k1: float, k2: float, k3: float, k4: float, k5: float, k7: float, k8: float) -> dict:
    """Convert minimal 8-step ordered Bi-Bi elementary constants (k6 fixed by detailed balance)
    into exact equivalent Cleland steady-state constants."""
    k6 = k1 * k3 * k5 * k7 / (k2 * k4 * k8 * KEQ)
    V1 = k5 * k7 / (k5 + k7)
    V2 = k2 * k4 / (k2 + k4)
    Ka = V1 / k1
    Kb = V1 * (k4 + k5) / (k3 * k5)
    Kp = V2 * (k4 + k5) / (k4 * k6)
    Kq = V2 / k8
    Kia = k2 / k1
    Kiq = k7 / k8
    Kib = (k2 + k4) / k3
    Kip = (k5 + k7) / k6
    return dict(
        V1=V1, V2=V2, Ka=Ka, Kb=Kb, Kp=Kp, Kq=Kq, Kia=Kia, Kiq=Kiq,
        Kip=Kip, Kib=Kib, Kib2=1e9, Keq=KEQ,
        k1=k1, k2=k2, k3=k3, k4=k4, k5=k5, k6=k6, k7=k7, k8=k8,
    )


def load_data(only_in_thesis: bool = True) -> dict[str, np.ndarray]:
    rows = list(csv.DictReader(open(str(_P.source_csv("wild_type_rates_pH7.3.csv")), encoding="utf-8")))
    if only_in_thesis and rows and "in_thesis" in rows[0]:
        rows = [r for r in rows if r["in_thesis"] == "yes"]
    D: dict[str, list] = {}
    for r in rows:
        D.setdefault(r["experiment"], []).append([float(r[k]) for k in ("Ethanol", "Acetaldehyde", "NADH", "NAD", "v")])
    return {k: np.array(v).T for k, v in D.items()}


def resid(c: dict, d: np.ndarray) -> np.ndarray:
    e = np.log(d[4]) - np.log(np.abs(rate_ordered_bibi(c, *d[:4])) + 1e-300)
    return e - np.median(e)


def rms_fold_pct(errs: list[float]) -> float:
    return float((np.exp(np.sqrt(np.mean(np.log(errs) ** 2))) - 1.0) * 100.0)


def exp_fold(c: dict, d: np.ndarray) -> float:
    e = resid(c, d)
    return float(np.exp(np.sqrt(np.mean(e ** 2))))


def fit_steady_state(D: dict[str, np.ndarray], exps: list[str]) -> dict:
    x0 = np.log([GOULD_START[k] for k in FREE_SS] + [GOULD_START["V2"]])

    def unpack(x):
        c = dict(GOULD_START)
        for k, v in zip(FREE_SS, np.exp(x[:-1])):
            c[k] = float(v)
        c["V2"] = float(np.exp(x[-1]))
        c["Kia"] = float(c["V1"] * c["Kp"] * c["Kiq"] / (c["V2"] * c["Kb"] * c["Keq"]))
        return c

    def fun(x):
        c = unpack(x)
        return np.concatenate([resid(c, D[k]) / np.sqrt(D[k].shape[1]) for k in exps] + [(x - x0) / 30.0])

    sol = least_squares(fun, x0, loss="soft_l1", f_scale=0.05, bounds=(x0 - 4.0, x0 + 4.0))
    c = unpack(sol.x)
    c["k1"] = c["V1"] / c["Ka"]
    c["k2"] = c["Kia"] * c["k1"]
    c["k8"] = c["V2"] / c["Kq"]
    c["k7"] = c["Kiq"] * c["k8"]
    c["k2_over_V2"] = c["k2"] / c["V2"]
    c["k7_over_V1"] = c["k7"] / c["V1"]
    return c


def fit_elementary(D: dict[str, np.ndarray], exps: list[str]) -> dict:
    """Fit minimal 8-step elementary Ordered Bi-Bi with V1 fixed at 360 s^-1 and Keq fixed.
    Parameterize (k1, k2, k3, k4, excess_k7 = k7 - V1 > 0, k8) in log space so k7 > V1 and k2 > V2
    hold strictly by construction (k5 = V1 * k7 / (k7 - V1))."""
    # Start near Dickinson et al. 1978 / Gould 1990 scales
    # k1~2300 mM^-1 s^-1, k2~2100 s^-1, k3~100 mM^-1 s^-1, k4~10000 s^-1, k7-V1~230 s^-1, k8~19000 mM^-1 s^-1
    starts = [
        np.log([2300.0, 2100.0, 100.0, 10000.0, 230.0, 19000.0]),
        np.log([2500.0, 2500.0, 50.0, 4000.0, 50.0, 15000.0]),
        np.log([1500.0, 1500.0, 200.0, 20000.0, 1000.0, 25000.0]),
    ]
    lo = np.log([1e0, 1e1, 1e-2, 1e1, 1e-3, 1e1])
    hi = np.log([1e7, 1e6, 1e5, 1e7, 1e6, 1e8])

    def unpack(x):
        k1, k2, k3, k4, dk7, k8 = np.exp(x)
        k7 = V1_FIXED + dk7
        k5 = V1_FIXED * k7 / dk7
        return elem_to_ss(k1, k2, k3, k4, k5, k7, k8)

    def fun(x):
        c = unpack(x)
        return np.concatenate([resid(c, D[k]) / np.sqrt(D[k].shape[1]) for k in exps])

    best_sol = None
    for s0 in starts:
        sol = least_squares(fun, s0, loss="soft_l1", f_scale=0.05, bounds=(lo, hi), max_nfev=4000)
        if best_sol is None or sol.cost < best_sol.cost:
            best_sol = sol
    c = unpack(best_sol.x)
    c["k2_over_V2"] = c["k2"] / c["V2"]
    c["k7_over_V1"] = c["k7"] / c["V1"]
    return c


def run_suite(label: str, only_in_thesis: bool) -> list[dict]:
    D = load_data(only_in_thesis=only_in_thesis)
    exps = list(D.keys())
    n_rates = sum(d.shape[1] for d in D.values())
    c_ss = fit_steady_state(D, exps)
    c_el = fit_elementary(D, exps)

    ss_in = [exp_fold(c_ss, D[k]) for k in exps]
    el_in = [exp_fold(c_el, D[k]) for k in exps]

    # Leave-one-experiment-out cross-validation
    ss_loo = [exp_fold(fit_steady_state(D, [e for e in exps if e != k]), D[k]) for k in exps]
    el_loo = [exp_fold(fit_elementary(D, [e for e in exps if e != k]), D[k]) for k in exps]

    print(f"\n=== {label} ({len(exps)} experiments, {n_rates} rates) ===")
    summary_rows = []
    for name, c, ins, loos in [
        ("Steady-state rate law (unconstrained)", c_ss, ss_in, ss_loo),
        ("Minimal elementary mechanism (k1-k8)", c_el, el_in, el_loo),
    ]:
        in_pct = rms_fold_pct(ins)
        loo_pct = rms_fold_pct(loos)
        mean_in_pct = (float(np.mean(ins)) - 1.0) * 100.0
        ok = (c["k2_over_V2"] > 1.0) and (c["k7_over_V1"] > 1.0)
        print(
            f"  {name:38s} | RMS={in_pct:5.2f}% (mean={mean_in_pct:5.2f}%) LOO={loo_pct:5.2f}% "
            f"| V2={c['V2']:6.0f} Ka={c['Ka']:.3f} Kb={c['Kb']:.1f} Kp={c['Kp']:.3f} Kq={c['Kq']:.4f} "
            f"Kia={c['Kia']:.3f} Kiq={c['Kiq']:.4f} Kip={c['Kip']:.2f} Kib={c['Kib']:.1f} "
            f"| k2/V2={c['k2_over_V2']:.2f} k7/V1={c['k7_over_V1']:.2f} bounds={ok}"
        )
        if "elementary" in name.lower():
            print(f"    Elementary rates: k1={c['k1']:.0f} k2={c['k2']:.0f} k3={c['k3']:.1f} k4={c['k4']:.0f} k5={c['k5']:.0f} k6={c['k6']:.0f} k7={c['k7']:.0f} k8={c['k8']:.0f}")
        summary_rows.append(dict(
            dataset=label, n_experiments=len(exps), n_rates=n_rates, model=name,
            rms_err_pct=round(in_pct, 2), loo_err_pct=round(loo_pct, 2),
            V1=round(c["V1"], 1), V2=round(c["V2"], 1),
            Ka=round(c["Ka"], 4), Kb=round(c["Kb"], 2), Kp=round(c["Kp"], 4), Kq=round(c["Kq"], 4),
            Kia=round(c["Kia"], 4), Kiq=round(c["Kiq"], 4), Kip=round(c["Kip"], 3), Kib=round(c["Kib"], 1),
            k2_over_V2=round(c["k2_over_V2"], 3), k7_over_V1=round(c["k7_over_V1"], 3),
            bounds_met="Yes" if ok else "No",
        ))
    return summary_rows


if __name__ == "__main__":
    rows = []
    rows.extend(run_suite("Thesis-verified pH 7.3 (in_thesis=yes)", only_in_thesis=True))
    rows.extend(run_suite("All pH 7.3 blocks (unfiltered archive)", only_in_thesis=False))
    out_csv = str(_P.RESULTS_DIR / "elementary_vs_ss_summary.csv")
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_csv}")
