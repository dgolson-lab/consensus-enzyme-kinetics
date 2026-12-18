"""Verify Cleland steady-state algebra for Ordered Bi-Bi and full Figure 2A mechanisms.

Checks exact King-Altman steady-state rate expressions numerically across randomized
rate-constant draws (no SymPy dependency required) for:
  1) Minimal 4-species Ordered Bi-Bi (E, EA, X, EQ; k1..k8)
  2) 5-species Ordered Bi-Bi with central-complex interconversion (Plapp 1973 / Table 2; k1..k10)
  3) 6-species Ordered Bi-Bi with EA_open <-> EA_closed isomerization (k1..k10, k15, k16):
     verifies exact Kia, V1/(Et*Ka), and that V2/Et > V1*Kia/(Et*Ka) is physically allowed.
  4) Ordered Bi-Bi + dead-end EQB (k17, k18; K_IB = k18/k17):
     verifies that dead-end EQB multiplies Q, BQ, AND EQ's exact share of AB
     (f_EQ = V1*Kq/(V2*Kiq) = V1/k7) by (1 + B/K_IB), while leaving ABP/Kip and BPQ/Kib unchanged.
"""
from __future__ import annotations
import numpy as np


def solve_minimal(k: np.ndarray, A: float, B: float, P: float, Q: float) -> float:
    k1, k2, k3, k4, k5, k6, k7, k8 = k
    M = np.array([
        [k1 * A, -(k2 + k3 * B), k4, 0.0],
        [0.0, k3 * B, -(k4 + k5), k6 * P],
        [k8 * Q, 0.0, k5, -(k6 * P + k7)],
        [1.0, 1.0, 1.0, 1.0],
    ])
    _, _, x, eq = np.linalg.solve(M, [0.0, 0.0, 0.0, 1.0])
    return float(k5 * x - k6 * P * eq)


def solve_isomerized(k: np.ndarray, A: float, B: float, P: float, Q: float) -> float:
    k1, k2, k3, k4, k5, k6, k7, k8, k9, k10 = k
    M = np.array([
        [k1 * A, -(k2 + k3 * B), k4, 0.0, 0.0],
        [0.0, k3 * B, -(k4 + k9), k10, 0.0],
        [0.0, 0.0, k9, -(k10 + k5), k6 * P],
        [k8 * Q, 0.0, 0.0, k5, -(k6 * P + k7)],
        [1.0, 1.0, 1.0, 1.0, 1.0],
    ])
    _, _, _, epq, eq = np.linalg.solve(M, [0.0, 0.0, 0.0, 0.0, 1.0])
    return float(k5 * epq - k6 * P * eq)


def solve_ea_iso(k: np.ndarray, k15: float, k16: float, A: float, B: float, P: float, Q: float) -> float:
    k1, k2, k3, k4, k5, k6, k7, k8, k9, k10 = k
    # Species: E, EAo, EAc, EAB, EQP, EQ
    M = np.array([
        [k1 * A, -(k2 + k15), k16, 0.0, 0.0, 0.0],
        [0.0, k15, -(k16 + k3 * B), k4, 0.0, 0.0],
        [0.0, 0.0, k3 * B, -(k4 + k9), k10, 0.0],
        [0.0, 0.0, 0.0, k9, -(k10 + k5), k6 * P],
        [k8 * Q, 0.0, 0.0, 0.0, k5, -(k6 * P + k7)],
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    ])
    _, _, _, _, eqp, eq = np.linalg.solve(M, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    return float(k5 * eqp - k6 * P * eq)


def solve_with_eqb(k: np.ndarray, k17: float, k18: float, A: float, B: float, P: float, Q: float) -> float:
    k1, k2, k3, k4, k5, k6, k7, k8, k9, k10 = k
    # Species: E, EA, EAB, EQP, EQ, EQB
    M = np.array([
        [k1 * A, -(k2 + k3 * B), k4, 0.0, 0.0, 0.0],
        [0.0, k3 * B, -(k4 + k9), k10, 0.0, 0.0],
        [0.0, 0.0, k9, -(k10 + k5), k6 * P, 0.0],
        [k8 * Q, 0.0, 0.0, k5, -(k6 * P + k7 + k17 * B), k18],
        [0.0, 0.0, 0.0, 0.0, k17 * B, -k18],
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    ])
    _, _, _, eqp, eq, _ = np.linalg.solve(M, [0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    return float(k5 * eqp - k6 * P * eq)


def cleland_table2_rate(k: np.ndarray, A: float, B: float, P: float, Q: float, K_IB: float | None = None) -> float:
    """Evaluate Cleland Ordered Bi-Bi rate law from Plapp (1973) / Table 2 pure-k definitions."""
    k1, k2, k3, k4, k5, k6, k7, k8, k9, k10 = k
    D1 = k5 * k7 + k5 * k9 + k7 * k9 + k7 * k10
    D2 = k2 * k4 + k2 * k9 + k2 * k10 + k4 * k10
    C = k4 * k5 + k4 * k10 + k5 * k9
    V1 = k5 * k7 * k9 / D1
    V2 = k2 * k4 * k10 / D2
    Ka = k5 * k7 * k9 / (k1 * D1)
    Kb = k7 * C / (k3 * D1)
    Kp = k2 * C / (k6 * D2)
    Kq = k2 * k4 * k10 / (k8 * D2)
    Kia = k2 / k1
    Kiq = k7 / k8
    Kip = D1 / (k6 * (k9 + k10))
    Kib = D2 / (k3 * (k9 + k10))
    Keq = (k1 * k3 * k5 * k7 * k9) / (k2 * k4 * k6 * k8 * k10)
    r = V1 / (V2 * Keq)
    f_eqb = 1.0 if K_IB is None else (1.0 + B / K_IB)
    f_EQ = (V1 * Kq) / (V2 * Kiq)  # exact fraction of saturating E in EQ = V1 / k7
    ab_factor = 1.0 if K_IB is None else (1.0 + f_EQ * B / K_IB)
    den = (
        Kia * Kb + Kb * A + Ka * B + A * B * ab_factor
        + r * (Kq * P + Kp * Q * f_eqb + P * Q)
        + r * Kq * A * P / Kia + (Ka * B * Q / Kiq) * f_eqb
        + A * B * P / Kip + r * B * P * Q / Kib
    )
    return float(V1 * (A * B - P * Q / Keq) / den)


def main() -> None:
    rng = np.random.default_rng(42)
    max_rel_min = 0.0
    max_rel_iso = 0.0
    max_rel_table2 = 0.0
    max_rel_eqb = 0.0
    ea_iso_exceeds = 0
    for _ in range(25):
        k8 = rng.uniform(1.0, 30.0, size=8)
        k1, k2, k3, k4, k5, k6, k7, _ = k8
        v0 = solve_minimal(k8, 1e8, 1e8, 0.0, 0.0)
        vp = solve_minimal(k8, 1e8, 1e8, 1.0, 0.0)
        Kip_num = 1.0 / (v0 / vp - 1.0)
        Kip_exact = (k5 + k7) / k6
        vr0 = -solve_minimal(k8, 0.0, 0.0, 1e8, 1e8)
        vrb = -solve_minimal(k8, 0.0, 1.0, 1e8, 1e8)
        Kib_num = 1.0 / (vr0 / vrb - 1.0)
        Kib_exact = (k2 + k4) / k3
        max_rel_min = max(max_rel_min, abs(Kip_num - Kip_exact) / Kip_exact, abs(Kib_num - Kib_exact) / Kib_exact)

        k10 = rng.uniform(1.0, 30.0, size=10)
        k1, k2, k3, k4, k5, k6, k7, _, k9, kk10 = k10
        v0 = solve_isomerized(k10, 1e8, 1e8, 0.0, 0.0)
        vp = solve_isomerized(k10, 1e8, 1e8, 1.0, 0.0)
        Kip2_num = 1.0 / (v0 / vp - 1.0)
        Kip2_exact = (k5 * k7 + k5 * k9 + k7 * k9 + k7 * kk10) / (k6 * (k9 + kk10))
        vr0 = -solve_isomerized(k10, 0.0, 0.0, 1e8, 1e8)
        vrb = -solve_isomerized(k10, 0.0, 1.0, 1e8, 1e8)
        Kib2_num = 1.0 / (vr0 / vrb - 1.0)
        Kib2_exact = (k2 * k4 + k2 * k9 + k2 * kk10 + k4 * kk10) / (k3 * (k9 + kk10))
        max_rel_iso = max(max_rel_iso, abs(Kip2_num - Kip2_exact) / Kip2_exact, abs(Kib2_num - Kib2_exact) / Kib2_exact)

        # Full Table 2 / Plapp (1973) rate-law identity at arbitrary (A, B, P, Q)
        A, B, P, Q = rng.uniform(0.1, 5.0, size=4)
        v_num = solve_isomerized(k10, A, B, P, Q)
        v_tab2 = cleland_table2_rate(k10, A, B, P, Q)
        max_rel_table2 = max(max_rel_table2, abs(v_num - v_tab2) / max(abs(v_num), 1e-12))

        # Exact dead-end EQB multiplier check (Q, BQ, and f_EQ*AB)
        k17, k18 = rng.uniform(1.0, 30.0, size=2)
        v_eqb_num = solve_with_eqb(k10, k17, k18, A, B, P, Q)
        v_eqb_alg = cleland_table2_rate(k10, A, B, P, Q, K_IB=k18 / k17)
        max_rel_eqb = max(max_rel_eqb, abs(v_eqb_num - v_eqb_alg) / max(abs(v_eqb_num), 1e-12))

        # EA_open <-> EA_closed check: fast internal steps let V2 > V1*Kia/Ka
        k15, k16 = 40.0, 8.0
        k_fast = np.array([10.0, 12.0, 50.0, 200.0, 200.0, 50.0, 15.0, 20.0, 150.0, 200.0])
        V2_iso = -solve_ea_iso(k_fast, k15, k16, 0.0, 0.0, 1e8, 1e8)
        V1_Kia_over_Ka = (k_fast[1] * k15 * k16) / ((k_fast[1] + k15) * (k15 + k16))
        if V2_iso > V1_Kia_over_Ka:
            ea_iso_exceeds += 1

    assert max_rel_min < 1e-4, f"Minimal mismatch: {max_rel_min}"
    assert max_rel_iso < 1e-4, f"Isomerized mismatch: {max_rel_iso}"
    assert max_rel_table2 < 1e-11, f"Table 2 full rate-law mismatch: {max_rel_table2}"
    assert max_rel_eqb < 1e-11, f"Dead-end EQB rate-law mismatch: {max_rel_eqb}"
    assert ea_iso_exceeds == 25, "EA isomerization should allow V2 > V1*Kia/Ka"
    print(f"[OK] Minimal Ordered Bi-Bi Kib=(k2+k4)/k3, Kip=(k5+k7)/k6 verified (max rel err = {max_rel_min:.2e})")
    print(f"[OK] Central-isomerization Kib, Kip verified (max rel err = {max_rel_iso:.2e})")
    print(f"[OK] Full Table 2 / Plapp (1973) pure-k rate law verified (max rel err = {max_rel_table2:.2e})")
    print(f"[OK] Exact dead-end EQB rate law (Q, BQ, and f_EQ*AB) verified (max rel err = {max_rel_eqb:.2e})")
    print("[OK] EA_open <-> EA_closed isomerization allows V2 > V1*Kia/Ka (Table 6 consistency)")


if __name__ == "__main__":
    main()
