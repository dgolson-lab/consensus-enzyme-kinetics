"""Verify Cleland steady-state Kib/Kip algebra for minimal and isomerized Ordered Bi-Bi schemes.

Checks exact King-Altman steady-state rate expressions numerically across randomized
rate-constant draws (no SymPy dependency required) for:
  1) Minimal 4-species Ordered Bi-Bi (E, EA, X, EQ; k1..k8)
  2) 5-species Ordered Bi-Bi with central-complex isomerization (E, EA, EAB, EPQ, EQ; k1..k10)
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


def main() -> None:
    rng = np.random.default_rng(42)
    max_rel_min = 0.0
    max_rel_iso = 0.0
    for _ in range(25):
        k8 = rng.uniform(1.0, 30.0, size=8)
        k1, k2, k3, k4, k5, k6, k7, _ = k8
        # Minimal: at saturating A, B, Q=0: v(0)/v(P) - 1 = P / Kip
        v0 = solve_minimal(k8, 1e8, 1e8, 0.0, 0.0)
        vp = solve_minimal(k8, 1e8, 1e8, 1.0, 0.0)
        Kip_num = 1.0 / (v0 / vp - 1.0)
        Kip_exact = (k5 + k7) / k6
        # Minimal: at saturating P, Q, A=0: v_r(0)/v_r(B) - 1 = B / Kib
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

    assert max_rel_min < 1e-4, f"Minimal mismatch: {max_rel_min}"
    assert max_rel_iso < 1e-4, f"Isomerized mismatch: {max_rel_iso}"
    print(f"[OK] Minimal Ordered Bi-Bi Kib=(k2+k4)/k3, Kip=(k5+k7)/k6 verified (max rel err = {max_rel_min:.2e})")
    print(f"[OK] Central-isomerization Kib, Kip verified (max rel err = {max_rel_iso:.2e})")


if __name__ == "__main__":
    main()
