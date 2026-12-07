"""Render publication-quality mathematical equation PNGs for the yeast ADH1 manuscript."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "mathtext.fontset": "stix",
    "font.family": "STIXGeneral",
    "text.color": "#111827",
})

def render_single(expr: str, out_path: Path, fontsize: float = 15, pad_inches: float = 0.08, figsize=(5.5, 0.9)):
    fig = plt.figure(figsize=figsize, dpi=350)
    fig.patch.set_facecolor("white")
    fig.text(0.5, 0.5, expr, ha="center", va="center", fontsize=fontsize)
    fig.savefig(out_path, dpi=350, bbox_inches="tight", pad_inches=pad_inches, facecolor="white")
    plt.close(fig)
    print("Saved", out_path)

# 1a. Keq definition (Section 3)
render_single(
    r"$K_{\mathrm{eq}} \;=\; \dfrac{[\mathrm{Acetaldehyde}]\,[\mathrm{NADH}]\,[\mathrm{H}^+]}{[\mathrm{Ethanol}]\,[\mathrm{NAD}^+]}$",
    OUT / "eq_keq_def.png",
    fontsize=15.5,
    figsize=(5.4, 0.95),
)

# 1b. Apparent Keq(pH) (Section 3)
render_single(
    r"$K_{\mathrm{eq}}^{\prime}(\mathrm{pH}) \;=\; \dfrac{K_{\mathrm{eq}}}{10^{-\mathrm{pH}}}$",
    OUT / "eq_keq_ph.png",
    fontsize=15.5,
    figsize=(3.4, 0.9),
)

# 2. Full ADH1_Sc Ordered Bi-Bi rate law (Section 4.4)
fig, ax = plt.subplots(figsize=(8.6, 3.15), dpi=350)
fig.patch.set_facecolor("white")
ax.set_facecolor("white")
ax.axis("off")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)

# Top equation line
ax.text(
    0.01, 0.86,
    r"$v_{\mathrm{ox}} \;=\; \dfrac{E_t\,V_1\left(A B \;-\; P Q / K_{\mathrm{eq}}^{\prime}\right)}{D}, \qquad r \;=\; \dfrac{V_1}{V_2\,K_{\mathrm{eq}}^{\prime}}, \qquad f_{eb} \;=\; 1 + \dfrac{B}{K_{eb}}$",
    ha="left", va="center", fontsize=14.2,
)

# Denominator rows aligned on '=' and '+'
rows = [
    (0.63, r"$D \;=$", r"$\left(K_{ia} K_b + K_a B\right) f_{eb} + K_b A + A B$", "(ethanol oxidation)"),
    (0.46, r"$+$",     r"$r\left(K_q P\,f_{eb} + K_p Q + P Q\right)$",            "(acetaldehyde reduction)"),
    (0.28, r"$+$",     r"$\dfrac{r\,K_q A P}{K_{ia}} \;+\; \dfrac{K_a B Q}{K_{iq}}$", r"($\mathrm{NAD}^+/\mathrm{NADH}$ competition)"),
    (0.08, r"$+$",     r"$\dfrac{A B P}{K_{ip}} \;+\; \dfrac{r\,B P Q}{K_{ib}\left(1 + B / K_{ib2}\right)}$", "(acetaldehyde & partial ethanol inhibition)"),
]

for y, op, expr, note in rows:
    ax.text(0.068, y, op, ha="right", va="center", fontsize=13.5)
    ax.text(0.082, y, expr, ha="left", va="center", fontsize=13.5)
    ax.text(0.575, y, note, ha="left", va="center", fontsize=10.8, color="#4b5563")

fig.savefig(OUT / "eq_rate_law.png", dpi=350, bbox_inches="tight", pad_inches=0.10, facecolor="white")
plt.close(fig)
print("Saved", OUT / "eq_rate_law.png")
