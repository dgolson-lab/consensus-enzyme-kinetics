"""Render publication-quality numbered mathematical equation PNGs (Eqs. 1-14) for the yeast ADH1 manuscript."""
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


def render_numbered(
    expr: str,
    eq_num: str,
    out_path: Path,
    fontsize: float = 15.0,
    figsize=(8.2, 0.95),
    pad_inches: float = 0.08,
    x_expr: float = 0.46,
):
    fig, ax = plt.subplots(figsize=figsize, dpi=350)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(x_expr, 0.5, expr, ha="center", va="center", fontsize=fontsize)
    ax.text(0.985, 0.5, f"({eq_num})", ha="right", va="center", fontsize=13.5, color="#374151")
    fig.savefig(out_path, dpi=350, bbox_inches="tight", pad_inches=pad_inches, facecolor="white")
    plt.close(fig)
    print("Saved", out_path)


# Eq. 1: Keq definition (Section 2.1)
render_numbered(
    r"$K_{\mathrm{eq}} \;=\; \dfrac{[\mathrm{Acetaldehyde}]\,[\mathrm{NADH}]\,[\mathrm{H}^+]}{[\mathrm{Ethanol}]\,[\mathrm{NAD}^+]}$",
    "1",
    OUT / "eq_keq_def.png",
    fontsize=15.5,
    figsize=(7.6, 0.95),
)

# Eq. 2: Apparent Keq(pH) (Section 2.1)
render_numbered(
    r"$K_{\mathrm{eq}}^{\prime}(\mathrm{pH}) \;=\; \dfrac{K_{\mathrm{eq}}}{10^{-\mathrm{pH}}}$",
    "2",
    OUT / "eq_keq_ph.png",
    fontsize=15.5,
    figsize=(7.6, 0.90),
)

# Eqs. 3-5: Simplified Ordered Bi-Bi steady-state rate law (Figure 2B, Section 2.2.1)
fig, ax = plt.subplots(figsize=(8.8, 3.85), dpi=350)
fig.patch.set_facecolor("white"); ax.set_facecolor("white"); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)

ax.text(0.01, 0.89,
        r"$v_{\mathrm{ox}} \;=\; \dfrac{E_t\,V_1\left(A B \;-\; P Q / K_{\mathrm{eq}}^{\prime}\right)}{D_{\mathrm{2B}}}$",
        ha="left", va="center", fontsize=14.2)
ax.text(0.99, 0.89, "(3)", ha="right", va="center", fontsize=13.5, color="#374151")

ax.text(0.01, 0.69,
        r"$r \;=\; \dfrac{V_1}{V_2\,K_{\mathrm{eq}}^{\prime}}$",
        ha="left", va="center", fontsize=14.0)
ax.text(0.99, 0.69, "(4)", ha="right", va="center", fontsize=13.5, color="#374151")

rows_5 = [
    (0.49, r"$D_{\mathrm{2B}} \;=$", r"$K_{ia} K_b + K_b A + K_a B + A B$", "(ethanol oxidation)"),
    (0.35, r"$+$",                   r"$r\left(K_q P + K_p Q + P Q\right)$", "(acetaldehyde reduction)"),
    (0.20, r"$+$",                   r"$\dfrac{r\,K_q A P}{K_{ia}} \;+\; \dfrac{K_a B Q}{K_{iq}}$", r"($\mathrm{NAD}^+/\mathrm{NADH}$ competition)"),
    (0.06, r"$+$",                   r"$\dfrac{A B P}{K_{ip}} \;+\; \dfrac{r\,B P Q}{K_{ib}}$", "(central-complex product inhibition)"),
]
for y, op, expr, note in rows_5:
    ax.text(0.085, y, op, ha="right", va="center", fontsize=13.5)
    ax.text(0.100, y, expr, ha="left", va="center", fontsize=13.5)
    ax.text(0.555, y, note, ha="left", va="center", fontsize=10.8, color="#4b5563")
ax.text(0.99, 0.275, "(5)", ha="right", va="center", fontsize=13.5, color="#374151")

fig.savefig(OUT / "eq_bibi_core.png", dpi=350, bbox_inches="tight", pad_inches=0.10, facecolor="white")
plt.close(fig)
print("Saved", OUT / "eq_bibi_core.png")

# Eqs. 6-9: Full Figure 2A King-Altman steady-state rate law (Section 2.2.1; reuses r from Eq. 4)
fig, ax = plt.subplots(figsize=(9.2, 4.75), dpi=350)
fig.patch.set_facecolor("white"); ax.set_facecolor("white"); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)

ax.text(0.01, 0.91,
        r"$v_{\mathrm{ox}} \;=\; \dfrac{E_t\,V_1\left(A B \;-\; P Q / K_{\mathrm{eq}}^{\prime}\right)\left(1 + B / K_{\mathrm{esc}}\right)}{D_{\mathrm{2A}}}$",
        ha="left", va="center", fontsize=13.8)
ax.text(0.99, 0.91, "(6)", ha="right", va="center", fontsize=13.5, color="#374151")

ax.text(0.01, 0.76,
        r"$f_{\mathrm{EQB}} \;=\; 1 + \dfrac{B}{K_{IB}}$",
        ha="left", va="center", fontsize=13.6)
ax.text(0.99, 0.76, "(7)", ha="right", va="center", fontsize=13.5, color="#374151")

ax.text(0.01, 0.62,
        r"$f_{\mathrm{EQ}} \;=\; \dfrac{V_1 K_q}{V_2 K_{iq}}$",
        ha="left", va="center", fontsize=13.6)
ax.text(0.99, 0.62, "(8)", ha="right", va="center", fontsize=13.5, color="#374151")

rows_9 = [
    (0.45, r"$D_{\mathrm{2A}} \;=$", r"$K_{ia} K_b\!\left(1 + \dfrac{B}{K_{eb}}\right) + K_b A + K_a B + A B\!\left(1 + f_{\mathrm{EQ}}\dfrac{B}{K_{IB}}\right)$", "(EB & EQB on ox.)"),
    (0.32, r"$+$",                   r"$r\!\left[K_q P\!\left(1 + \dfrac{B}{K_{eb}}\right) + K_p Q\,f_{\mathrm{EQB}} + P Q\right]$", "(EB & EQB on red.)"),
    (0.19, r"$+$",                   r"$\dfrac{r\,K_q A P}{K_{ia}} \;+\; \dfrac{K_a B Q}{K_{iq}}\,f_{\mathrm{EQB}}$", "(coenzyme competition)"),
    (0.06, r"$+$",                   r"$\dfrac{A B P}{K_{ip}} \;+\; \dfrac{r\,B P Q}{K_{ib}}\!\left(1 + \dfrac{B}{K_{\mathrm{esc}}^{\prime}}\right)$", "(partial ethanol bypass)"),
]
for y, op, expr, note in rows_9:
    ax.text(0.085, y, op, ha="right", va="center", fontsize=12.6)
    ax.text(0.100, y, expr, ha="left", va="center", fontsize=12.6)
    ax.text(0.675, y, note, ha="left", va="center", fontsize=10.4, color="#4b5563")
ax.text(0.99, 0.255, "(9)", ha="right", va="center", fontsize=13.5, color="#374151")

fig.savefig(OUT / "eq_full_2A.png", dpi=350, bbox_inches="tight", pad_inches=0.10, facecolor="white")
plt.close(fig)
print("Saved", OUT / "eq_full_2A.png")

# Eqs. 10-12: Consensus ADH1_Sc (M4) rate law (Section 2.2.4; reuses r from Eq. 4)
fig, ax = plt.subplots(figsize=(8.8, 3.85), dpi=350)
fig.patch.set_facecolor("white"); ax.set_facecolor("white"); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)

ax.text(0.01, 0.89,
        r"$v_{\mathrm{ox}} \;=\; \dfrac{E_t\,V_1\left(A B \;-\; P Q / K_{\mathrm{eq}}^{\prime}\right)}{D}$",
        ha="left", va="center", fontsize=14.2)
ax.text(0.99, 0.89, "(10)", ha="right", va="center", fontsize=13.5, color="#374151")

ax.text(0.01, 0.69,
        r"$f_{eb} \;=\; 1 + \dfrac{B}{K_{eb}}$",
        ha="left", va="center", fontsize=14.0)
ax.text(0.99, 0.69, "(11)", ha="right", va="center", fontsize=13.5, color="#374151")

rows_12 = [
    (0.49, r"$D \;=$", r"$\left(K_{ia} K_b + K_a B\right) f_{eb} + K_b A + A B$", "(ethanol oxidation)"),
    (0.35, r"$+$",     r"$r\left(K_q P\,f_{eb} + K_p Q + P Q\right)$", "(acetaldehyde reduction)"),
    (0.20, r"$+$",     r"$\dfrac{r\,K_q A P}{K_{ia}} \;+\; \dfrac{K_a B Q}{K_{iq}}$", r"($\mathrm{NAD}^+/\mathrm{NADH}$ competition)"),
    (0.06, r"$+$",     r"$\dfrac{A B P}{K_{ip}} \;+\; \dfrac{r\,B P Q}{K_{ib}\left(1 + B / K_{ib2}\right)}$", "(acetaldehyde & partial ethanol inhib.)"),
]
for y, op, expr, note in rows_12:
    ax.text(0.068, y, op, ha="right", va="center", fontsize=13.2)
    ax.text(0.082, y, expr, ha="left", va="center", fontsize=13.2)
    ax.text(0.545, y, note, ha="left", va="center", fontsize=10.5, color="#4b5563")
ax.text(0.99, 0.275, "(12)", ha="right", va="center", fontsize=13.5, color="#374151")

fig.savefig(OUT / "eq_rate_law.png", dpi=350, bbox_inches="tight", pad_inches=0.10, facecolor="white")
plt.close(fig)
print("Saved", OUT / "eq_rate_law.png")

# Eq. 13: Section 2.4.2 hierarchical regression equation — number sits NEXT TO the equation!
fig, ax = plt.subplots(figsize=(13.2, 2.35), dpi=350)
fig.patch.set_facecolor("white"); ax.set_facecolor("white"); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)


def draw_underbrace(ax, x0, x1, y_top, label, color="#4b5563"):
    xm = 0.5 * (x0 + x1)
    h = 0.085
    xs = [x0, x0 + 0.005, xm - 0.005, xm, xm + 0.005, x1 - 0.005, x1]
    ys = [y_top, y_top - h * 0.55, y_top - h * 0.55, y_top - h, y_top - h * 0.55, y_top - h * 0.55, y_top]
    ax.plot(xs, ys, color=color, lw=1.2)
    ax.text(xm, y_top - h - 0.055, label, ha="center", va="top", fontsize=10.5, color=color, linespacing=1.18)


# Equation shifted slightly left so (13) sits inline on the right at the exact same y=0.68
ax.text(0.004, 0.68, r"$\log_{10} y_{i,q} \;=$", ha="left", va="center", fontsize=13.8)
ax.text(0.125, 0.68, r"$a_{0,q}$", ha="center", va="center", fontsize=13.8)
ax.text(0.158, 0.68, r"$+$", ha="center", va="center", fontsize=13.3)
ax.text(0.238, 0.68, r"$a_{1,q}(\mathrm{pH}-7.3)$", ha="center", va="center", fontsize=13.3)
ax.text(0.322, 0.68, r"$+$", ha="center", va="center", fontsize=13.3)
ax.text(0.418, 0.68, r"$a_{2,q}\!\left[S(\mathrm{pH})-S(7.3)\right]$", ha="center", va="center", fontsize=13.3)
ax.text(0.518, 0.68, r"$+$", ha="center", va="center", fontsize=13.3)
ax.text(0.642, 0.68, r"$\dfrac{E_q}{R\ln 10}\!\left(\dfrac{1}{303.15}-\dfrac{1}{T+273.15}\right)$", ha="center", va="center", fontsize=13.0)
ax.text(0.766, 0.68, r"$+$", ha="center", va="center", fontsize=13.3)
ax.text(0.844, 0.68, r"$\delta_{\mathrm{scale}} + u_{s,q} + \varepsilon$", ha="center", va="center", fontsize=13.0)
ax.text(0.992, 0.68, "(13)", ha="right", va="center", fontsize=13.8, color="#374151")

draw_underbrace(ax, 0.106, 0.144, 0.49, "Ref. value\n(pH 7.3, 30 °C)")
draw_underbrace(ax, 0.172, 0.304, 0.49, "Linear pH\nslope")
draw_underbrace(ax, 0.338, 0.498, 0.49, "Smooth pH\ncurvature (spline)")
draw_underbrace(ax, 0.536, 0.748, 0.49, "Arrhenius temperature\nscaling (relative to 30 °C)")
draw_underbrace(ax, 0.782, 0.906, 0.49, "Hull scale,\nlab & residual")

fig.savefig(OUT / "eq_regression.png", dpi=350, bbox_inches="tight", pad_inches=0.08, facecolor="white")
plt.close(fig)
print("Saved", OUT / "eq_regression.png")

# Eq. 14: Section 2.6 typical fold prediction error (%) in standard LaTeX math notation
render_numbered(
    r"$E_{\mathrm{fold}} \;=\; \left[\exp\!\left(\sqrt{\dfrac{1}{n}\sum_{i=1}^{n}\left(\ln\dfrac{y_{\mathrm{pred},i}}{y_{\mathrm{obs},i}}\right)^{\!2}}\,\right) \;-\; 1\right] \times 100\%$",
    "14",
    OUT / "eq_fold_error.png",
    fontsize=14.8,
    figsize=(9.2, 1.35),
    x_expr=0.45,
)
