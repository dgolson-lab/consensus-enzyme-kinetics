"""Generate Figure 2: Full physical mechanism of yeast ADH1 (Panel A) and simplified
Ordered Bi-Bi steady-state core (Panel B) in identical spatial layout.

Supports 3 panel-framing styles (with graphical species legend at bottom):
  - style=1: White rounded panels on pale grey canvas; plain bold A / B in grey strip above
  - style=2: White background with thin hairline grey box around each panel; A / B outside above
  - style=3: White rounded panels on pale grey canvas + high-contrast dark charcoal [A] / [B] badges

Outputs:
  - enzymes/ADH1_Sc/figures/fig2_mechanism.png (300 DPI)
  - enzymes/ADH1_Sc/figures/fig2_mechanism.svg
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = Path(__file__).resolve().parent

# Color palette (consistent across panels & species)
COL_E = "#111827"        # Free enzyme E / active arrows & k-labels (near-black)
COL_A = "#1d4ed8"        # NAD+ (cobalt blue)
COL_B = "#047857"        # Ethanol (emerald green)
COL_P = "#c2410c"        # Acetaldehyde (burnt orange)
COL_Q = "#6d28d9"        # NADH (purple)
COL_SUB = "#4b5563"      # Neutral gray text / separators
COL_CANVAS = "#eef2f6"   # Very pale cool-grey backdrop for Styles 1 & 3
COL_FRAME = "#cbd5e1"    # Hairline grey panel border for Style 2
COL_BADGE_BG = "#334155" # Dark slate/charcoal badge background for Style 3
COL_LEG_BG = "#f8fafc"   # Subtle bottom legend bar (Style 2)
COL_ISO_BG = "#e8f1fd"   # Soft blue shading (borderless) for EA_open <-> EA_closed
COL_RL_BG = "#fef3c7"    # Soft amber shading (borderless) for rate-limiting callouts
COL_RL_TXT = "#92400e"   # Dark amber text
COL_RL_ARR = "#d97706"   # Amber squiggly annotation arrow
COL_NOTE_BG = "#f1f5f9"  # Soft slate shading (borderless) for Panel B summary
COL_GHOST_BG = "#f7f9fb" # Very light ghost box in Panel B
COL_GHOST = "#dfe4ec"    # Very light gray arrows (~82% lighter) in Panel B
COL_GHOST_TXT = "#d4dae3"# Very light gray text (~82% lighter) in Panel B


def draw_rich_text(
    ax,
    x: float,
    y: float,
    tokens: list,
    fontsize: float = 11.0,
    bold: bool = False,
    alpha: float = 1.0,
    zorder: int = 4,
) -> None:
    """Draw horizontally centered multi-colored text tokens with zero overlap."""
    areas = []
    for item in tokens:
        if len(item) == 2:
            txt, col = item
            fs, fw = fontsize, ("bold" if bold else "normal")
        else:
            txt, col, fs, fw = item
        areas.append(
            TextArea(
                txt,
                textprops=dict(color=col, fontsize=fs, fontweight=fw, alpha=alpha),
            )
        )
    packer = HPacker(children=areas, align="baseline", pad=0, sep=0)
    ab = AnnotationBbox(
        packer,
        (x, y),
        xycoords="data",
        frameon=False,
        box_alignment=(0.5, 0.5),
        pad=0,
        zorder=zorder,
    )
    ax.add_artist(ab)


def draw_species(
    ax,
    x: float,
    y: float,
    code_tokens: list,
    tag: str | None = None,
    tag_color: str = COL_SUB,
    alpha: float = 1.0,
) -> None:
    """Draw large bold species symbol with optional compact functional tag below."""
    draw_rich_text(ax, x, y, code_tokens, fontsize=23.0, bold=True, alpha=alpha, zorder=4)
    if tag:
        ax.text(
            x, y - 0.44, tag,
            ha="center", va="center",
            fontsize=13.5, color=tag_color, alpha=alpha, zorder=4,
        )


def draw_double_arrow(
    ax,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color: str = COL_E,
    offset: float = 0.08,
    linestyle: str = "-",
    lw: float = 1.8,
    alpha: float = 1.0,
    top_tokens: list | None = None,
    bot_tokens: list | None = None,
    label_offset: float = 0.24,
    top_shift: tuple[float, float] = (0.0, 0.0),
    bot_shift: tuple[float, float] = (0.0, 0.0),
    fontsize: float = 9.6,
) -> None:
    """Draw a parallel forward/reverse mechanism arrow pair with rich labels."""
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    length = np.hypot(dx, dy)
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux

    f_start = (x1 + nx * offset, y1 + ny * offset)
    f_end = (x2 + nx * offset, y2 + ny * offset)
    r_start = (x2 - nx * offset, y2 - ny * offset)
    r_end = (x1 - nx * offset, y1 - ny * offset)

    kw = dict(
        arrowstyle="-|>,head_length=5.5,head_width=3.2",
        color=color,
        lw=lw,
        linestyle=linestyle,
        alpha=alpha,
        mutation_scale=1.0,
        shrinkA=0,
        shrinkB=0,
        zorder=2,
    )
    ax.add_patch(FancyArrowPatch(f_start, f_end, **kw))
    ax.add_patch(FancyArrowPatch(r_start, r_end, **kw))

    mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    if top_tokens:
        draw_rich_text(
            ax,
            mx + nx * (offset + label_offset) + top_shift[0],
            my + ny * (offset + label_offset) + top_shift[1],
            top_tokens,
            fontsize=fontsize,
            alpha=alpha,
            zorder=4,
        )
    if bot_tokens:
        draw_rich_text(
            ax,
            mx - nx * (offset + label_offset) + bot_shift[0],
            my - ny * (offset + label_offset) + bot_shift[1],
            bot_tokens,
            fontsize=fontsize,
            alpha=alpha,
            zorder=4,
        )


def draw_squiggly_arrow(
    ax,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color: str = COL_RL_ARR,
    lw: float = 1.25,
    amp: float = 0.046,
    waves: float = 2.8,
) -> None:
    """Draw a wavy (squiggly) annotation arrow so callouts are distinct from reaction arrows."""
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    length = np.hypot(dx, dy)
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux

    head_len = min(0.16, 0.25 * length)
    wave_frac = max(0.0, (length - head_len) / length)

    t = np.linspace(0.0, wave_frac, 120)
    envelope = np.sin(np.pi * (t / wave_frac)) ** 0.7 if wave_frac > 0 else 0.0
    wiggle = amp * envelope * np.sin(2.0 * np.pi * waves * (t / wave_frac))

    xs = x1 + dx * t + nx * wiggle
    ys = y1 + dy * t + ny * wiggle
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=3)

    ax.add_patch(
        FancyArrowPatch(
            (xs[-1], ys[-1]),
            (x2, y2),
            arrowstyle="-|>,head_length=5.0,head_width=3.0",
            color=color,
            lw=lw,
            mutation_scale=1.0,
            shrinkA=0,
            shrinkB=0,
            zorder=3,
        )
    )


def draw_panel(ax, panel: str, style: int) -> None:
    is_A = panel == "A"
    ax.set_xlim(0.0, 15.6)
    ax.set_ylim(0.0, 6.40)
    ax.axis("off")

    # Panel container rectangle (chemistry sits strictly inside [0.16..15.44, 0.12..5.66])
    card_x, card_y, card_w, card_h = 0.16, 0.12, 15.28, 5.54
    if style in (1, 3):
        # White rounded card on pale grey canvas (borderless)
        ax.add_patch(
            FancyBboxPatch(
                (card_x, card_y), card_w, card_h,
                boxstyle="round,pad=0.02,rounding_size=0.18",
                facecolor="white",
                edgecolor="none",
                zorder=-2,
            )
        )
    elif style == 2:
        # Thin hairline light-grey frame on pure white page
        ax.add_patch(
            FancyBboxPatch(
                (card_x, card_y), card_w, card_h,
                boxstyle="round,pad=0.02,rounding_size=0.16",
                facecolor="white",
                edgecolor=COL_FRAME,
                lw=1.05,
                zorder=-2,
            )
        )

    # Panel title OUTSIDE above the container!
    title_text = "Full physical mechanism of yeast ADH1" if is_A else "Simplified Ordered Bi-Bi core"
    if style == 3:
        ax.add_patch(
            FancyBboxPatch(
                (0.22, 5.78), 0.38, 0.38,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                facecolor=COL_BADGE_BG,
                edgecolor="none",
                zorder=3,
            )
        )
        ax.text(
            0.41, 5.97, panel,
            ha="center", va="center", fontsize=14.0, fontweight="bold", color="white", zorder=4,
        )
        ax.text(
            0.78, 5.97, title_text,
            ha="left", va="center", fontsize=16.5, fontweight="bold", color=COL_E, zorder=4,
        )
    else:
        # Large bold panel letter (>= EABPQ 23 pt) paired with panel title
        ax.text(
            0.22, 6.02, panel,
            ha="left", va="center", fontsize=26.0, fontweight="bold", color=COL_E, zorder=4,
        )
        ax.text(
            0.76, 6.01, title_text,
            ha="left", va="center", fontsize=17.5, fontweight="bold", color=COL_E, zorder=4,
        )

    dx = 0.22
    pos = {
        "E_L": (0.65 + dx, 2.58),
        "EAo": (3.00 + dx, 4.02),
        "EAc": (5.85 + dx, 4.02),
        "EA_mid": (4.425 + dx, 4.02),
        "EB": (4.425 + dx, 0.86),
        "EAB": (8.25 + dx, 2.58),
        "EQP": (10.35 + dx, 2.58),
        "EQ": (12.45 + dx, 2.58),
        "EQB": (12.45 + dx, 0.86),
        "E_R": (14.55 + dx, 2.58),
    }

    # ------------------------------------------------------------------
    # 1. Borderless shaded EA_open <-> EA_closed conformational region
    # ------------------------------------------------------------------
    box_x0, box_w = 1.68 + dx, 5.48
    if is_A:
        ax.add_patch(
            FancyBboxPatch(
                (box_x0, 3.48), box_w, 2.02,
                boxstyle="round,pad=0.04,rounding_size=0.18",
                facecolor=COL_ISO_BG,
                edgecolor="none",
                zorder=0,
            )
        )
        ax.text(
            4.42 + dx, 5.20,
            "Domain closure (12–13°) & Glu68–Zn inversion",
            ha="center", va="center", fontsize=13.2, fontweight="bold", color=COL_A, zorder=2,
        )
        ax.text(
            4.42 + dx, 4.82,
            "High-affinity EtOH pocket → ~98% flux via EA",
            ha="center", va="center", fontsize=12.6, color="#1e40af", zorder=2,
        )
    else:
        ax.add_patch(
            FancyBboxPatch(
                (box_x0, 4.54), box_w, 0.96,
                boxstyle="round,pad=0.04,rounding_size=0.16",
                facecolor=COL_GHOST_BG,
                edgecolor="none",
                zorder=0,
            )
        )
        ax.text(
            4.42 + dx, 5.24,
            "EA isomerization collapsed into single EA state",
            ha="center", va="center", fontsize=12.8, style="italic", color=COL_GHOST_TXT, zorder=1,
        )

    # ------------------------------------------------------------------
    # 2. Species nodes
    # ------------------------------------------------------------------
    draw_species(ax, *pos["E_L"], [("E", COL_E)])
    draw_species(ax, *pos["EAB"], [("E", COL_E), ("A", COL_A), ("B", COL_B)])
    draw_species(ax, *pos["EQP"], [("E", COL_E), ("Q", COL_Q), ("P", COL_P)])
    draw_species(ax, *pos["EQ"], [("E", COL_E), ("Q", COL_Q)])
    draw_species(ax, *pos["E_R"], [("E", COL_E)])

    if is_A:
        draw_species(
            ax, *pos["EAo"],
            [("E", COL_E), ("A", COL_A), (r"$_{\mathrm{open}}$", COL_SUB, 15.0, "bold")],
        )
        draw_species(
            ax, *pos["EAc"],
            [("E", COL_E), ("A", COL_A), (r"$_{\mathrm{closed}}$", COL_SUB, 15.0, "bold")],
        )
    else:
        ax.text(2.58 + dx, 4.82, r"EA$_{\mathrm{open}}$", ha="center", va="center",
                fontsize=13.0, color=COL_GHOST_TXT, zorder=1)
        ax.text(6.26 + dx, 4.82, r"EA$_{\mathrm{closed}}$", ha="center", va="center",
                fontsize=13.0, color=COL_GHOST_TXT, zorder=1)
        ax.text(4.42 + dx, 4.82, r"$k_{15},\,k_{16}$ (collapsed)", ha="center", va="center",
                fontsize=12.0, style="italic", color=COL_GHOST_TXT, zorder=1)
        draw_species(ax, *pos["EA_mid"], [("E", COL_E), ("A", COL_A)])

    if is_A:
        draw_species(ax, *pos["EB"], [("E", COL_E), ("B", COL_B)], tag="(minor, ~1–2%)")
        draw_species(ax, *pos["EQB"], [("E", COL_E), ("Q", COL_Q), ("B", COL_B)], tag="(abortive)")
    else:
        draw_species(ax, *pos["EB"], [("EB", COL_GHOST_TXT)], tag="(omitted)", tag_color=COL_GHOST_TXT, alpha=0.85)
        draw_species(ax, *pos["EQB"], [("EQB", COL_GHOST_TXT)], tag="(omitted)", tag_color=COL_GHOST_TXT, alpha=0.85)

    # ------------------------------------------------------------------
    # 3. Arrows — Main Ordered Spine (ALL BLACK, ALL k-LABELS BLACK)
    # ------------------------------------------------------------------
    FS_K = 14.8
    FS_S = 14.5
    if is_A:
        draw_double_arrow(
            ax, (1.02 + dx, 2.86), (1.92 + dx, 3.60),
            color=COL_E, offset=0.09, lw=2.0,
            top_tokens=[("+A", COL_A, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_1$", COL_E, FS_K, "normal")],
            bot_tokens=[(r"$k_2$", COL_E, FS_K, "normal")],
            label_offset=0.33, top_shift=(-0.34, 0.22), bot_shift=(0.14, -0.08),
        )
        draw_double_arrow(
            ax, (4.00 + dx, 4.02), (4.76 + dx, 4.02),
            color=COL_E, offset=0.09, lw=2.0,
            top_tokens=[(r"$k_{15}$", COL_E, FS_K, "normal")],
            bot_tokens=[(r"$k_{16}$", COL_E, FS_K, "normal")],
            label_offset=0.28,
        )
        draw_double_arrow(
            ax, (6.88 + dx, 3.60), (7.68 + dx, 2.88),
            color=COL_E, offset=0.09, lw=2.0,
            top_tokens=[("+B", COL_B, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_3$", COL_E, FS_K, "normal")],
            bot_tokens=[(r"$k_4$", COL_E, FS_K, "normal")],
            label_offset=0.33, top_shift=(0.36, 0.22), bot_shift=(-0.12, -0.08),
        )
    else:
        draw_double_arrow(
            ax, (1.04 + dx, 2.82), (3.76 + dx, 3.88),
            color=COL_E, offset=0.09, lw=2.0,
            top_tokens=[("+A", COL_A, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_1$", COL_E, FS_K, "normal")],
            bot_tokens=[(r"$k_2$", COL_E, FS_K, "normal")],
            label_offset=0.33, top_shift=(-0.28, 0.16), bot_shift=(0.08, -0.06),
        )
        draw_double_arrow(
            ax, (5.08 + dx, 3.88), (7.68 + dx, 2.84),
            color=COL_E, offset=0.09, lw=2.0,
            top_tokens=[("+B", COL_B, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_3$", COL_E, FS_K, "normal")],
            bot_tokens=[(r"$k_4$", COL_E, FS_K, "normal")],
            label_offset=0.33, top_shift=(0.30, 0.16), bot_shift=(-0.08, -0.06),
        )

    draw_double_arrow(
        ax, (8.94 + dx, 2.60), (9.64 + dx, 2.60),
        color=COL_E, offset=0.09, lw=2.0,
        top_tokens=[(r"$k_9$", COL_E, FS_K, "normal")],
        bot_tokens=[(r"$k_{10}$", COL_E, FS_K, "normal")],
        label_offset=0.30,
    )
    draw_double_arrow(
        ax, (11.06 + dx, 2.60), (11.84 + dx, 2.60),
        color=COL_E, offset=0.09, lw=2.0,
        top_tokens=[(r"$-$P", COL_P, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_5$", COL_E, FS_K, "normal")],
        bot_tokens=[(r"$k_6$", COL_E, FS_K, "normal")],
        label_offset=0.31,
    )
    draw_double_arrow(
        ax, (13.08 + dx, 2.60), (14.04 + dx, 2.60),
        color=COL_E, offset=0.09, lw=2.0,
        top_tokens=[(r"$-$Q", COL_Q, FS_S, "bold"), (", ", COL_E, FS_S, "normal"), (r"$k_7$", COL_E, FS_K, "normal")],
        bot_tokens=[(r"$k_8$", COL_E, FS_K, "normal")],
        label_offset=0.31,
    )

    # ------------------------------------------------------------------
    # 4. Arrows — Minor EB Loop (k11-k14) & Abortive EQB (k17-k18)
    # ------------------------------------------------------------------
    minor_arr_col = COL_E if is_A else COL_GHOST
    minor_alpha = 0.90 if is_A else 0.72
    minor_lw = 1.65 if is_A else 1.25
    FS_M = 13.8

    draw_double_arrow(
        ax, (1.06 + dx, 2.24), (3.72 + dx, 1.12),
        color=minor_arr_col, offset=0.085, lw=minor_lw, linestyle="--", alpha=minor_alpha,
        top_tokens=[("+B", COL_B if is_A else COL_GHOST_TXT, FS_M, "bold"), (", ", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal"), (r"$k_{11}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal")],
        bot_tokens=[(r"$k_{12}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal")],
        label_offset=0.33, top_shift=(0.24, 0.02), bot_shift=(-0.10, -0.08),
    )
    draw_double_arrow(
        ax, (5.14 + dx, 1.12), (7.60 + dx, 2.22),
        color=minor_arr_col, offset=0.085, lw=minor_lw, linestyle="--", alpha=minor_alpha,
        top_tokens=[("+A", COL_A if is_A else COL_GHOST_TXT, FS_M, "bold"), (", ", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal"), (r"$k_{13}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal")],
        bot_tokens=[(r"$k_{14}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal")],
        label_offset=0.33, top_shift=(-0.24, 0.02), bot_shift=(0.10, -0.08),
    )
    draw_double_arrow(
        ax, (12.45 + dx, 2.12), (12.45 + dx, 1.30),
        color=minor_arr_col, offset=0.09, lw=minor_lw, linestyle="--", alpha=minor_alpha,
    )
    draw_rich_text(
        ax, 11.62 + dx, 1.71,
        [("+B", COL_B if is_A else COL_GHOST_TXT, FS_M, "bold"), (", ", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal"), (r"$k_{17}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal")],
        alpha=minor_alpha,
    )
    draw_rich_text(
        ax, 13.48 + dx, 1.71,
        [(r"$k_{18}$", COL_E if is_A else COL_GHOST_TXT, FS_M, "normal"), (r" ($K_{\mathrm{IB}}$)", COL_SUB if is_A else COL_GHOST_TXT, 13.0, "normal")],
        alpha=minor_alpha,
    )

    # ------------------------------------------------------------------
    # 5. Borderless Panel A Rate-Limiting Callouts (Panel B grey box removed)
    # ------------------------------------------------------------------
    if is_A:
        ax.add_patch(
            FancyBboxPatch(
                (2.58 + dx, 2.22), 3.68, 0.84,
                boxstyle="round,pad=0.04,rounding_size=0.14",
                facecolor=COL_RL_BG, edgecolor="none", zorder=1,
            )
        )
        ax.text(
            4.42 + dx, 2.80,
            r"Rate-limiting for $V_2$: $k_{16},\,k_2$",
            ha="center", va="center", fontsize=12.8, fontweight="bold", color=COL_RL_TXT, zorder=3,
        )
        ax.text(
            4.42 + dx, 2.45,
            r"(domain opening / NAD$^+$ release)",
            ha="center", va="center", fontsize=11.8, color=COL_RL_TXT, zorder=3,
        )
        draw_squiggly_arrow(ax, (4.38 + dx, 3.09), (4.38 + dx, 3.46), color=COL_RL_ARR, lw=1.5, amp=0.042, waves=2.0)
        draw_squiggly_arrow(ax, (2.54 + dx, 2.74), (2.06 + dx, 2.88), color=COL_RL_ARR, lw=1.5, amp=0.038, waves=2.0)

        ax.add_patch(
            FancyBboxPatch(
                (8.56 + dx, 4.18), 5.44, 0.96,
                boxstyle="round,pad=0.04,rounding_size=0.14",
                facecolor=COL_RL_BG, edgecolor="none", zorder=1,
            )
        )
        ax.text(
            11.28 + dx, 4.84,
            r"Rate-limiting for $V_1$: $k_7$ (NADH release)",
            ha="center", va="center", fontsize=13.0, fontweight="bold", color=COL_RL_TXT, zorder=3,
        )
        ax.text(
            11.28 + dx, 4.46,
            r"and partly $k_9$ (hydride transfer; $^{\mathrm{D}}V_1 \approx 1.8$)",
            ha="center", va="center", fontsize=12.0, color=COL_RL_TXT, zorder=3,
        )
        draw_squiggly_arrow(ax, (9.60 + dx, 4.14), (9.28 + dx, 3.24), color=COL_RL_ARR, lw=1.5, amp=0.045, waves=2.5)
        draw_squiggly_arrow(ax, (12.92 + dx, 4.14), (13.52 + dx, 3.24), color=COL_RL_ARR, lw=1.5, amp=0.045, waves=2.5)


def draw_legend(ax, style: int) -> None:
    """Draw graphical species legend bar at bottom defining E, A, B, P, Q."""
    ax.set_xlim(0.0, 15.6)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    bg = "white" if style in (1, 3) else COL_LEG_BG
    ec = "none" if style in (1, 3) else COL_FRAME
    lw = 0.0 if style in (1, 3) else 0.9
    ax.add_patch(
        FancyBboxPatch(
            (0.16, 0.14), 15.28, 0.72,
            boxstyle="round,pad=0.02,rounding_size=0.16",
            facecolor=bg, edgecolor=ec, lw=lw, zorder=0,
        )
    )
    items = [
        (2.05, [("E", COL_E, 21.0, "bold"), (" = ADH1 enzyme", COL_E, 16.5, "normal")]),
        (5.30, [("A", COL_A, 21.0, "bold"), (r" = NAD$^+$", COL_A, 16.5, "normal")]),
        (8.05, [("B", COL_B, 21.0, "bold"), (" = ethanol", COL_B, 16.5, "normal")]),
        (11.15, [("P", COL_P, 21.0, "bold"), (" = acetaldehyde", COL_P, 16.5, "normal")]),
        (14.15, [("Q", COL_Q, 21.0, "bold"), (" = NADH", COL_Q, 16.5, "normal")]),
    ]
    for x, toks in items:
        draw_rich_text(ax, x, 0.50, toks, zorder=3)


def render(style: int, out_png: Path, out_svg: Path | None = None) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "mathtext.fontset": "dejavusans",
    })
    fig, (axA, axB, axL) = plt.subplots(
        3, 1, figsize=(15.0, 12.2),
        gridspec_kw={"height_ratios": [1.0, 1.0, 0.14], "hspace": 0.06},
    )
    page_bg = COL_CANVAS if style in (1, 3) else "white"
    fig.patch.set_facecolor(page_bg)

    draw_panel(axA, "A", style)
    draw_panel(axB, "B", style)
    draw_legend(axL, style)

    plt.subplots_adjust(left=0.012, right=0.988, top=0.988, bottom=0.012)
    fig.savefig(out_png, dpi=300, facecolor=page_bg)
    if out_svg is not None:
        fig.savefig(out_svg, facecolor=page_bg)
    plt.close(fig)
    print(f"Saved style {style} -> {out_png}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--style", type=int, default=1, choices=[1, 2, 3])
    ap.add_argument("--out-png", type=Path, default=HERE / "fig2_mechanism.png")
    ap.add_argument("--out-svg", type=Path, default=HERE / "fig2_mechanism.svg")
    ap.add_argument("--no-svg", action="store_true")
    args = ap.parse_args()
    render(args.style, args.out_png, None if args.no_svg else args.out_svg)


if __name__ == "__main__":
    main()
