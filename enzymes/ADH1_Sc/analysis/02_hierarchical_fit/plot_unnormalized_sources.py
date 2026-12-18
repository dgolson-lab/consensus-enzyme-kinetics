"""Generate unnormalized cross-study comparison figure (fig5_unnormalized.png)
matching the exact row layout, colors, and style of fig5_all_sources.png,
plus print exact before-vs-after spread statistics.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullLocator, FuncFormatter

HERE = _P.RESULTS_DIR
MS_FIG = _P.FIGURES_DIR

NAME = {
    'V1': '$V_1$\n(s⁻¹)',
    'V2': '$V_2$\n(s⁻¹)',
    'Ka': '$K_a$ (NAD⁺)\n(mM)',
    'Kb': '$K_b$ (EtOH)\n(mM)',
    'Kq': '$K_q$ (NADH)\n(mM)',
    'Kp': '$K_p$ (AcH)\n(mM)',
    'Kia': '$K_{ia}$ (NAD⁺)\n(mM)',
    'Kiq': '$K_{iq}$ (NADH)\n(mM)',
}
COL = {'A': '#257de0', 'B': '#00b894', 'C': '#8a8a8a'}
MK = {'A': 'o', 'B': 's', 'C': '^'}
KL = '#f47230'
TXT = {'A': 'A: constants and rates used', 'B': 'B: some Km and Ki used', 'C': 'C: not used'}

rows = list(csv.DictReader(open(HERE / 'all_sources.csv', encoding='utf-8')))
for r in rows:
    r['published'] = float(r['published'])
    r['at_pH7p3_30C'] = float(r['at_pH7p3_30C']) if r['at_pH7p3_30C'] != '' else ''

# Sort chronologically (before quality grading is introduced in Section 2.3.2)
src = {}
for r in rows:
    if r['at_pH7p3_30C'] != '' or r['source'] == 'Suarez 1987':
        src.setdefault(r['source'], r)
order = sorted(src, key=lambda s: (int(''.join(c for c in s if c.isdigit())[:4]), s))
y = {s: -i for i, s in enumerate(order)}

# Sized for FEBS Journal 2-column width (180 mm = 7.09 in):
# width = 16.0 in -> 22.6 pt font scales to 10.0 pt at 7.09 in print width.
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 22.0,
    'axes.edgecolor': '#bbbbbb',
    'text.color': '#191919',
    'xtick.color': '#444444',
    'ytick.color': '#191919',
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.axisbelow': True,
})

def set_clean_log_ticks(ax, lo, hi):
    # Pick 2-3 well-separated ticks (min 0.45 decades apart) so tick labels never overlap
    decades = np.arange(np.floor(np.log10(lo)) - 1, np.ceil(np.log10(hi)) + 2)
    vals = [10.0 ** d for d in decades if lo * 1.05 <= 10.0 ** d <= hi * 0.95]
    if len(vals) < 2:
        vals = sorted([m * 10.0 ** d for d in decades for m in (1.0, 3.0) if lo * 1.05 <= m * 10.0 ** d <= hi * 0.95])
    # Greedily thin so adjacent ticks are separated by at least 0.48 log10 units
    if len(vals) > 3:
        vals = [vals[0], vals[len(vals)//2], vals[-1]]
    thinned = []
    for v in vals:
        if not thinned or np.log10(v / thinned[-1]) >= 0.45:
            thinned.append(v)
    if len(thinned) < 2 and len(vals) >= 2:
        thinned = [vals[0], vals[-1]]
    ax.set_xticks(thinned)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v/1000:g}k' if v >= 1000 else f'{v:g}'))
    for lbl in ax.get_xticklabels():
        lbl.set_rotation(35)
        lbl.set_ha('right')

def _jitter_offsets(vals, amp=0.25):
    """Deterministic alternating vertical jitter sorted by value so overlapping points separate cleanly."""
    n = len(vals)
    if n <= 1:
        return np.zeros(n)
    idx = np.argsort(vals)
    seq = [-amp, amp, -0.45 * amp, 0.45 * amp, 0.0] if n >= 4 else ([-amp, amp, 0.0] if n == 3 else [-0.7 * amp, 0.7 * amp])
    out = np.zeros(n)
    for rank, orig in enumerate(idx):
        out[orig] = seq[rank % len(seq)]
    return out

UNI_COL = '#257de0'

# Build UNNORMALIZED figure (chronological, uniform color; wider panels + jitter for clarity)
fig, axs = plt.subplots(1, 8, figsize=(21.0, 0.58 * len(order) + 3.4), sharey=True)
for ax, k in zip(axs, NAME):
    by_src = {}
    vals_all = []
    for r in rows:
        if r['constant'] != k or r['source'] not in y:
            continue
        vals_all.append(r['published'])
        by_src.setdefault(r['source'], []).append(r)
    for s_name, rs in by_src.items():
        vs = [r['published'] for r in rs]
        dy = _jitter_offsets(vs, amp=0.25)
        for r, off in zip(rs, dy):
            hollow = r['T_C'] == ''
            ax.plot(
                r['published'],
                y[s_name] + off,
                'o',
                ms=8.2,
                mfc='white' if hollow else UNI_COL,
                mec=UNI_COL if hollow else 'white',
                mew=1.8 if hollow else 0.75,
                alpha=0.92,
                zorder=3,
            )
    ax.set_xscale('log')
    a, b = min(vals_all) * 0.65, max(vals_all) * 1.55
    c, s = np.sqrt(a * b), max(b / a, 18.0) ** 0.5
    lo, hi = c / s, c * s
    ax.set_xlim(lo, hi)
    set_clean_log_ticks(ax, lo, hi)
    ax.set_title(NAME[k], fontsize=21.5, pad=12)
    ax.tick_params(axis='y', length=0, labelsize=21.5)
    ax.tick_params(axis='x', labelsize=19.5)
    for s_ in order:
        ax.axhline(y[s_], color='#ededed', lw=0.9, zorder=0)

axs[0].set_yticks([y[s] for s in order], order)
axs[0].set_ylim(min(y.values()) - 0.75, 0.75)
fig.suptitle(
    'Yeast ADH1 constants as published (chronological, before normalization)',
    x=0.01,
    y=0.992,
    ha='left',
    fontsize=25.0,
    fontweight='bold',
)
handles = [
    plt.Line2D([], [], ls='', ms=11, mec='white', color=UNI_COL, marker='o', label='Published constant (pH and T stated)'),
    plt.Line2D([], [], ls='', marker='o', mfc='white', mec=UNI_COL, ms=11, mew=2.0, label='Assay conditions not fully stated'),
]
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.01, 1 - 0.48 / fig.get_figheight()), ncol=2, frameon=False, fontsize=21.0)
fig.tight_layout(rect=(0.0, 0.0, 0.99, 1 - 1.05 / fig.get_figheight()), w_pad=1.0)

out1 = _P.FIGURES_DIR / 'fig4_unnormalized_sources.png'
out3 = MS_FIG / 'fig5_unnormalized.svg'
fig.savefig(out1, dpi=300, facecolor='white')
fig.savefig(out3, facecolor='white')
plt.close(fig)
print(f'Saved {out1} ({len(order)} sources)')
