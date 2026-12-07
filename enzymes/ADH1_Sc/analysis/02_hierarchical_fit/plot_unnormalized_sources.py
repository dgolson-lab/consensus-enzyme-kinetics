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
    'V1': 'V1, ethanol oxidation\n(s⁻¹)',
    'V2': 'V2, acetaldehyde red.\n(s⁻¹)',
    'Ka': 'Km NAD⁺\n(mM)',
    'Kb': 'Km ethanol\n(mM)',
    'Kq': 'Km NADH\n(mM)',
    'Kp': 'Km acetaldehyde\n(mM)',
    'Kia': 'Kia, NAD⁺\n(mM)',
    'Kiq': 'Kiq, NADH\n(mM)',
}
COL = {'A': '#257de0', 'B': '#00b894', 'C': '#8a8a8a'}
MK = {'A': 'o', 'B': 's', 'C': '^'}
KL = '#f47230'
TXT = {'A': 'A: constants and rates used', 'B': 'B: some Km and Ki used', 'C': 'C: not used'}

rows = list(csv.DictReader(open(HERE / 'all_sources.csv', encoding='utf-8')))
for r in rows:
    r['published'] = float(r['published'])
    r['at_pH7p3_30C'] = float(r['at_pH7p3_30C']) if r['at_pH7p3_30C'] != '' else ''

# Keep the exact same row order as fig5_all_sources.png
src = {}
for r in rows:
    if r['at_pH7p3_30C'] != '' or r['source'] == 'Suarez 1987':
        src.setdefault(r['source'], r)
order = sorted(src, key=lambda s: (src[s]['tier'], int(''.join(c for c in s if c.isdigit())[:4]), s))
y = {s: -i - 'ABC'.index(src[s]['tier']) * 0.8 for i, s in enumerate(order)}

plt.rcParams.update({
    'font.size': 9,
    'axes.edgecolor': '#bbbbbb',
    'text.color': '#191919',
    'xtick.color': '#666666',
    'ytick.color': '#191919',
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.axisbelow': True,
})

def ticks(axis):
    axis.set_major_locator(LogLocator(base=10.0, subs=(1.0, 3.0)))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))

def style(r):
    k = r['source'] == 'Klinman 1975'
    return dict(color=KL if k else COL[r['tier']], marker='D' if k else MK[r['tier']])

# Build UNNORMALIZED figure (all published rows, before active-site, pH, or T normalization)
fig, axs = plt.subplots(1, 8, figsize=(19.2, 0.34 * len(order) + 2.8), sharey=True)
for ax, k in zip(axs, NAME):
    vals_all = []
    vals_AB = []
    for r in rows:
        if r['constant'] != k or r['source'] not in y:
            continue
        v = r['published']
        vals_all.append(v)
        if r['tier'] in ('A', 'B'):
            vals_AB.append(v)
        st = style(r)
        hollow = r['T_C'] == ''
        ax.plot(
            v,
            y[r['source']],
            st['marker'],
            ms=7.8,
            mfc='white' if hollow else st['color'],
            mec=st['color'] if hollow else 'white',
            mew=1.4 if hollow else 0.85,
            zorder=3,
        )
    ax.set_xscale('log')
    a, b = min(vals_all) * 0.72, max(vals_all) * 1.40
    c, s = np.sqrt(a * b), max(b / a, 15.0) ** 0.5
    ax.set_xlim(c / s, c * s)
    ticks(ax.xaxis)
    fold_all = max(vals_all) / min(vals_all)
    fold_ab = max(vals_AB) / min(vals_AB)
    ax.set_title(f"{NAME[k]}\n(range: {fold_all:.0f}× all; {fold_ab:.0f}× A/B)", fontsize=9.3)
    ax.tick_params(axis='y', length=0)
    for s_ in order:
        ax.axhline(y[s_], color='#ededed', lw=0.8, zorder=0)

axs[0].set_yticks([y[s] for s in order], order)
axs[0].set_ylim(min(y.values()) - 0.7, 0.7)
fig.suptitle(
    'Yeast ADH1 constants as published across all 30 sources (before pH, temperature, or active-site normalization)',
    x=0.01,
    ha='left',
    fontsize=13.5,
    fontweight='bold',
)
handles = (
    [plt.Line2D([], [], ls='', ms=8, mec='white', color=COL[t], marker=MK[t], label=TXT[t]) for t in 'ABC']
    + [plt.Line2D([], [], ls='', ms=8, mec='white', color=KL, marker='D', label='Klinman 1975 (C, outlier)')]
    + [plt.Line2D([], [], ls='', marker='^', mfc='white', mec='#8a8a8a', ms=8, label='conditions not fully stated')]
)
fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.01, 1 - 0.58 / fig.get_figheight()), ncol=5, frameon=False, fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 1 - 0.92 / fig.get_figheight()))

out1 = _P.FIGURES_DIR / 'fig4_unnormalized_sources.png'
out2 = _P.FIGURES_DIR / 'fig4_unnormalized_sources.png'
out3 = MS_FIG / 'fig5_unnormalized.svg'
fig.savefig(out1, dpi=180, facecolor='white')
fig.savefig(out2, dpi=180, facecolor='white')
fig.savefig(out3, facecolor='white')
plt.close(fig)
print(f'Saved {out1} and {out2} ({len(order)} sources)')
