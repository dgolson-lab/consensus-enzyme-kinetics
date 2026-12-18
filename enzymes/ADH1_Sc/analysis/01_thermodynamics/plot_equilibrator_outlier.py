"""eQuilibrator's 80 training values for ethanol + NAD = acetaldehyde + NADH, by source -> equilibrator_outlier.png"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows = csv.DictReader(l for l in open(_P.SUMMARY_DIR / 'equilibrator_adh_estimation_report.csv', encoding='utf-8-sig') if not l.startswith('#'))
by = {}
for r in rows:
    if r['description'] == 'ethanol(aq) + NAD(aq) = acetaldehyde(aq) + NADH(aq)': by.setdefault(r['reference'], []).append(float(r['untransformed_dg_kJ_per_mol']))
J = '89JEE/SHI'; order = sorted(by, key=lambda k: (k == J, len(by[k]), k))          # bottom to top
# FEBS Journal 1.5-column width (125 mm = 4.92 in): width 8.0 in -> 15.5 pt = ~9.5-10 pt printed
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 15.0, 'axes.labelsize': 15.5, 'xtick.labelsize': 15.0, 'ytick.labelsize': 14.0, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False, 'axes.edgecolor': '#bbbbbb', 'xtick.color': '#555555'})
fig, ax = plt.subplots(figsize=(8.0, 5.6))

def _jitter_y(xs, amp=0.22):
    """Deterministic alternating vertical jitter sorted by x so overlapping points resolve cleanly."""
    n = len(xs)
    if n <= 1:
        return np.zeros(n)
    order_idx = np.argsort(xs)
    # Build alternating offsets within [-amp, +amp]
    offsets = np.zeros(n)
    levels = np.linspace(-amp, amp, min(n, 5))
    # Order levels to maximize separation of adjacent x-values (e.g., -a, +a, 0, -a/2, +a/2)
    seq = [-amp, amp, -0.45 * amp, 0.45 * amp, 0.0] if n >= 4 else ([-amp, amp, 0.0] if n == 3 else [-0.7 * amp, 0.7 * amp])
    for rank, orig in enumerate(order_idx):
        offsets[orig] = seq[rank % len(seq)]
    return offsets

for i, k in enumerate(order):
    ax.axhline(i, color='#eeeeee', lw=1, zorder=0)
    xs = np.array(by[k], float)
    ys = i + _jitter_y(xs, amp=0.23)
    ax.plot(xs, ys, 'o', color='#f47230' if k == J else '#257de0', mec='white', mew=.75, ms=7.8, alpha=0.92, zorder=3)

ax.axvline(63.9, color='#191919', lw=1.6, ls='--', zorder=1)
ax.text(63.4, len(order) - .25, 'eQuilibrator: 63.9', ha='right', va='bottom', fontsize=13.5)
ax.annotate(
    'high-pressure study',
    xy=(55.8, len(order) - 1),
    xytext=(65.3, len(order) - 1),
    va='center', ha='left', fontsize=13.5, color='#191919',
    bbox=dict(fc='white', ec='none', pad=1.5),
    arrowprops=dict(arrowstyle='->', color='#c2410c', lw=1.4, shrinkA=2, shrinkB=2),
    zorder=4,
)
ax.set_yticks(range(len(order))); ax.set_yticklabels([f'{k} ({len(by[k])})' for k in order]); ax.tick_params(axis='y', length=0); ax.set_ylim(-.7, len(order) + .45)
ax.set_xlim(48.5, 79.0)
ax.set_xticks([50, 55, 60, 65, 70, 75])
ax.set_xlabel('Untransformed ΔG (kJ/mol)'); ax.set_ylabel('TECRDB source (n)')
fig.suptitle('equilibrator-api v0.6.0 training values (89JEE/SHI outlier)', x=0.03, y=0.975, ha='left', fontweight='bold', fontsize=15.0)
fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.93)); fig.savefig(_P.FIGURES_DIR / 'figS1_equilibrator_outlier.png', dpi=300, facecolor='white'); plt.close(fig)
