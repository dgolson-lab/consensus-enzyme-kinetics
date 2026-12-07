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
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False, 'axes.edgecolor': '#bbbbbb', 'xtick.color': '#555555'})
fig, ax = plt.subplots(figsize=(8, 5))
for i, k in enumerate(order):
    ax.axhline(i, color='#eeeeee', lw=1, zorder=0)
    ax.plot(by[k], [i]*len(by[k]), 'o', color='#f47230' if k == J else '#257de0', mec='white', mew=.8, ms=8, zorder=3)
ax.axvline(63.9, color='#191919', lw=1.3, ls='--', zorder=1); ax.text(63.6, len(order) - .35, 'eQuilibrator estimate, 63.9', ha='right', va='bottom', fontsize=9.5)
ax.text(56, len(order) - 1, 'high-pressure study', va='center', fontsize=9.5, color='#191919', bbox=dict(fc='white', ec='none', pad=1.5))
ax.set_yticks(range(len(order))); ax.set_yticklabels([f'{k} ({len(by[k])})' for k in order]); ax.tick_params(axis='y', length=0); ax.set_ylim(-.6, len(order) + .3)
ax.set_xlabel('Untransformed ΔG (kJ/mol)'); ax.set_ylabel('TECRDB source (number of values)')
ax.set_title('Ethanol + NAD = acetaldehyde + NADH:\n89JEE/SHI is far from the other 13 sources', loc='left', fontweight='bold', fontsize=12)
fig.tight_layout(); fig.savefig(_P.FIGURES_DIR / 'figS1_equilibrator_outlier.png', dpi=160, facecolor='white')
