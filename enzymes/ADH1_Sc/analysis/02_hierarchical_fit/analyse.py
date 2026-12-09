"""Fit, per-study comparison, checks on papers left out of the fit, and figures.

Uses the curated constants table in data/summary/constants.csv as the primary entry point.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fitlib import *

LO, HI, REF_PH, REF_T = 5.5, 9.3, 7.3, 30
obs = load(); core = [o for o in obs if LO <= o['pH'] <= HI]
m = consensus(); hull = m.b[-3]

# ---------- 1. coefficients ----------
with open(_P.RESULTS_DIR / 'fit_coefficients.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['quantity', 'a0', 'a1', 'a2', 'E_kJ_mol', 'E_se', 'value_at_pH7.3_30C'])
    for i, q in enumerate(Q):
        b = m.b[i*m.nb:(i+1)*m.nb]; se = np.sqrt(m.C[i*m.nb+3, i*m.nb+3]); w.writerow([q, *[f'{x:.4f}' for x in b[:3]], f'{b[3]:.1f}', f'{se:.1f}', f'{10**b[0]:.4g}'])
    w.writerow(['log10 Keq (30 C, M)', f'{m.b[-2]:.4f}', '', '', f'{m.b[-1]:.1f}', f'{np.sqrt(m.C[-1,-1]):.1f}', f'{10**m.b[-2]:.3g}'])
    w.writerow(['log10 Hull enzyme scale', f'{hull:.4f}', '', '', '', '', f'{10**hull:.3f}'])

# ---------- 2. conventional constants, every study moved to pH 7.3 and 30 C ----------
CON = {'V1': ('V1', None), 'Ka': ('V1', 'V1/Ka'), 'Kb': ('V1', 'V1/Kb'), 'Kia': ('Kia', None), 'V2': ('V2', None), 'Kq': ('V2', 'V2/Kq'), 'Kp': ('V2', 'V2/Kp'), 'Kiq': ('Kiq', None)}
LAB = {'V1': 'V1, ethanol oxidation (s-1)', 'Ka': 'Km NAD+ (mM)', 'Kb': 'Km ethanol (mM)', 'Kia': 'Kia, NAD+ (mM)', 'V2': 'V2, acetaldehyde reduction (s-1)', 'Kq': 'Km NADH (mM)', 'Kp': 'Km acetaldehyde (mM)', 'Kiq': 'Kiq, NADH (mM)'}
def pc(k, pH, T, h=False):
    a, b = CON[k]; return m.pred(a, pH, T, h)[0] - (m.pred(b, pH, T, h)[0] if b else 0)
rows = [r for r in csv.DictReader(open(_P.SUMMARY_DIR / 'constants.csv', encoding='utf-8'))]
res = {}
for r in rows:
    pH, T = float(r['pH']), float(r['T_C'])
    if not LO <= pH <= HI: continue
    n = ('V1', 'Ka', 'Kb', 'Kia') if r['direction'] == 'ox' else ('V2', 'Kq', 'Kp', 'Kiq')
    for k, c in zip(n, ('V', 'Kc', 'Ks', 'Kd')):
        if r[c]: res.setdefault(k, {}).setdefault(r['study'], []).append(np.log10(float(r[c])) - pc(k, pH, T, r['lab'] == 'Hull'))
INFIT = ['Dickenson 1975', 'Gould 1988', 'Plapp 2023/24', 'Gould 1990', 'Wratten 1963', 'Schopp 1976', 'Hayes 1954', 'Hasinoff 1987']; CHECK = ['Ganzhorn 1987', 'Pal 2009']
with open(_P.RESULTS_DIR / 'parameter_ranges.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['constant at pH 7.3, 30 C', 'fitted'] + INFIT + [c + ' (not in fit)' for c in CHECK] + ['sd_log10', '95% range factor', 'low', 'high'])
    for k in CON:
        v = 10**pc(k, REF_PH, REF_T); sd = np.sqrt(np.mean([np.mean(np.square(res[k][s])) for s in INFIT if s in res[k]])); fac = 10**(1.96*sd)
        w.writerow([LAB[k], f'{v:.3g}'] + [f'{v*10**np.mean(res[k][s]):.3g}' if s in res[k] else '' for s in INFIT + CHECK] + [f'{sd:.3f}', f'{fac:.2f}', f'{v/fac:.3g}', f'{v*fac:.3g}'])
print(open(_P.RESULTS_DIR / 'parameter_ranges.csv', encoding='utf-8').read()); print(open(_P.RESULTS_DIR / 'fit_coefficients.csv', encoding='utf-8').read())

# ---------- 3. papers not used in the fit: measured / predicted ----------
ext = [('Creaser 1990', 7.3, 25, dict(V1=90, Ka=.357, Kb=14.8, Kia=.249)),
       ('Karlovic 1976 (binding)', 7.0, 25, dict(Kia=.300, Kiq=.022)),
       ('Ganzhorn 1987', 7.3, 30, dict(V1=340, Ka=.17, Kb=17, Kia=.92, V2=1700, Kq=.11, Kp=1.1, Kiq=.031)), ('Pal 2009', 7.3, 30, dict(V1=480, Ka=.19, Kb=18, Kia=1.3, V2=3500, Kq=.21, Kp=1.08, Kiq=.05))]
for pH, V2, Kq, Kp, Kiq in ((7.2, 420, .18, .36, .063), (8.1, 200, .070, .29, .014), (8.5, 150, .11, .39, .039), (9.1, 150, .21, .74, .081)): ext.append((f'Klinman 1975 pH {pH}', pH, 25, dict(V2=V2, Kq=Kq, Kp=Kp, Kiq=Kiq)))
for pH, Ka, Kb in ((6.5, .269, 23), (7.5, .234, 19.4), (8.5, .207, 17.3)): ext.append((f'Mazid & Laidler 1982 pH {pH}', pH, 25.5, dict(Ka=Ka, Kb=Kb)))
with open(_P.RESULTS_DIR / 'held_out_check.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['paper'] + [k + ' measured/predicted' for k in CON] + ['typical fold difference'])
    for nme, pH, T, d in ext:
        r = {k: np.log10(v) - pc(k, pH, T) for k, v in d.items()}; w.writerow([nme] + [f'{10**r[k]:.2f}' if k in r else '' for k in CON] + [f'{10**np.median(np.abs(list(r.values()))):.2f}'])
print(open(_P.RESULTS_DIR / 'held_out_check.csv', encoding='utf-8').read())

# ---------- 4. figures ----------
C = {'Dickenson 1975': ('#257de0', 'o'), 'Dickenson 1977': ('#257de0', 'D'), 'Gould 1988': ('#f47230', 's'), 'Plapp 2023/24': ('#00b894', '^')}
GREY = '#666666'; OTHER = {'Gould 1990': 'v', 'Pal 2009': 'P', 'Wratten 1963': 'X'}
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': '#191919', 'text.color': '#191919', 'xtick.color': GREY, 'ytick.color': GREY, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#ececec', 'grid.linewidth': .8, 'axes.axisbelow': True})
T8 = {'V1': 'V1: ethanol oxidation (s⁻¹)', 'V1/Ka': 'V1 / Km NAD⁺ (mM⁻¹ s⁻¹)', 'V1/Kb': 'V1 / Km ethanol (mM⁻¹ s⁻¹)', 'Kia': 'Kia: NAD⁺ dissociation (mM)', 'V2': 'V2: acetaldehyde reduction (s⁻¹)', 'V2/Kq': 'V2 / Km NADH (mM⁻¹ s⁻¹)', 'V2/Kp': 'V2 / Km acetaldehyde (mM⁻¹ s⁻¹)', 'Kiq': 'Kiq: NADH dissociation (mM)'}
full = load(True)
def mark(ax, s, x, y, **k):
    if s in C: ax.plot(x, y, C[s][1], color=C[s][0], ms=7, mec='white', mew=1, label=s, zorder=3, **k)
    elif s in OTHER: ax.plot(x, y, OTHER[s], mfc='white', mec=GREY, ms=7, mew=1.3, label=s, zorder=2, **k)
def finish(fig, axs, name, title):
    h = {}
    for a in axs.flat:
        for H, L in zip(*a.get_legend_handles_labels()): h.setdefault(L, H)
    fig.suptitle(title, x=.01, ha='left', fontsize=12, fontweight='bold'); fig.legend(h.values(), h.keys(), loc='upper left', bbox_to_anchor=(.005, .968), ncol=8, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, .94)); fig.savefig(_P.FIGURES_DIR / name, dpi=150, facecolor='white'); plt.close(fig)
for adj in (0, 1):
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.4))
    for ax, q in zip(axs.flat, T8):
        for s in list(C) + list(OTHER):
            p = [o for o in full if o['study'] == s and o['q'] == q and o['T'] in (25, 30)]
            if not p: continue
            y = [o['y'] - (m.pred(q, o['pH'], o['T'], o['lab'] == 'Hull')[0] - m.pred(q, o['pH'], 30)[0] if adj else 0) for o in p]
            mark(ax, s, [o['pH'] for o in p], 10**np.array(y), linestyle='none')
        if adj:
            g = np.linspace(6, 9.2, 80); z = np.array([m.pred(q, x, 30) for x in g])
            ax.fill_between(g, 10**(z[:, 0]-1.96*z[:, 1]), 10**(z[:, 0]+1.96*z[:, 1]), color='#191919', alpha=.12, lw=0); ax.plot(g, 10**z[:, 0], color='#191919', lw=2, label='consensus fit, 95% band')
        ax.set_yscale('log'); ax.set_title(T8[q], fontsize=10, loc='left'); ax.set_xlabel('pH')
    finish(fig, axs, ('fig1_pH_as_published.png', 'fig2_pH_adjusted_with_fit.png')[adj], ('Yeast ADH1 constants against pH, as published (Dickenson and Wratten 25 °C, others 30 °C)', 'The same constants moved to 30 °C and one enzyme basis, with the consensus fit')[adj])
fig, axs = plt.subplots(2, 4, figsize=(15, 7.4)); g = np.linspace(14, 44, 60)
kar = {'Kiq': [(4,7.1),(9,9.6),(16,12),(24,22),(30,33),(41,66)], 'Kia': [(5,200),(8,220),(12,256),(15,250),(23,230),(25,300),(29,335),(33,360),(37,370),(40,390)]}
for ax, q in zip(axs.flat, T8):
    for s in ('Dickenson 1975', 'Gould 1988', 'Plapp 2023/24'):
        p = [o for o in core if o['study'] == s and o['q'] == q and (abs(o['pH']-7.05) < .01 if s[0] == 'D' else abs(o['pH']-7.1) < .25)]
        mark(ax, s, [o['T'] for o in p], [10**(o['y'] - (hull if o['lab'] == 'Hull' and q in RATE else 0) - (m.pred(q, o['pH'], o['T'])[0] - m.pred(q, 7.05, o['T'])[0])) for o in p], linestyle='none')
    ax.plot(g, [10**m.pred(q, 7.05, t)[0] for t in g], color='#191919', lw=2, label='consensus fit')
    if q in kar: ax.plot(*np.array([(t, k/1e3) for t, k in kar[q]]).T, 'P', mfc='white', mec=GREY, ms=7, mew=1.3, label='Karlović 1976, direct binding', linestyle='none')
    ax.set_yscale('log'); lo_, hi_ = ax.get_ylim(); mid = np.sqrt(lo_*hi_); sp = max(hi_/lo_, 12)**.5; ax.set_ylim(mid/sp, mid*sp)   # at least a decade, so noise is not magnified
    ax.set_title(T8[q], fontsize=10, loc='left'); ax.set_xlabel('Temperature (°C)')
finish(fig, axs, 'fig3_temperature.png', 'Temperature dependence at pH 7.05, on one enzyme basis')
# D2O
d = [r for r in csv.DictReader(open(_P.source_csv('ADH357_Fig3A_pL_profiles.csv'), encoding='utf-8')) if r['substrate'] == '1-butanol']
X = {s: np.array(sorted((float(r['pL']), float(r['log10_V1_over_Kb'])) for r in d if r['solvent'] == s)) for s in ('H2O', 'D2O')}
lo, hi = max(X[s][0, 0] for s in X), min(X[s][-1, 0] for s in X); p = [(x, y - np.interp(x, *X['H2O'].T)) for x, y in X['D2O'] if lo <= x <= hi]
W = {}
for r in csv.DictReader(open(_P.SOURCES_DIR / 'ADH381_Welsh1980' / 'values.csv', encoding='utf-8')):
    if r['quantity'] == 'solvent_isotope_effect' and r['pH']:
        t = r['location'][:9].strip(', '); v = float(r['value']); e = float(r['error'])/v; v = v if 'D2O)/k(H2O' in r['symbol_in_paper'] else 1/v; W.setdefault(t, []).append((float(r['pH']), v, v*e))
fig, ax = plt.subplots(figsize=(8.4, 4.8)); ax.axhline(1, color='#999999', lw=1)
ax.plot([a for a, _ in p], [10**b for _, b in p], '^', color='#00b894', ms=8, mec='white', label='butanol oxidation, V/K (Plapp 2024, Fig. 3A)')
inv = {}
for r in csv.DictReader(open(_P.source_csv('ADH357_Fig4_proton_inventory.csv'), encoding='utf-8')):
    if r['substrate'] == '1-butanol': inv.setdefault(float(r['pH']), {})[float(r['mole_fraction_D2O'])] = float(r['V1_over_Kb_mM-1_s-1'])
ax.plot(list(inv), [v[max(v)]/v[min(v)] for v in inv.values()], '^', mfc='white', mec='#00b894', mew=1.6, ms=8, label='butanol oxidation, V/K (Plapp 2024, Fig. 4)')
for t, col, mk, l in (('Table I', '#257de0', 'o', 'p-methoxybenzaldehyde reduction, V (Welsh 1980)'), ('Table III', '#f47230', 's', 'p-methoxybenzyl alcohol oxidation, V (Welsh 1980)')):
    a = np.array(W[t]); ax.errorbar(*a.T[:2], yerr=a.T[2], fmt=mk, color=col, ms=8, mec='white', elinewidth=1.2, label=l)
ax.plot([7.0], [1.0], 'D', mfc='white', mec=GREY, ms=8, mew=1.3, label='ethanol oxidation, "no significant effect" (Gould 1988)')
ax.set_ylim(0, 4.2); ax.set_xlabel('pH or pD'); ax.set_ylabel('rate in D₂O / rate in H₂O'); ax.legend(frameon=False, fontsize=8.5, loc='upper left', ncol=1); ax.set_title('Solvent isotope effects (Welsh 1980: commercial enzyme, may reflect ADH2)', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(_P.FIGURES_DIR / 'figS5_D2O.png', dpi=150, facecolor='white')
