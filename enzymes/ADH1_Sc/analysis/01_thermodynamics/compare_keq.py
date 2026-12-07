"""Measured ADH equilibrium constants (Goldberg et al. 1993, pp. 523-525) against eQuilibrator -> keq_comparison.csv, fig7.

Needs equilibrator-api and matplotlib. Keq.H = K' x 10^-pH, in M, ethanol oxidation direction.
'No Jee 1989' leaves out that paper's 12 values from eQuilibrator's training data (equilibrator_adh_training_data.csv, from the
eQuilibrator estimation report, 2026-12-03). Exact for a least-squares fit: new = (old - sum(w y)) / (1 - sum(w)) over the rows dropped.
Temperature: eQuilibrator's own (25 C energies held constant), or its 25 C value moved with dH = 47 kJ/mol (Burton 1974).
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from equilibrator_api import ComponentContribution, Q_
cc = ComponentContribution(); rxn = cc.parse_reaction_formula('kegg:C00469 + kegg:C00003 = kegg:C00084 + kegg:C00004')
R = 8.314462e-3; DH = 47.
tr = list(csv.DictReader(open(_P.SUMMARY_DIR / 'equilibrator_adh_training_data.csv', encoding='utf-8'))); OLD = 63.9058                             # estimate in the report, kJ/mol
w_ = np.array([(float(r['weight']), float(r['untransformed_dg_kJ_per_mol'])) for r in tr if r['reference'] == '89JEE/SHI'])
SHIFT = (OLD - np.sum(w_[:, 0]*w_[:, 1]))/(1 - w_[:, 0].sum()) - OLD; print(f'leaving out Jee 1989 raises dG by {SHIFT:.2f} kJ/mol')
def eq(T, pH, I, vh=False, nojee=False):
    """eQuilibrator K'.H (M)"""
    t = 25 if vh else T
    cc.p_h, cc.ionic_strength, cc.p_mg, cc.temperature = Q_(pH), Q_(f'{I} M'), Q_(7.0), Q_(f'{t + 273.15} K')
    k = np.exp(-(cc.standard_dg_prime(rxn).value.m_as('kJ/mol') + SHIFT*nojee)/(R*(t + 273.15)))
    return k*10.**-pH*(np.exp(-DH/R*(1/(T + 273.15) - 1/298.15)) if vh else 1)

d = list(csv.DictReader(open(_P.SUMMARY_DIR / 'goldberg_keq.csv', encoding='utf-8')))
for r in d:
    T, pH = float(r['T_C']), float(r['pH']); r['KH'] = float(r['Keq_app'])*10**-pH
    r['cols'] = [r['KH']] + ([eq(T, pH, float(r['I_M']), v, m)/r['KH'] for v, m in ((0, 0), (1, 0), (1, 1))] if r['I_M'] else ['']*3)
with open(_P.RESULTS_DIR / 'keq_comparison.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['source', 'grade', 'T_C', 'pH', 'I_M', 'Keq_app', 'Keq_H_M', 'eQ/measured (eQ temperature)', 'eQ/measured (dH 47)', 'eQ/measured (dH 47, no Jee 1989)'])
    for r in d: w.writerow([r['source'], r['grade'], r['T_C'], r['pH'], r['I_M'], r['Keq_app'], f"{r['KH']:.3g}"] + [f'{x:.2f}' if x != '' else '' for x in r['cols'][1:]])
for s in ('Backlin 1958', 'Burton 1974', 'Cornell 1979'):
    for T in sorted({r['T_C'] for r in d if r['source'] == s}, key=float):
        print(s, T, np.round(np.median([r['cols'][1:] for r in d if r['source'] == s and r['T_C'] == T], axis=0), 2))

print('Keq for the model: eQuilibrator without Jee 1989, 25 C, pH 7.3, I 0.25 M, no Mg:', f'{eq(25, 7.3, .25, False, True):.3e} M')
G = '#666666'; plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bbbbbb', 'xtick.color': G, 'ytick.color': G, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#eeeeee', 'axes.axisbelow': True})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 5.4), sharey=True)
sel = lambda f: [r for r in d if f(r)]
def pt(ax, rs, mk, l, scale=lambda r: 1, x='T_C', **k): ax.plot([float(r[x]) for r in rs], [r['KH']*1e12*scale(r) for r in rs], mk, ls='none', label=l, **k)
pt(a, sel(lambda r: r['grade'] in 'CD' and r['KH'] > 1e-12), 'x', 'grade C and D (one point off scale)', color='#999999', ms=6)
pt(a, sel(lambda r: r['grade'] == 'B'), 's', 'grade B', mfc='white', mec=G, mew=1.4, ms=7)
pt(a, sel(lambda r: r['source'][:2] == 'Bu'), '^', 'Burton 1974 (A), low salt', color='#f47230', mec='white', ms=9)
pt(a, sel(lambda r: r['source'][:2] == 'Ba' and r['I_M'] == '0.1'), 'o', 'Bäcklin 1958 (A), I 0.1 M', color='#257de0', mec='white', ms=9)
a.plot([26], [13], 'D', mfc='white', mec='#191919', mew=1.4, ms=8, label='Hayes & Velick 1954 (not in Goldberg)')
g = np.linspace(10, 43, 34)
a.plot(g, [eq(t, 7, .1)*1e12 for t in g], color='#191919', lw=2, label='eQuilibrator, I 0.1 M')
a.plot(g, [eq(t, 7, .1, True)*1e12 for t in g], color='#191919', lw=2, ls='--', label='eQuilibrator at 25 °C, then ΔH 47 kJ/mol')
a.plot(g, [eq(t, 7, .1, True, True)*1e12 for t in g], color='#00b894', lw=2, ls='--', label='same, without Jee 1989')
a.set_xlabel('Temperature (°C)'); a.set_ylabel('Keq = [acetaldehyde][NADH][H⁺] / [ethanol][NAD⁺]  (pM)'); a.set_title('Against temperature', loc='left')
to25 = lambda r: np.exp(-30/R*(1/298.15 - 1/(float(r['T_C']) + 273.15)))
pt(b, sel(lambda r: r['source'][:2] == 'Ba' and r['T_C'] == '20' and r['pH'] == '7.0'), 'o', 'Bäcklin 1958, moved from 20 to 25 °C', to25, 'I_M', color='#257de0', mec='white', ms=9)
g = np.linspace(0, .8, 60)
b.plot(g, [eq(25, 7, i)*1e12 for i in g], color='#191919', lw=2, label='eQuilibrator')
b.plot(g, [eq(25, 7, i, False, True)*1e12 for i in g], color='#00b894', lw=2, label='eQuilibrator, without Jee 1989')
b.set_xlabel('Ionic strength (M)'); b.set_title('Against ionic strength, 25 °C, pH 7', loc='left')
for x in (a, b): x.set_yscale('log'); x.set_yticks([2, 5, 10, 20, 50]); x.set_yticklabels(['2', '5', '10', '20', '50']); x.minorticks_off(); x.set_ylim(2, 80); x.legend(frameon=False, fontsize=8.5, loc='upper left')
fig.suptitle('ADH equilibrium constant: measurements graded by Goldberg 1993, and eQuilibrator', x=.01, ha='left', fontsize=12, fontweight='bold')
fig.tight_layout(); fig.savefig(_P.FIGURES_DIR / 'fig7_keq_diagnostics.png', dpi=150, facecolor='white')
