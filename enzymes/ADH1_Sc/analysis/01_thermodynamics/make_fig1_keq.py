"""Figure 1: ADH equilibrium constant against temperature (A) and ionic strength (B) -> manuscript/figures/fig1_keq.png.

Keq = [acetaldehyde][NADH][H+]/[ethanol][NAD+] (M) = K' x 10^-pH. Grade-A data from Goldberg et al. 1993 (goldberg_keq.csv).
Ionic strength: extended Debye-Hueckel, log10 Keq(I) = log10 Keq(0.25) + 4 A [f(I) - f(0.25)], f = sqrt(I)/(1 + B sqrt(I)).
The 4 is the change in sum(z^2) of the charged species (NADH 2-, H+ 1+, NAD+ 1-), A = 0.509. B is fitted to Baecklin 1958 only,
so Burton 1974 (I = 0.012 M, another lab, another buffer) is an independent test. Temperature: dH = 47 kJ/mol (Burton 1974).
Run with an environment that has equilibrator-api (e.g. me25); it is used only for the grey eQuilibrator line.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from equilibrator_api import ComponentContribution, Q_

R, A, DH, IREF = 8.314462e-3, 0.509, 47., 0.25
f = lambda I, B: np.sqrt(I)/(1 + B*np.sqrt(I))
vh = lambda T: DH/R/np.log(10)*(1/298.15 - 1/(T + 273.15))            # log10 factor from 25 C to T
d = [r for r in csv.DictReader(open(_P.SUMMARY_DIR / 'goldberg_keq.csv', encoding='utf-8')) if r['I_M']]
for r in d: r['T'], r['I'], r['KH'] = float(r['T_C']), float(r['I_M']), float(r['Keq_app'])*10**-float(r['pH'])
ba = [r for r in d if r['source'][:2] == 'Ba']; bu = [r for r in d if r['source'][:2] == 'Bu']

def model(p, T, I): return p[0] + vh(T) + 4*A*(f(I, p[1]) - f(IREF, p[1]))
arr = lambda rs, k: np.array([r[k] for r in rs])
fit = least_squares(lambda p: model(p, arr(ba, 'T'), arr(ba, 'I')) - np.log10(arr(ba, 'KH')), [-11, 1.6])
L0, B = fit.x; K0 = 10**L0
burton_ratio = 10**(model(fit.x, arr(bu, 'T'), arr(bu, 'I')) - np.log10(arr(bu, 'KH')))
print(f'fit to Backlin 1958: Keq(25 C, I {IREF} M) = {K0:.3e} M, B = {B:.2f}, rms log10 = {np.sqrt(np.mean(fit.fun**2)):.3f}')
print(f'Burton 1974 predicted/measured: median {np.median(burton_ratio):.2f}, range {burton_ratio.min():.2f}-{burton_ratio.max():.2f}')
toI = lambda r, I=IREF: 10**(4*A*(f(I, B) - f(r['I'], B)))                 # move a point to ionic strength I
toT = lambda r, T=25.: 10**(vh(T) - vh(r['T']))                           # move a point to temperature T

cc = ComponentContribution(); rxn = cc.parse_reaction_formula('kegg:C00469 + kegg:C00003 = kegg:C00084 + kegg:C00004')
def eq(T, pH=7., I=IREF):
    cc.p_h, cc.ionic_strength, cc.p_mg, cc.temperature = Q_(pH), Q_(f'{I} M'), Q_(7.0), Q_(f'{T + 273.15} K')
    return np.exp(-cc.standard_dg_prime(rxn).value.m_as('kJ/mol')/(R*(T + 273.15)))*10**-pH

GREEN, BLUE, ORANGE, G = '#00a383', '#257de0', '#f47230', '#555555'
# Sized for FEBS Journal 2-column width (180 mm = 7.09 in): at figsize width 10.6 in,
# 15 pt font scales to 15 * 7.09 / 10.6 = 10.0 pt (minimum 10 pt at publication size).
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 15.0,
    'axes.titlesize': 15.5,
    'axes.labelsize': 16.0,
    'xtick.labelsize': 15.0,
    'ytick.labelsize': 15.0,
    'axes.edgecolor': '#bbbbbb',
    'xtick.color': G,
    'ytick.color': G,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.grid': True,
    'grid.color': '#eeeeee',
    'axes.axisbelow': True,
})
fig, (a, b) = plt.subplots(2, 1, figsize=(10.6, 7.6), sharey=True)
pt = lambda ax, x, y, mk, l, **k: ax.plot(x, np.array(y)*1e12, mk, ls='none', label=l, **k)

# Anchor eQuilibrator v0.6.0 curve to K0 (12.7 pM) at 25 C and compute its implied dH (kJ/mol)
eq_25 = eq(25.0)
eq_10, eq_40 = eq(10.0), eq(40.0)
implied_dH_eq = -R * np.log(eq_40 / eq_10) / (1.0 / (40.0 + 273.15) - 1.0 / (10.0 + 273.15))
print(f'eQuilibrator v0.6.0 implied dH (10-40 C, I={IREF} M): {implied_dH_eq:.1f} kJ/mol')

# A: temperature, every point moved to I = 0.25 M (linear y-axis)
g = np.linspace(10, 43, 60)
eq_anch = [eq(t) * (K0 / eq_25) * 1e12 for t in g]
a.plot(g, eq_anch, color='#999999', lw=2.4, ls='--', label=f'equilibrator-api v0.6.0\n(implied ΔH° = {implied_dH_eq:.0f} kJ/mol)')
a.plot(g, K0*10**vh(g)*1e12, color=GREEN, lw=3.5, label='van \'t Hoff fit\n(ΔH° = 47 kJ/mol)')
oth = [r for r in d if r['source'][:2] not in ('Ba', 'Bu')]
pt(a, arr(oth, 'T'), [r['KH']*toI(r) for r in oth], 's', 'Cornell 1979 (grade B)', mfc='white', mec=G, mew=1.8, ms=8.5)
pt(a, arr(bu, 'T'), [r['KH']*toI(r) for r in bu], '^', 'Burton 1974 (A),\nfrom I = 0.012 M', color=ORANGE, mec='white', ms=10.5)
pt(a, arr(ba, 'T'), [r['KH']*toI(r) for r in ba], 'o', 'Bäcklin 1958 (A),\nfrom I = 0.05–0.75 M', color=BLUE, mec='white', ms=10.0)
pt(a, [25], [K0], 'o', f'Debye–Hückel fit:\n{K0*1e12:.1f} pM at 25 °C', mfc='none', mec=GREEN, mew=2.8, ms=16, zorder=5)
a.set_xlabel('Temperature (°C)')
a.set_ylabel(r'$K_{\mathrm{eq}}$ (pM)')
a.set_title(f'Against temperature (moved to I = {IREF} M)', loc='left', pad=10)
a.set_xticks([10, 20, 30, 40])
a.set_xlim(8, 45)

# B: ionic strength, every point moved to 25 C (linear y-axis)
g = np.linspace(0.01, max(arr(ba, 'I')), 75)
b.plot(g, K0*10**(4*A*(f(g, B) - f(IREF, B)))*1e12, color=GREEN, lw=3.5, label=f'Debye–Hückel fit (B = {B:.1f})')
pt(b, arr(ba, 'I'), [r['KH']*toT(r) for r in ba], 'o', 'Bäcklin 1958 (A)', color=BLUE, mec='white', ms=10.0)
pt(b, arr(bu, 'I'), [r['KH']*toT(r) for r in bu], '^', 'Burton 1974 (A),\nmeasured (I = 0.012 M)', mfc='white', mec=ORANGE, mew=2.0, ms=10.5)
pt(b, [IREF]*len(bu), [r['KH']*toT(r)*toI(r) for r in bu], '^', f'Burton 1974,\nmoved to I = {IREF} M', color=ORANGE, mec='white', ms=10.5)
pt(b, [IREF], [K0], 'o', f'Debye–Hückel fit:\n{K0*1e12:.1f} pM at I = {IREF} M', mfc='none', mec=GREEN, mew=2.8, ms=16, zorder=5)
b.set_xlabel('Ionic strength (M)')
b.set_ylabel(r'$K_{\mathrm{eq}}$ (pM)')
b.set_title('Against ionic strength (moved to 25 °C)', loc='left', pad=10)
b.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
b.set_xlim(-0.03, 0.80)

ymax = max(max(eq_anch), max(K0*10**vh(43)*1e12, 42))
ylim_top = 50 if ymax > 45 else 45
for x, lab in ((a, 'A'), (b, 'B')):
    x.set_ylim(0, ylim_top)
    x.set_yticks(np.arange(0, ylim_top + 1, 10))
    x.legend(frameon=False, fontsize=13.5, loc='center left', bbox_to_anchor=(1.03, 0.50), labelspacing=0.75, handletextpad=0.6)
    x.text(-.11, 1.06, lab, transform=x.transAxes, fontsize=21, fontweight='bold', va='bottom')
fig.subplots_adjust(left=0.095, right=0.635, top=0.92, bottom=0.09, hspace=0.46)
fig.savefig(_P.FIGURES_DIR / 'fig1_keq.png', dpi=300, facecolor='white')
