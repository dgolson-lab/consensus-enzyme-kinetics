"""Effect of buffer on wild-type ADH1 constants, across every source -> buffer_effects.csv, direct_tests.csv, fig1_ionic_strength.png, fig2_direct_tests.png

Each constant is moved to pH 7.3 and 30 C with the consensus fit (../parameter_comparison/all_sources.csv) and divided by the
consensus value, so 1 = consensus. Ionic strength is calculated here when the paper does not state it.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, os, sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
pass
import fitlib as F
m = F.consensus(); KS = ['Ka', 'Kb', 'Kia', 'Kq', 'Kp', 'Kiq', 'V1', 'V2']
def con(k, pH=7.3, T=30): a, b = F.PARTS[k]; return 10**(m.pred(a, pH, T)[0] - (m.pred(b, pH, T)[0] if b else 0))
NAME = dict(Ka='Km NAD⁺', Kb='Km ethanol', Kia='Kia, NAD⁺', Kq='Km NADH', Kp='Km acetaldehyde', Kiq='Kiq, NADH', V1='V1', V2='V2')
phos = lambda c, pH: c*(1 + 2/(1 + 10**(6.8 - pH)))                               # ionic strength of sodium or potassium phosphate, M
P, PK, PP, GL = 'phosphate', 'phosphate + KCl', 'pyrophosphate + phosphate', 'pyrophosphate or phosphate, with glycine'
def buffer(ref, src, pH):
    """(type, ionic strength in M)"""
    if ref in ('ADH057', 'ADH066', 'ADH067', 'ADH190'): return PK, phos(.083, pH) + .04
    if ref in ('ADH351', 'ADH357', 'ADH375'): return PP, .1
    if ref == 'ADH010': return (GL if pH > 8.5 else P), .1
    if ref in ('ADH008', 'ADH026', 'ADH060', 'ADH379', 'ADH380'): return P, .1
    if ref in ('ADH007', 'ADH015'): return (GL if pH > 8.3 else P), .22
    if ref == 'ADH001': return GL, .30
    if ref == 'ADH022': return P, phos(.067, pH)
    if ref in ('ADH020', 'ADH043', 'ADH053'): return P, phos(.1, pH)
    if ref == 'ADH019' and pH < 8.5: return P, phos(.075, pH)
    if ref == 'ADH162': return P, phos(.010, pH)
    if ref == 'ADH097' and pH < 8.5: return P, phos(.1, pH)
D = {}
for r in csv.DictReader(open(_P.RESULTS_DIR / 'all_sources.csv', encoding='utf-8')):
    if not (r['pH'] and r['at_pH7p3_30C']) or not 6.0 <= float(r['pH']) <= 9.2 or r['ref_id'] == 'ADH018' or 'binding' in r['source']: continue     # zinc-deficient enzyme; direct binding
    b = buffer(r['ref_id'], r['source'], float(r['pH']))
    if b: D.setdefault((r['constant'], r['source'], b[0]), []).append((np.log(float(r['at_pH7p3_30C'])/con(r['constant'])), b[1], r['tier']))
P_ = [dict(k=k, src=s, b=b, y=np.median([a[0] for a in v]), I=np.median([a[1] for a in v]), tier=v[0][2], n=len(v)) for (k, s, b), v in D.items()]
BAD = ('Klinman 1975', 'Klinman 1972', 'Nygaard & Theorell 1955')                  # known outliers: shown, not used in the averages
rng = np.random.default_rng(0)
with open(_P.RESULTS_DIR / 'buffer_effects.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['constant'] + [f'{b}: sources / typical value relative to consensus' for b in (P, PP, PK, GL)] + ['sources in trend', 'change per 2.5-fold rise in ionic strength (0.1 to 0.25 M)', '95% range'])
    for k in KS:
        q = [p for p in P_ if p['k'] == k and p['src'] not in BAD and (k not in ('V1', 'V2') or (p['tier'] in 'AB' and p['src'] != 'Hayes & Velick 1954'))]
        row = [NAME[k]] + [(lambda v: f"{len(v)} / {np.exp(np.median(v)):.2f}" if v else '-')([p['y'] for p in q if p['b'] == b]) for b in (P, PP, PK, GL)]
        x = np.log([p['I'] for p in q]); y = np.array([p['y'] for p in q]); bs = []
        for _ in range(2000):
            i = rng.integers(0, len(x), len(x))
            if np.ptp(x[i]) > .3: bs.append(np.polyfit(x[i], y[i], 1)[0])
        s = np.polyfit(x, y, 1)[0]; e = lambda z: np.exp(z*np.log(2.5)); w.writerow(row + [len(q), f'{e(s):.2f}', f'{e(np.percentile(bs, 2.5)):.2f} - {e(np.percentile(bs, 97.5)):.2f}'])
print(open(_P.RESULTS_DIR / 'buffer_effects.csv', encoding='utf-8').read())

# ---------- same laboratory, same enzyme, two buffers ----------
C = list(csv.DictReader(open(_P.SUMMARY_DIR / 'constants.csv', encoding='utf-8'))); n_ = dict(ox=('V1', 'Ka', 'Kb', 'Kia'), red=('V2', 'Kq', 'Kp', 'Kiq'))
def at(study, k, pH=7.3):
    """log-interpolated between the two nearest pH values of one series"""
    d = 'ox' if k in n_['ox'] else 'red'; c = ('V', 'Kc', 'Ks', 'Kd')[n_[d].index(k)]
    q = sorted((float(r['pH']), np.log(float(r[c]))) for r in C if r['study'] == study and r['direction'] == d and r[c]); x, y = zip(*q); return np.exp(np.interp(pH, x, y))
GP = dict(V1=360, V2=1800, Ka=.160, Kb=21, Kp=.74, Kq=.094, Kia=.95, Kiq=.031)
ppi = {k: np.sqrt(at('Gould 1988', k)*at('Plapp 2023/24', k)) for k in KS}
mut = dict(V1=24, Ka=.32, Kb=31, Kia=.17, V2=1040, Kq=.042, Kp=22, Kiq=.007); lg = lambda a, b: np.exp(np.log(a) + .4*np.log(b/a))     # double mutant: PPi series read at pH 7.3
mp = dict(V1=lg(10, 21), Ka=lg(.1, .06), Kb=lg(36, 22), Kia=lg(.15, .2)); lr = lambda a, b: np.exp(np.log(a) + .5*np.log(b/a)); mp.update(V2=lr(650, 670), Kq=lr(.049, .037), Kp=lr(22, 19), Kiq=lr(.013, .009))
c99 = dict(carbonate=dict(V2=833, Kq=.833, Kp=2.17, Kiq=.269), glycine=dict(V2=909, Kq=.527, Kp=2.73, Kiq=.153), pyrophosphate=dict(V2=2000, Kq=2.2, Kp=5.0, Kiq=.252))
T = [('Wild type, pH 7.3: 83 mM phosphate + KCl / pyrophosphate + phosphate (Iowa)', {k: GP[k]/ppi[k] for k in KS}),
     ('H44R/H48Q mutant, pH 7.3: same two buffers (Iowa, Jacobi 2024)', {k: mut[k]/mp[k] for k in KS}),
     ('Wild type, pH 9.9: glycine / carbonate (Hull, Dickenson 1975, 1977)', dict(V1=513/588, Ka=.203/.371, Kb=5.13/4.71, Kia=2.44/2.0, **{k: c99['glycine'][k]/c99['carbonate'][k] for k in ('V2', 'Kq', 'Kp', 'Kiq')})),
     ('Wild type, pH 9.9: pyrophosphate / carbonate (Hull, Dickenson 1977)', {k: c99['pyrophosphate'][k]/c99['carbonate'][k] for k in ('V2', 'Kq', 'Kp', 'Kiq')})]
for t in T:
    d = t[1]
    if 'V1' in d: d['V1/Kb'] = d['V1']/d['Kb']
    d['V2/Kq'] = d['V2']/d['Kq']; d['V2/Kp'] = d['V2']/d['Kp']
cols = KS + ['V1/Kb', 'V2/Kq', 'V2/Kp']
with open(_P.RESULTS_DIR / 'direct_tests.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['comparison (ratio of the two buffers)'] + cols); [w.writerow([t] + [f'{d[c]:.2f}' if c in d else '' for c in cols]) for t, d in T]
print(open(_P.RESULTS_DIR / 'direct_tests.csv', encoding='utf-8').read())
print('each Iowa series against phosphate + KCl:', {k: (round(GP[k]/at('Gould 1988', k), 2), round(GP[k]/at('Plapp 2023/24', k), 2)) for k in KS})

# ---------- figure (FEBS Journal 2-col = 7.09 in: width 14.0 in -> >=20 pt = >=10 pt printed) ----------
G = '#555555'; plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 20.0, 'axes.titlesize': 19.0, 'axes.labelsize': 19.5, 'xtick.labelsize': 19.0, 'ytick.labelsize': 19.0, 'axes.edgecolor': '#bbbbbb', 'xtick.color': G, 'ytick.color': G, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#eeeeee', 'axes.axisbelow': True})
ST = {P: ('#257de0', 'o'), PP: ('#00b894', '^'), PK: ('#f47230', 's'), GL: ('#9b59b6', 'D')}
fig, axs = plt.subplots(2, 4, figsize=(14.0, 8.8))
for ax, k in zip(axs.flat, KS):
    ax.axhline(1, color='#999999', lw=1.2)
    for p in P_:
        if p['k'] != k: continue
        c, mk = ST[p['b']]; bad = p['src'] in BAD or (k in ('V1', 'V2') and (p['tier'] == 'C' or p['src'] == 'Hayes & Velick 1954')); ax.plot(p['I'], np.exp(p['y']), mk, color='white' if bad else c, mec=c if bad else 'white', mew=1.6 if bad else .9, ms=9.5)
    ax.set_yscale('log'); ax.set_ylim(.05, 6); ax.set_yticks([.1, .3, 1, 3]); ax.set_yticklabels(['0.1', '0.3', '1', '3']); ax.minorticks_off(); ax.set_xlim(0, .34); ax.set_xticks([0.0, 0.1, 0.2, 0.3]); ax.set_title(NAME[k], loc='left', pad=8); ax.set_xlabel('Ionic strength (M)')
for ax in axs[:, 0]: ax.set_ylabel('Value / consensus')
SH_B = {P: 'Phosphate', PP: 'PPi + phosphate', PK: 'Phosphate + KCl', GL: 'PPi/Pi + glycine'}
h = [plt.Line2D([], [], color=c, marker=mk, ls='none', ms=10, label=SH_B[b]) for b, (c, mk) in ST.items()] + [plt.Line2D([], [], color=G, marker='o', mfc='white', ls='none', ms=10, mew=1.6, label='Outlier / excluded rate')]
fig.suptitle('Normalized ADH1 constants vs. ionic strength and buffer (pH 7.3, 30 °C)', x=.01, ha='left', fontsize=22.0, fontweight='bold'); fig.legend(handles=h, loc='upper left', bbox_to_anchor=(.008, .945), ncol=3, frameon=False, fontsize=17.0); fig.tight_layout(rect=(0, 0, 1, .86)); fig.savefig(_P.FIGURES_DIR / 'figS4_buffer_ionic_strength.png', dpi=300, facecolor='white'); plt.close(fig)
