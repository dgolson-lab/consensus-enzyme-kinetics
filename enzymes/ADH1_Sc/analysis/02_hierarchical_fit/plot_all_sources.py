"""Every wild-type ethanol/acetaldehyde constant from every source -> all_sources.csv, fig5 (by source), fig6 (against pH).

constants.csv holds the sources used in the fit. EXTRA adds the rest. Units: s-1 and mM, 25-30 C unless given.
'sites' = active sites per tetramer the paper assumed; rates are put on the basis of the consensus fit (Hull: 2 sites = 1.79).
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullLocator, FuncFormatter
from fitlib import *

m = consensus(); PER = 2*10**m.b[-3]         # tetramer turnover / PER = consensus basis
CON = {'V1': ('V1', None), 'Ka': ('V1', 'V1/Ka'), 'Kb': ('V1', 'V1/Kb'), 'Kia': ('Kia', None), 'V2': ('V2', None), 'Kq': ('V2', 'V2/Kq'), 'Kp': ('V2', 'V2/Kp'), 'Kiq': ('Kiq', None)}
def pred(k, pH, T): a, b = CON[k]; return m.pred(a, pH, T)[0] - (m.pred(b, pH, T)[0] if b else 0)
NAME = {'V1': '$V_1$\n(s⁻¹)', 'V2': '$V_2$\n(s⁻¹)', 'Ka': '$K_a$ (NAD⁺)\n(mM)', 'Kb': '$K_b$ (EtOH)\n(mM)', 'Kq': '$K_q$ (NADH)\n(mM)', 'Kp': '$K_p$ (AcH)\n(mM)', 'Kia': '$K_{ia}$ (NAD⁺)\n(mM)', 'Kiq': '$K_{iq}$ (NADH)\n(mM)'}
NAME_S3 = {'V1': 'V₁ (s⁻¹)', 'V2': 'V₂ (s⁻¹)', 'Ka': 'Km NAD⁺ (mM)', 'Kb': 'Km ethanol (mM)', 'Kq': 'Km NADH (mM)', 'Kp': 'Km acetaldehyde (mM)', 'Kia': 'Kia, NAD⁺ (mM)', 'Kiq': 'Kiq, NADH (mM)'}
tier = {r['ref_id']: r['tier'] for r in csv.DictReader(open(_P.SCREENING_DIR / 'paper_quality.csv', encoding='utf-8'))}

E = []   # (ref, label, pH, T, sites or None, constants, note)
def e(ref, lab, pH, T, sites, note='', **k): E.append((ref, lab, pH, T, sites, k, note))
e('ADH001', 'Hayes & Velick 1954', 7.9, 26, 4, V1=6700/60, Ka=.17, Kb=18, Kiq=.023)
e('ADH008', 'Dickinson & Monger 1973', 7.05, 25, 2, V1=1/.0022, Ka=.109, Kb=21.7, Kia=.325, V2=1/.00026, Kq=.096, Kp=.93, Kiq=.0125)
for pH, V1, Ka, Kb, Kia, V2, Kq, Kp, Kiq in ((7.15,61,.057,18,.233,491,.038,.55,.010),(6.0,38,.160,100,.160,380,.024,.30,.0043)): e('ADH380', 'Nygaard & Theorell 1955', pH, 23, 1, V1=V1, Ka=Ka, Kb=Kb, Kia=Kia, V2=V2, Kq=Kq, Kp=Kp, Kiq=Kiq)
e('ADH007', 'Klinman 1972', 8.5, 25, 4, V2=88, Kq=.16, Kp=.19, Kiq=.125, note='20% glycerol')
for pH, V2, Kq, Kp, Kiq in ((7.2,420,.18,.36,.063),(8.1,200,.070,.29,.014),(8.5,150,.11,.39,.039),(9.1,150,.21,.74,.081),(9.5,90,.31,1.0,.13)): e('ADH015', 'Klinman 1975', pH, 25, 4, V2=V2, Kq=Kq, Kp=Kp, Kiq=Kiq)
e('ADH018', 'Dickenson 1976 (zinc-deficient)', 7.05, 25, None, V1=385, Ka=.077, Kb=100, Kia=.215, V2=500, Kq=.015, Kp=.70, Kiq=.0064, note='different enzyme form')
for pH, Ka, Kb, Kia in ((8.0,.126,11,.341),(9.1,.248,8.2,.764),(10.2,.197,4.4,1.09)): e('ADH019', 'Dove & Tsai 1976', pH, 25, None, Ka=Ka, Kb=Kb, Kia=Kia)
e('ADH019', 'Dove & Tsai 1976', 8.0, 25, None, Kp=.63, Kq=.093, Kiq=.038)
for T, k in ((16,.012),(24,.022),(30,.033),(41,.066)): e('ADH020', 'Karlović 1976 (binding)', 7.0, T, None, Kiq=k)
for T, k in ((15,.25),(23,.23),(25,.30),(29,.335),(33,.36),(37,.37),(40,.39)): e('ADH020', 'Karlović 1976 (binding)', 7.0, T, None, Kia=k)
e('ADH021', 'Klinman 1976 (binding)', 8.5, 25, None, Kia=.25, note='from aromatic alcohols')
e('ADH022', 'Schöpp & Aurich 1976', 7.0, 25, 2.7, V1=1/.0024, Ka=.083, Kb=17.9, Kia=.326, note='with albumin')
for pH, k in ((5.8,.0065),(7.05,.015),(8.7,.12)): e('ADH026', 'Dickenson 1977 (binding)', pH, 25, None, Kiq=k)
e('ADH379', 'Dickinson 1974 (binding)', 7.0, 25, None, Kiq=.0115)
for pH, Ka, Kb in ((6.5,.269,23),(7,.284,22.3),(7.5,.234,19.4),(8,.255,19.1),(8.5,.207,17.3),(9,.220,25.2),(9.5,.194,25.2)): e('ADH043', 'Mazid & Laidler 1982', pH, 25.5, None, Ka=Ka, Kb=Kb)
e('ADH050', 'Yamazaki 1984', 8.5, 30, None, Ka=.29)
e('ADH053', 'Murali & Creaser 1986', 8.5, 25, None, Kb=13)
e('ADH060', 'Hasinoff 1987', 6.9, 25, None, Kq=.065)
e('ADH062', 'Suarez 1987', None, None, None, Ka=.19, note='pH and temperature not stated')
e('ADH066', 'Creaser 1990', 7.3, 25, 4, V1=90, Ka=.357, Kb=14.8, Kia=.249)
for pH, k in ((6.16,.281),(7,.300),(8,.294),(8.91,.309),(9.5,.265),(10,.205)): e('ADH097', 'Leskovac 1998 (binding)', pH, 25, None, Kia=k)
e('ADH136', 'Park 2005', 6.85, 25, None, Kb=12, Ka=1.0)
e('ADH162', 'Abuin 2008', 8.1, None, 4, V1=90, Ka=.243, Kb=13, Kia=.75, note='temperature not stated; 25 C assumed')
e('ADH242', 'Laadan 2014 (crude lysate)', 6.7, 30, None, Kp=.22)
for r in csv.DictReader(open(_P.SUMMARY_DIR / 'constants.csv', encoding='utf-8')):
    if r['flag'] == 'Km and Ki only': continue                # listed above, with their rates
    n = ('V1', 'Ka', 'Kb', 'Kia') if r['direction'] == 'ox' else ('V2', 'Kq', 'Kp', 'Kiq'); k = {a: float(r[c]) for a, c in zip(n, ('V', 'Kc', 'Ks', 'Kd')) if r[c]}
    lab = {'Pal 2009': 'Pal 2009 (S. carlsbergensis)', 'Wratten 1963': 'Wratten & Cleland 1963', 'Gould 1988': 'Gould 1988 (thesis)'}.get(r['study'], r['study'])
    e(r['ref_id'], lab, float(r['pH']), float(r['T_C']), 2 if r['lab'] == 'Hull' else None, **k)

rows = []
for ref, lab, pH, T, sites, ks, note in E:
    for k, v in ks.items():
        b = v*sites/PER if sites and k in ('V1', 'V2') else v; can = pH is not None and 5.9 <= pH <= 9.25
        a = b*10**(pred(k, 7.3, 30) - pred(k, pH, T if T else 25)) if can else ''
        rows.append(dict(source=lab, ref_id=ref, tier=tier[ref], constant=k, published=v, common_basis=b, pH=pH if pH is not None else '', T_C=T if T else '', at_pH7p3_30C=a, note=note))
with open(_P.RESULTS_DIR / 'all_sources.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows({k: (f'{v:.4g}' if isinstance(v, float) else v) for k, v in r.items()} for r in rows)

COL = {'A': '#257de0', 'B': '#00b894', 'C': '#8a8a8a'}; MK = {'A': 'o', 'B': 's', 'C': '^'}; KL = '#f47230'
SHADE = {'A': '#e6f0fc', 'B': '#e3f7f1', 'C': '#efefef'}
TXT = {'A': 'Tier A: constants & rates', 'B': 'Tier B: selected Km/Ki', 'C': 'Tier C: not used'}
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 20.0, 'axes.edgecolor': '#bbbbbb', 'text.color': '#191919', 'xtick.color': '#444444', 'ytick.color': '#191919', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.axisbelow': True})
rng = {}
for r, k in zip(csv.DictReader(open(_P.RESULTS_DIR / 'parameter_ranges.csv', encoding='utf-8')), CON): rng[k] = (float(r['low']), float(r['high']), float(r['fitted']))

def set_clean_log_ticks(axis, lo, hi, max_ticks=6, rotate_x=False, min_sep=0.0):
    decades = np.arange(np.floor(np.log10(lo)) - 1, np.ceil(np.log10(hi)) + 2)
    for subs in ((1.0,), (1.0, 3.0), (1.0, 2.0, 5.0)):
        vals = sorted([m * 10.0**d for d in decades for m in subs if lo * 1.03 <= m * 10.0**d <= hi * 0.97])
        if min_sep > 0:
            thinned = []
            for v in vals:
                if not thinned or np.log10(v / thinned[-1]) >= min_sep:
                    thinned.append(v)
            vals = thinned
        if 2 <= len(vals) <= max_ticks:
            break
    else:
        if len(vals) > max_ticks:
            idx = np.linspace(0, len(vals) - 1, max_ticks).round().astype(int)
            vals = [vals[i] for i in idx]
    if vals:
        axis.set_ticks(vals)
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f'{v/1000:g}k' if v >= 1000 else f'{v:g}'))
    if rotate_x:
        for lbl in axis.get_ticklabels():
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

def style(r): k = r['source'] == 'Klinman 1975'; return dict(color=KL if k else COL[r['tier']], marker='D' if k else MK[r['tier']])
def legend(fig, y, ncol=4, fs=19.5):
    h = [plt.Line2D([], [], ls='', ms=11, mec='white', color=COL[t], marker=MK[t], label=TXT[t]) for t in 'ABC'] + [plt.Line2D([], [], ls='', ms=11, mec='white', color=KL, marker='D', label='Klinman 1975 (C, outlier)')]
    return fig.legend(handles=h + EXTRA_H, loc='upper left', bbox_to_anchor=(.01, y), ncol=ncol, frameon=False, fontsize=fs, columnspacing=1.1, labelspacing=0.35)

# ---- fig 7: one row per source, with Tier A/B/C shading behind paper labels ----
src = {}
for r in rows:
    if r['at_pH7p3_30C'] != '' or r['source'] == 'Suarez 1987': src.setdefault(r['source'], r)
order = sorted(src, key=lambda s: (src[s]['tier'], int(''.join(c for c in s if c.isdigit())[:4]), s)); y = {s: -i - 'ABC'.index(src[s]['tier'])*.9 for i, s in enumerate(order)}
EXTRA_H = [plt.Line2D([], [], color='#191919', lw=2.4, label='Consensus fit'), plt.Rectangle((0, 0), 1, 1, color='#191919', alpha=.12, lw=0, label='95% range'), plt.Line2D([], [], ls='', marker='^', mfc='white', mec='#8a8a8a', ms=11, mew=1.8, label='Conditions not fully stated')]
fig, axs = plt.subplots(1, 8, figsize=(21.0, .58*len(order) + 2.8), sharey=True)
for ax, k in zip(axs, NAME):
    lo, hi, mid = rng[k]; ax.axvspan(lo, hi, color='#191919', alpha=.10, lw=0); ax.axvline(mid, color='#191919', lw=2.2)
    by_src = {}
    for r in rows:
        if r['constant'] != k or r['source'] not in y: continue
        v = r['at_pH7p3_30C']
        if v == '':
            if r['source'] != 'Suarez 1987': continue
            v = r['published']
        by_src.setdefault(r['source'], []).append((r, v))
    for s_name, items in by_src.items():
        vs = [v for _, v in items]
        dy = _jitter_offsets(vs, amp=0.25)
        for (r, v), off in zip(items, dy):
            st = style(r); hollow = r['T_C'] == ''
            ax.plot(v, y[s_name] + off, st['marker'], ms=8.2, mfc='white' if hollow else st['color'], mec=st['color'] if hollow else 'white', mew=1.8 if hollow else 0.75, alpha=0.92, zorder=3)
    ax.set_xscale('log'); a, b = ax.get_xlim(); c, s = np.sqrt(a*b), max(b/a, 18)**.5; lo_x, hi_x = c/s, c*s; ax.set_xlim(lo_x, hi_x)
    set_clean_log_ticks(ax.xaxis, lo_x, hi_x, max_ticks=3, rotate_x=True, min_sep=0.45)
    ax.set_title(NAME[k], fontsize=21.0, pad=10); ax.tick_params(axis='y', length=0, labelsize=21.0); ax.tick_params(axis='x', labelsize=19.5)
    for s_ in order: ax.axhline(y[s_], color='#ededed', lw=.9, zorder=0)
axs[0].set_yticks([y[s] for s in order], order); axs[0].set_ylim(min(y.values()) - .8, .8)
# Light blue / green / grey shading behind left-column paper labels to indicate Tier A / B / C
for lbl, s_ in zip(axs[0].get_yticklabels(), order):
    lbl.set_bbox(dict(facecolor=SHADE[src[s_]['tier']], edgecolor='none', boxstyle='round,pad=0.22'))
fig.suptitle('Yeast ADH1 constants normalized to pH 7.3 and 30 °C', x=.01, y=0.992, ha='left', fontsize=25.0, fontweight='bold'); legend(fig, 1 - .48/fig.get_figheight(), ncol=4, fs=19.5)
fig.tight_layout(rect=(0.0, 0.0, 0.99, 1 - 1.25/fig.get_figheight()), w_pad=1.0); fig.savefig(_P.FIGURES_DIR / 'fig7_all_sources.png', dpi=300, facecolor='white'); plt.close(fig)

# ---- fig S3: as published, against pH, 20-31 C (2-col: width 14.2 in -> 20 pt = 10 pt printed) ----
EXTRA_H = []
fig, axs = plt.subplots(2, 4, figsize=(14.2, 8.6))
for ax, k in zip(axs.flat, ('V1', 'Ka', 'Kb', 'Kia', 'V2', 'Kq', 'Kp', 'Kiq')):
    vals_y = []
    for t in 'CBA':
        for r in rows:
            if r['constant'] == k and r['tier'] == t and r['pH'] != '' and (r['T_C'] == '' or 20 <= r['T_C'] <= 31):
                st = style(r); ax.plot(r['pH'], r['published'], st['marker'], color=st['color'], ms=8.5, mec='white', mew=.9, zorder=4 if st['color'] == KL else 'CBA'.index(t) + 1)
                vals_y.append(r['published'])
    ax.set_yscale('log')
    if vals_y:
        lo_y, hi_y = min(vals_y) * 0.6, max(vals_y) * 1.7
        ax.set_ylim(lo_y, hi_y)
        set_clean_log_ticks(ax.yaxis, lo_y, hi_y, max_ticks=6)
    ax.set_xticks([5, 6, 7, 8, 9, 10])
    ax.set_xlim(4.6, 10.5)
    ax.grid(color='#ededed', lw=.9)
    ax.set_title(NAME_S3[k], fontsize=18.5, loc='left', pad=8)
    ax.set_xlabel('pH', fontsize=19.5)
    ax.tick_params(labelsize=18.5)
fig.suptitle('Published yeast ADH1 constants against pH (20–31 °C)', x=.01, ha='left', fontsize=22.0, fontweight='bold'); legend(fig, .945, ncol=4, fs=17.5)
fig.tight_layout(rect=(0, 0, 1, .90)); fig.savefig(_P.FIGURES_DIR / 'figS3_all_sources_vs_pH.png', dpi=300, facecolor='white'); plt.close(fig)

print(len(rows), 'values;', len({r['ref_id'] for r in rows}), 'sources;', len(order), 'rows plotted')
print('no wild-type ethanol/acetaldehyde constants of their own:', ', '.join(sorted(set(tier) - {r['ref_id'] for r in rows})))
fl = {}
for r in rows:
    if r['at_pH7p3_30C'] != '': fl.setdefault((r['constant'], r['source']), []).append(np.log10(r['at_pH7p3_30C']/rng[r['constant']][2]))
for k in CON:
    o = [(s, 10**np.median(v)) for (q, s), v in fl.items() if q == k]; ins = [s for s, f in o if rng[k][0]/rng[k][2] <= f <= rng[k][1]/rng[k][2]]
    print(f'{k}: {len(ins)} of {len(o)} sources in range; outside:', '; '.join(f'{s} {f:.2f}x' for s, f in sorted(o, key=lambda z: z[1]) if s not in ins))
print('median across sources (one value each; binding-only and C-tier left out) against the consensus fit:')
t = {r['source']: r['tier'] for r in rows}
for k in CON:
    v = [f for s, f in ((s, 10**np.median(x)) for (q, s), x in fl.items() if q == k) if t[s] in 'AB' and 'binding' not in s]
    print(f'{k}: median {np.median(v)*rng[k][2]:.3g}, fit {rng[k][2]:.3g}, n={len(v)}')
