"""Step 1: how well does the consensus model predict every raw-rate dataset in ../refit_data?

Nothing here changes the consensus fit (../parameter_comparison). Every experiment gets one free enzyme
scale, as in ../gould_raw_data/compare_models.py, so only the shape of the rates is tested: the response to
substrates and products, and to pH. Error = typical fold difference left over (exp of RMS log residual).

Models
  Consensus                      ../parameter_comparison fit as published
  Consensus without Gould data   same fit with Gould 1988 and Gould & Plapp 1990 removed (Kip from Ganzhorn 1987).
                                 Gould's thesis constants were fitted to the same raw file, so only this version
                                 tests Gould's raw rates independently.
Diagnostic per experiment (both models): with the scale, two more free factors, f_varied and f_product,
multiply the concentration of the varied substrate and of the added product. f > 1 means the enzyme responds
as if that compound were more effective than the model says (model Km or Ki too high); f < 1 the reverse.

Outputs (this folder): errors_by_experiment.csv, residuals_by_point.csv, fig1_errors.png, fig2_gould_pH.png,
fig3_digitized_fits.png
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, os, sys
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
pass
import fitlib as F
DATA = str(_P.SOURCES_DIR)
K = ['V1', 'V2', 'Ka', 'Kb', 'Kp', 'Kq', 'Kiq', 'Kip', 'Kib', 'Kib2', 'Keq']
SP = ['ethanol_mM', 'acetaldehyde_mM', 'NADH_mM', 'NAD_mM']          # E, P, Q, A


def rate(c, E, P, Q, A):
    """Signed turnover (s-1), ethanol oxidation positive. Same rate law as ADH1_Sc_constants_only
    in models/ADH1_Sc.ant and ../gould_raw_data/compare_models.py."""
    V1, V2, Ka, Kb, Kp, Kq, Kiq, Kip, Kib, Kib2, Keq = (c[k] for k in K)
    Kia = V1*Kp*Kiq/(V2*Kb*Keq); r = V1/(V2*Keq)
    den = (Kia*Kb + Kb*A + Ka*E + A*E + r*(Kq*P + Kp*Q + P*Q) + r*Kq*A*P/Kia + Ka*E*Q/Kiq
           + A*E*P/Kip + r*E*P*Q/(Kib*(1 + E/Kib2)))
    return V1*(A*E - P*Q/Keq)/den


def constants_at(m, pH, T, Kip):
    c = {}
    for k in ('V1', 'V2', 'Ka', 'Kb', 'Kp', 'Kq', 'Kiq'):
        a, b = F.PARTS[k]
        c[k] = 10**(m.pred(a, pH, T)[0] - (m.pred(b, pH, T)[0] if b else 0))
    keq = F.KEQ25*10**(F.DH*(F.xT(T) - F.xT(25)))/10**-pH        # M -> apparent at this pH, as in the model
    return dict(c, Kip=Kip, Kib=70., Kib2=200., Keq=keq)


M_ALL = F.consensus()
M_NOG = F.consensus(obs=[o for o in F.constants() if 'Gould' not in o['study']])
MODELS = {'Consensus': (M_ALL, 1.5), 'Consensus without Gould data': (M_NOG, 1.1)}
HULL = {n: 10**m.b[-3] for n, (m, _) in MODELS.items()}       # Hull laboratory's rate scale (2 sites/tetramer)


# ------------------------------------------------------------------ data
def load():
    out = []
    g = pd.read_csv(str(_P.source_csv('Gould1988_rmg_raw_rates.csv')))
    g = g[(g.deleted_in_file != 'yes') & (g.in_thesis == 'yes')]
    g['family'] = g.experiment.str.extract(r'^(KAKIQ|KQKIA|KBKIP|KPKIB|KBKIQ|KBADH|KPADH|KAADH|KQADH|KP|PH|ETHSAT|WTV2H)', expand=False).fillna('other')
    g['abs'] = np.where(g.enzyme_nN.notna(), g.rate/g.rate_scale/6.22/60/(g.enzyme_nN*1e-6), np.nan)  # s-1 per site, 1 cm
    g['hull'] = False
    out.append(g.assign(group='Gould 1988 raw (rmg.std)'))
    for f, grp, hull, absunit in (('Dickinson1973_figs_digitized.csv', 'Dickinson & Monger 1973', True, True),
                                  ('Wratten1963_figs_digitized.csv', 'Wratten & Cleland 1963', False, False),
                                  ('Abuin2008_fig2_digitized.csv', 'Abuin 2008', False, False),
                                  ('Dickenson1978_figs_digitized.csv', 'Dickenson & Dickinson 1978', True, True)):
        d = pd.read_csv(str(_P.source_csv(f)))
        d = d[d.source_location.str.match(r'Fig\. (1|2|3|2a|7),')]          # rate figures only (not coefficient replots)
        if f.startswith('Dickenson1978'):
            d = d[d.source_location.str.startswith(('Fig. 2a', 'Fig. 7'))]
        d = d.copy()
        d['experiment'] = d.dataset.str.replace('_figs', '').str.replace('_fig2', '') + ' ' + d.source_location.str.split(',').str[0]
        d['family'] = grp; d['hull'] = hull
        d['abs'] = d.rate if absunit else np.nan
        d['T_C'] = pd.to_numeric(d.T_C, errors='coerce').fillna(25.0)      # Abuin: temperature n.s., 25 assumed
        out.append(d.assign(group=grp))
    d = pd.concat(out, ignore_index=True)
    for c in SP + ['rate', 'pH', 'T_C']:
        d[c] = pd.to_numeric(d[c], errors='coerce').fillna(0.0) if c in SP else pd.to_numeric(d[c], errors='coerce')
    d = d[d.rate > 0]
    d['inhibitor'] = d.inhibitor.where(d.inhibitor.notna() & (d.inhibitor.astype(str).str.strip() != ''), '')
    return d


NAME2COL = {'ethanol': 'ethanol_mM', 'acetaldehyde': 'acetaldehyde_mM', 'nadh': 'NADH_mM', 'nad': 'NAD_mM',
            'nad+': 'NAD_mM', 'dpn': 'NAD_mM', 'dpnh': 'NADH_mM'}


def col_of(name):
    return NAME2COL.get(str(name).strip().lower().split()[0]) if str(name).strip() else None


# ------------------------------------------------------------------ scoring
def score(e, c):
    X = e[SP].to_numpy(float).T
    p = np.abs(rate(c, *X))
    res = np.log(e.rate.to_numpy(float)) - np.log(p + 1e-300)
    off = np.median(res)
    return res - off, off, p


def diagnose(e, c):
    """Free scale + factors on the varied substrate and on the added product concentration."""
    vc, ic = col_of(e.varied.iloc[0]), col_of(e.inhibitor.iloc[0])
    has_i = ic is not None and e[ic].nunique() > 1
    X0 = e[SP].to_numpy(float).T
    y = np.log(e.rate.to_numpy(float))

    def f(x):
        X = X0.copy()
        if vc: X[SP.index(vc)] *= np.exp(x[1])
        if has_i: X[SP.index(ic)] *= np.exp(x[2])
        return y - x[0] - np.log(np.abs(rate(c, *X)) + 1e-300)
    x0 = np.array([np.median(y - np.log(np.abs(rate(c, *X0)) + 1e-300)), 0.0, 0.0])
    r = least_squares(f, x0, bounds=([-50, -5, -5], [50, 5, 5]))
    fv = np.exp(r.x[1]) if vc else np.nan
    fi = np.exp(r.x[2]) if has_i else np.nan
    return fv, fi, np.exp(np.sqrt(np.mean(r.fun**2)))


def repeat_scatter(e):
    g = e.groupby(SP).rate.apply(lambda s: np.log(s.to_numpy(float)))
    s = [v - v.mean() for v in g if len(v) > 1]
    n = sum(len(v) - 1 for v in s)
    return np.exp(np.sqrt(sum((v**2).sum() for v in s)/n)) if n else np.nan


def main():
    d = load()
    rows, pts = [], []
    for (grp, exp), e in d.groupby(['group', 'experiment'], sort=False):
        pH, T = float(e.pH.iloc[0]), float(e.T_C.iloc[0])
        row = dict(group=grp, experiment=exp, family=e.family.iloc[0], direction=e.direction.iloc[0],
                   varied=e.varied.iloc[0], product_added=e.inhibitor.iloc[0], pH=pH, T_C=T, rates=len(e),
                   outside_pH_range='yes' if not 6.0 <= pH <= 9.2 else '', repeat_scatter=repeat_scatter(e))
        for n, (m, kip) in MODELS.items():
            c = constants_at(m, pH, T, kip)
            res, off, p = score(e, c)
            row[f'{n}: error'] = np.exp(np.sqrt(np.mean(res**2)))
            fv, fi, err2 = diagnose(e, c)
            row[f'{n}: f_varied'] = fv; row[f'{n}: f_product'] = fi; row[f'{n}: error after factors'] = err2
            if e['abs'].notna().all():
                hull = HULL[n] if e.hull.iloc[0] else 1.0
                row[f'{n}: absolute measured/predicted'] = float(np.median(e['abs'].to_numpy(float)/(p*hull)))
            for i, (_, r) in enumerate(e.iterrows()):
                pts.append(dict(model=n, group=grp, experiment=exp, point_id=r.get('point_id', ''),
                                **{k: r[k] for k in SP}, pH=pH, rate=r.rate, predicted_scaled=p[i]*np.exp(off),
                                log_residual=res[i]))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(str(_P.RESULTS_DIR / 'prediction_errors_by_experiment.csv'), index=False, float_format='%.3f')
    pd.DataFrame(pts).to_csv(str(_P.RESULTS_DIR / 'prediction_residuals_by_point.csv'), index=False, float_format='%.5g')

    def gm(x):
        x = np.asarray(x, float); x = x[np.isfinite(x)]
        return np.exp(np.sqrt(np.mean(np.log(x)**2))) if len(x) else np.nan
    summ = []
    for grp, o in out.groupby('group', sort=False):
        for sub, oo in (('pH 6.0-9.2', o[o.outside_pH_range == '']), ('outside', o[o.outside_pH_range == 'yes'])):
            if not len(oo): continue
            summ.append(dict(group=grp, pH=sub, experiments=len(oo), rates=int(oo.rates.sum()),
                             repeat_scatter=gm(oo.repeat_scatter),
                             **{f'{n}: error': gm(oo[f'{n}: error']) for n in MODELS},
                             **{f'{n}: error after factors': gm(oo[f'{n}: error after factors']) for n in MODELS}))
    summ = pd.DataFrame(summ)
    summ.to_csv(_P.RESULTS_DIR / 'prediction_errors_summary.csv', index=False, float_format='%.3f')
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        print(summ.round(3).to_string(index=False))
    figures(d, out)


# ------------------------------------------------------------------ figures
def figures(d, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    G = '#666666'
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bbbbbb', 'xtick.color': G, 'ytick.color': G,
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                         'grid.color': '#eeeeee', 'axes.axisbelow': True})
    pc = lambda x: 100*(np.asarray(x, float) - 1)
    a, b = 'Consensus', 'Consensus without Gould data'

    # fig 1: error per experiment, digitized datasets + Gould summarised by family
    o = out.copy()
    o['label'] = np.where(o.group.str.startswith('Gould'), o.experiment + f'  pH ' + o.pH.map('{:g}'.format), o.experiment)
    o = o.sort_values(['group', 'pH', 'experiment'])
    fig, ax = plt.subplots(figsize=(9, max(6, 0.17*len(o))))
    y = np.arange(len(o))
    ax.barh(y, pc(o.repeat_scatter), color='#dddddd', height=0.6, label='scatter between repeats')
    ax.plot(pc(o[f'{a}: error']), y, 'o', color='#257de0', ms=4.5, label='consensus')
    ax.plot(pc(o[f'{b}: error']), y, 's', mfc='none', color='#f47230', ms=4.5, label='consensus without Gould data')
    ax.set_yticks(y); ax.set_yticklabels(o.label, fontsize=6.5); ax.invert_yaxis()
    for i, (grp, oo) in enumerate(o.groupby('group', sort=False)):
        pass
    ax.set_xlabel('Typical error in the predicted rate (%), one free enzyme scale per experiment')
    ax.set_xlim(0, min(150, np.nanmax(pc(o[[f'{a}: error', f'{b}: error']].to_numpy())) * 1.05))
    ax.legend(frameon=False, loc='lower right')
    ax.set_title('Predicting raw rates the consensus was not fitted to', loc='left', fontweight='bold')
    fig.tight_layout(); fig.savefig(str(_P.FIGURES_DIR / 'diag_prediction_errors.png'), dpi=150, facecolor='white'); plt.close(fig)

    # fig 2: Gould error and diagnostic factors against pH, by assay family
    g = out[out.group.str.startswith('Gould')]
    fams = [f for f in ['KAKIQ', 'KQKIA', 'KP', 'PH', 'KBKIP', 'KPKIB', 'KBKIQ', 'WTV2H'] if f in set(g.family)]
    desc = {'KAKIQ': 'NAD⁺ varied, NADH added', 'KQKIA': 'NADH varied, NAD⁺ added', 'KP': 'acetaldehyde varied',
            'PH': 'ethanol varied', 'KBKIP': 'ethanol varied, acetaldehyde added',
            'KPKIB': 'acetaldehyde varied, ethanol added', 'KBKIQ': 'ethanol varied, NADH added', 'WTV2H': 'NADD controls'}
    cols = plt.get_cmap('tab10').colors
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6))
    for i, fam in enumerate(fams):
        q = g[g.family == fam].sort_values('pH')
        kw = dict(color=cols[i % 10], label=f'{fam}: {desc.get(fam, "")}')
        axs[0].plot(q.pH, pc(q[f'{b}: error']), 'o-', ms=4, lw=1, **kw)
        axs[1].plot(q.pH, q[f'{b}: f_varied'], 'o-', ms=4, lw=1, **kw)
        if q[f'{b}: f_product'].notna().any():
            axs[2].plot(q.pH, q[f'{b}: f_product'], 'o-', ms=4, lw=1, **kw)
    for ax in axs:
        ax.axvspan(4, 6.0, color='#f4f4f4', zorder=0); ax.axvspan(9.2, 11, color='#f4f4f4', zorder=0)
        ax.set_xlim(5.3, 10.2); ax.set_xlabel('pH')
    axs[0].set_ylabel('Typical error (%)'); axs[0].set_ylim(0, None)
    for ax, t in ((axs[1], 'f_varied: factor on varied substrate'), (axs[2], 'f_product: factor on added product')):
        ax.set_yscale('log'); ax.axhline(1, color='#999999', lw=0.8); ax.set_ylabel(t)
        ax.set_ylim(0.1, 10)
    axs[0].set_title("Gould's raw rates vs consensus built without Gould data", loc='left', fontsize=10)
    axs[1].set_title('>1: model Km too high', loc='left', fontsize=9)
    axs[2].set_title('>1: model Ki too high', loc='left', fontsize=9)
    axs[0].legend(frameon=False, fontsize=7, loc='upper left')
    fig.text(0.01, 0.01, 'Grey bands: outside the pH range the consensus was fitted to (6.0-9.2).', fontsize=8, color=G)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(str(_P.FIGURES_DIR / 'diag_gould_pH.png'), dpi=150, facecolor='white'); plt.close(fig)

    # fig 3: digitized datasets, data vs consensus (scaled)
    dg = d[~d.group.str.startswith('Gould')]
    exps = list(dict.fromkeys(dg.experiment))
    nc = 3; nr = int(np.ceil(len(exps)/nc))
    fig, axs = plt.subplots(nr, nc, figsize=(14, 3.7*nr))
    m, kip = MODELS[a]
    for ax, ex in zip(axs.flat, exps):
        e = dg[dg.experiment == ex]
        c = constants_at(m, float(e.pH.iloc[0]), float(e.T_C.iloc[0]), kip)
        res, off, p = score(e, c)
        vc = col_of(e.varied.iloc[0])
        sc = e.series.astype(str) if 'series' in e else pd.Series([''] * len(e), index=e.index)
        for j, (s, q) in enumerate(e.groupby(sc, sort=False)):
            col = cols[j % 10]
            ax.plot(q[vc], q.rate, 'o', color=col, mec='white', ms=5.5, label=s[:28])
            x = np.geomspace(q[vc].min(), q[vc].max(), 60)
            Z = np.repeat(q[SP].to_numpy(float)[:1].T, 60, axis=1); Z[SP.index(vc)] = x
            ax.plot(x, np.abs(rate(c, *Z))*np.exp(off), '-', color=col, lw=1.3)
        ax.set_xscale('log'); ax.set_xlabel(vc.replace('_mM', ' (mM)'))
        ax.set_ylabel(e.rate_units.iloc[0].split('(')[0][:22])
        err = pc(np.exp(np.sqrt(np.mean(res**2))))
        ax.set_title(f'{ex}  (pH {e.pH.iloc[0]:g}): error {err:.0f}%', loc='left', fontsize=9)
        ax.legend(frameon=False, fontsize=6.5, loc='best')
    for ax in list(axs.flat)[len(exps):]:
        ax.axis('off')
    fig.suptitle('Digitized rates (dots) and the consensus (lines), one free enzyme scale per panel',
                 x=0.01, ha='left', fontweight='bold')
    fig.tight_layout(); fig.savefig(str(_P.FIGURES_DIR / 'diag_digitized_fits.png'), dpi=150, facecolor='white'); plt.close(fig)


if __name__ == '__main__':
    main()
