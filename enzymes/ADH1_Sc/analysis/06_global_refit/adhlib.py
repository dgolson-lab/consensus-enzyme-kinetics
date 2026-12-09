"""Shared code for refitting the yeast ADH1 consensus model to digitized literature rates.

Rate law: the consensus rate law (ADH1_Sc_constants_only in models/ADH1_Sc.ant, ../gould_raw_data/compare_models.py), with
two optional extensions used in the refits:
  Kib(pH)  ethanol inhibition constant, log10 Kib = kb0 + kb1 (pH - 7.3)   (consensus: 70 mM, no pH dependence)
  Ksi      inhibition of ethanol oxidation by high ethanol, term A*E*E/Ksi in the denominator
           (an uncompetitive, dead-end E-NADH-ethanol type term; consensus: none, Ksi = inf)
  Keb      ethanol binding to free enzyme (dead-end E-ethanol, competing with NAD+ and NADH): the free-enzyme
           terms Kia*Kb, Ka*E and r*Kq*P are multiplied by (1 + E/Keb) (consensus: none, Keb = inf)
Neither changes the numerator, so the Haldane relation and Keq are untouched.

Data
  digitized panels (../refit_data): rates (Dickinson & Monger 1973 Figs 1, 3; Wratten & Cleland 1963 Figs 1-3;
  Abuin 2008 Fig. 2; Dickenson & Dickinson 1978 Figs 2a, 7) and Dalziel coefficients against ethanol
  (Dickenson 1978 Figs 3a, 4, 5, 6: phi0', phi1', phi2', phi12' of acetaldehyde reduction at 4 pH values).
  Figs 2b and 3b of Dickenson 1978 are replots of 2a and 3a and are not used.
  Gould's raw rates (../refit_data/Gould1988_rmg_raw_rates.csv) are a test set only: never fitted.
Every series gets a free scale (enzyme amount, units), so only shapes are fitted.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ADH = os.path.dirname(HERE)
pass
import fitlib as F                                     # noqa: E402
DATA = str(_P.SOURCES_DIR)
SP = ['ethanol_mM', 'acetaldehyde_mM', 'NADH_mM', 'NAD_mM']        # E, P, Q, A
CORE = ('V1', 'V2', 'Ka', 'Kb', 'Kp', 'Kq', 'Kiq')
CONSENSUS_INH = dict(kb0=np.log10(70.), kb1=0.0, Kib2=200., Kip=1.5, Ksi=np.inf, Keb=np.inf)


# ------------------------------------------------------------------ model
def core_at(m, b, pH, T):
    """Core constants (mM, s-1) from spline coefficients b of fitlib.Model m."""
    c = {}
    for k in CORE:
        qa, qb = F.PARTS[k]
        va = m.row(qa, pH, T, False)@b + m.rhs(qa, pH)
        vb = (m.row(qb, pH, T, False)@b + m.rhs(qb, pH)) if qb else 0.0
        c[k] = 10**(va - vb)
    c['Keq'] = F.KEQ25*10**(F.DH*(F.xT(T) - F.xT(25)))/10**-pH      # fixed: measured Keq and enthalpy
    return c


def constants(m, b, inh, pH, T):
    c = core_at(m, b, pH, T)
    c.update(Kib=10**(inh['kb0'] + inh['kb1']*(pH - 7.3)), Kib2=inh['Kib2'], Kip=inh['Kip'], Ksi=inh['Ksi'], Keb=inh['Keb'])
    return c


def rate(c, E, P, Q, A):
    """Signed turnover (s-1), ethanol oxidation positive."""
    V1, V2, Ka, Kb, Kp, Kq, Kiq, Keq = (c[k] for k in ('V1', 'V2', 'Ka', 'Kb', 'Kp', 'Kq', 'Kiq', 'Keq'))
    Kia = V1*Kp*Kiq/(V2*Kb*Keq); r = V1/(V2*Keq)
    fe = 1 + E/c.get('Keb', np.inf)                  # free enzyme partly tied up as dead-end E-ethanol
    den = ((Kia*Kb + Ka*E + r*Kq*P)*fe + Kb*A + A*E + r*(Kp*Q + P*Q) + r*Kq*A*P/Kia + Ka*E*Q/Kiq
           + A*E*P/c['Kip'] + r*E*P*Q/(c['Kib']*(1 + E/c['Kib2'])) + A*E*E/c['Ksi'])
    return V1*(A*E - P*Q/Keq)/den


_PQ = np.array([[0.05, 0.02], [0.05, 0.5], [5.0, 0.02], [5.0, 0.5]])       # (P, Q) grid, mM
_B = np.array([[1, 1/q, 1/p, 1/(p*q)] for p, q in _PQ])


def phis(c, E):
    """Dalziel coefficients of acetaldehyde reduction at ethanol E (no NAD+): e/v = phi0 + phi1/Q + phi2/P + phi12/(PQ).
    Exact for this rate law (denominator linear in 1, P, Q, PQ at fixed E). Units: s, mM s, mM2 s."""
    E = np.atleast_1d(np.asarray(E, float))
    out = np.empty((len(E), 4))
    for i, e in enumerate(E):
        f = np.array([1/abs(rate(c, e, p, q, 0.0)) for p, q in _PQ])
        out[i] = np.linalg.solve(_B, f)
    return out


def predict(c, rows):
    """Predicted positive quantity for each data row (rate or phi coefficient)."""
    kind = rows['kind'].iloc[0]
    if kind == 'rate':
        X = rows[SP].to_numpy(float).T
        return np.abs(rate(c, *X))
    j = {'phi0': 0, 'phi1': 1, 'phi2': 2, 'phi12': 3}[kind]
    return phis(c, rows['ethanol_mM'].to_numpy(float))[:, j]


# ------------------------------------------------------------------ data
def digitized():
    """All digitized panels usable for fitting, one row per point.
    Columns: paper, panel, group (scale group), kind, E, P, Q, A (as SP), pH, T_C, y, point_id, series."""
    out = []
    spec = (('Dickinson1973_figs_digitized.csv', 'Dickinson & Monger 1973'),
            ('Wratten1963_figs_digitized.csv', 'Wratten & Cleland 1963'),
            ('Abuin2008_fig2_digitized.csv', 'Abuin 2008'),
            ('Dickenson1978_figs_digitized.csv', 'Dickenson & Dickinson 1978'))
    for f, paper in spec:
        d = pd.read_csv(str(_P.source_csv(f)))
        d['fig'] = d.source_location.str.split(',').str[0]
        d['paper'] = paper
        d['T_C'] = pd.to_numeric(d.T_C, errors='coerce').fillna(25.0)          # Abuin: n.s., 25 assumed
        d['pH'] = pd.to_numeric(d.pH, errors='coerce')
        if f.startswith('Dickenson1978'):
            rates = d[d.fig.isin(['Fig. 2a', 'Fig. 7'])].copy(); rates['kind'] = 'rate'
            rates['group'] = rates.fig
            coef = d[d.fig.isin(['Fig. 3a', 'Fig. 4', 'Fig. 5', 'Fig. 6'])].copy()
            coef['kind'] = coef.fig.map({'Fig. 3a': 'phi0', 'Fig. 4': 'phi1', 'Fig. 5': 'phi2', 'Fig. 6': 'phi12'})
            coef['group'] = coef.fig + ' pH ' + coef.pH.map('{:g}'.format)
            coef['rate'] = coef.plot_y                                        # the plotted coefficient itself
            for c in ('acetaldehyde_mM', 'NADH_mM'):
                coef[c] = np.nan
            d = pd.concat([rates, coef])
        else:
            d = d[d.rate.notna()].copy(); d['kind'] = 'rate'; d['group'] = d.fig
        d['panel'] = d.dataset.str.replace('_figs', '').str.replace('_fig2', '') + ' ' + d.fig
        d['group'] = d.panel.str.split(' ').str[0] + ' ' + d.group
        out.append(d)
    d = pd.concat(out, ignore_index=True)
    for c in SP:
        d[c] = pd.to_numeric(d[c], errors='coerce')
    d.loc[d.kind == 'rate', SP] = d.loc[d.kind == 'rate', SP].fillna(0.0)
    d['y'] = pd.to_numeric(d.rate, errors='coerce')
    d = d[d.y > 0]
    keep = ['paper', 'panel', 'group', 'kind', *SP, 'pH', 'T_C', 'y', 'point_id', 'series', 'varied', 'inhibitor',
            'source_location', 'dataset']
    return d[keep].reset_index(drop=True)


def gould_raw():
    """Gould's raw rates matched to thesis figures/tables (test set; never fitted). *DELETE points dropped."""
    g = pd.read_csv(str(_P.source_csv('Gould1988_rmg_raw_rates.csv')))
    g = g[(g.deleted_in_file != 'yes') & (g.in_thesis == 'yes') & (g.rate > 0)].copy()
    g['paper'] = 'Gould 1988 raw'; g['panel'] = g.experiment; g['group'] = g.experiment; g['kind'] = 'rate'
    g['y'] = g.rate
    g['abs'] = np.where(g.enzyme_nN.notna(), g.rate/g.rate_scale/6.22/60/(g.enzyme_nN*1e-6), np.nan)
    return g.reset_index(drop=True)


# ------------------------------------------------------------------ scoring
def log_resid(c_of, d):
    """Log residuals with each scale group's mean removed. c_of(pH, T) -> constants dict."""
    res = np.empty(len(d))
    for (g, pH, T), idx in d.groupby(['group', 'pH', 'T_C'], sort=False).groups.items():
        rows = d.loc[idx]
        res[d.index.get_indexer(idx)] = np.log(rows.y.to_numpy(float)) - np.log(predict(c_of(pH, T), rows) + 1e-300)
    out = pd.Series(res, index=d.index)
    return out - out.groupby(d.group).transform('mean')


def fold(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.exp(np.sqrt(np.mean(x**2)))) if len(x) else np.nan


def summarize(res, d, by='panel'):
    """Typical fold error per `by` unit, and the units' RMS (each unit equal)."""
    per = res.groupby(d[by]).apply(fold)
    return per, float(np.exp(np.sqrt(np.mean(np.log(per.to_numpy())**2))))
