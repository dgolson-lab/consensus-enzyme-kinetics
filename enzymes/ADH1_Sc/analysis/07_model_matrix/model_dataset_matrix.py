"""Every yeast ADH1 kinetic model (rows) against every extracted literature dataset (columns).

Models
  ADH1_Sc                    final consensus model (core constants + refitted inhibition terms, M4)
  ADH1_Sc_constants_only     consensus fitted to published constants only (M0)
  Gould & Plapp 1990         Table I, reversible ordered Bi-Bi (pH 7.3, 30 C)
  Dickenson & Dickinson 1975a  Dalziel coefficients at pH 7.05, 25 C (no product-inhibition terms)
  Leskovac et al. 2002       Table 4 elementary rate constants (pH 7.0, 25 C), solved at steady state
  Teusink 2000 family        BIOMD0000000064; Pritchard 2002, Conant 2007, Bruck 2008 and van Eunen 2012 use the
                             same Km, Ki and Keq and differ only in Vmax, which the free scale removes
  Smallbone 2013             MODEL1303260014 / BIOMD0000000503 (Messiha 2013 Adh1p)
  Hynne 2001                 BIOMD0000000061, irreversible: predicts acetaldehyde reduction only
Parameters are never refitted. The only free quantity is a scale: one per experiment (rates), one per pH series
(Dalziel coefficient panels), one per table (constants with a turnover number in them). So rates test shape,
constants test Km, Ki and the V2/V1 ratio, and equilibria test Keq with nothing free.

Error = typical fold error, exp(RMS of the log residuals), reported as a percentage (fold - 1).

Datasets (../refit_data). Left out: Mueller-Hill 1964 time courses (need hydration kinetics no model has),
Dickenson 1978 Figs 2b and 3b (replots), isotope effects (Klinman 1975, Plapp 2024 Table 2) and D2O data.

Outputs (this folder): errors_long.csv, matrix_by_dataset.csv (datasets x models, fig1 order), matrix_by_paper.csv, fig1-4.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ADH = os.path.dirname(HERE)
pass
pass
import adhlib as L                                                     # noqa: E402
import compare_existing_models as X                                    # noqa: E402
F = L.F
DATA = L.DATA
SP = L.SP                                                              # E, P, Q, A

# ------------------------------------------------------------------ models
M = F.consensus()
INH_M4 = json.load(open(str(_P.RESULTS_DIR / 'inhibition_fit.json')))['consensus|M4']
INH_M4 = {k: (np.inf if v is None else v) for k, v in INH_M4.items()}
INH_M0 = dict(L.CONSENSUS_INH)

TEUSINK = dict(V1=810.0/60.0, Ka=0.17, Kb=17.0, Kia=0.92, Kp=1.11, Kq=0.11, Kiq=0.031, Kip=1.1, Kib=90.0, Keq=6.9e-5)
TEUSINK['V2'] = TEUSINK['V1']*TEUSINK['Kiq']*TEUSINK['Kp']/(TEUSINK['Kia']*TEUSINK['Kb']*TEUSINK['Keq'])
SMALLBONE = dict(V2=176.0, Ka=0.17, Kb=17.0, Kia=0.92, Kp=0.4622, Kq=0.11, Kiq=0.031, Kip=1.1, Kib=90.0, Keq=6.9e-5)
SMALLBONE['V1'] = SMALLBONE['V2']*SMALLBONE['Kia']*SMALLBONE['Kb']*SMALLBONE['Keq']/(SMALLBONE['Kiq']*SMALLBONE['Kp'])
GOULD = dict(V1=360.0, V2=1800.0, Ka=0.16, Kb=21.0, Kia=0.95, Kp=0.74, Kq=0.094, Kiq=0.031, Kip=1.5, Kib=120.0, Kib2=np.inf)
GOULD['Keq'] = GOULD['V1']*GOULD['Kp']*GOULD['Kiq']/(GOULD['V2']*GOULD['Kb']*GOULD['Kia'])
DICKENSON = dict(V1=417.0, V2=3850.0, Ka=0.108, Kb=26.0, Kia=0.27, Kp=0.84, Kq=0.084, Kiq=0.013, Kip=np.inf, Kib=np.inf, Kib2=np.inf)
DICKENSON['Keq'] = DICKENSON['V1']*DICKENSON['Kp']*DICKENSON['Kiq']/(DICKENSON['V2']*DICKENSON['Kb']*DICKENSON['Kia'])
HYNNE = dict(V1=0.0, V2=89.8023/60.0, Kp=0.71, Kq=0.10)

# Leskovac 2002 Table 4 (uM, s): E+A k1/k2; EA+B rapid equilibrium, Kd = k4/k3 = 158 000 uM (isomerisation lumped);
# EAB <-> EPQ k9/k10; EPQ -> EQ + P k5, reverse k6; EQ -> E + Q k7, reverse k8.
LESK = dict(k1=7.0, k2=2100.0, KdB=158000.0, k9=3980.0, k10=35040.0, k5=10900.0, k6=5.0, k7=388.0, k8=28.1)


def leskovac_rate(E, P, Q, A):
    """Steady-state turnover (s-1, ethanol oxidation positive) of the Table 4 scheme; concentrations in mM."""
    k = LESK
    E, P, Q, A = (np.atleast_1d(np.asarray(x, float))*1000.0 for x in (E, P, Q, A))     # mM -> uM
    n = np.broadcast(E, P, Q, A).shape[0]
    E, P, Q, A = (np.broadcast_to(x, (n,)) for x in (E, P, Q, A))
    k4 = 1e8; k3 = k4/k['KdB']                                                            # fast binding of ethanol
    # species: 0 E, 1 EA, 2 EAB, 3 EPQ, 4 EQ ; K[i, j] = rate constant i -> j
    K = np.zeros((n, 5, 5))
    K[:, 0, 1] = k['k1']*A; K[:, 1, 0] = k['k2']
    K[:, 1, 2] = k3*E;      K[:, 2, 1] = k4
    K[:, 2, 3] = k['k9'];   K[:, 3, 2] = k['k10']
    K[:, 3, 4] = k['k5'];   K[:, 4, 3] = k['k6']*P
    K[:, 4, 0] = k['k7'];   K[:, 0, 4] = k['k8']*Q
    Mx = np.transpose(K, (0, 2, 1)).copy()
    idx = np.arange(5)
    Mx[:, idx, idx] -= K.sum(2)
    Mx[:, -1, :] = 1.0                                                                    # sum of species = 1
    b = np.zeros((n, 5)); b[:, -1] = 1.0
    x = np.linalg.solve(Mx, b[..., None])[..., 0]
    return k['k7']*x[:, 4] - k['k8']*Q*x[:, 0]


def sc_fn(inh):
    return lambda pH, T: (lambda E, P, Q, A, c=L.constants(M, M.b, inh, pH, T): L.rate(c, E, P, Q, A))


def fixed(c, fn):
    return lambda pH, T: (lambda E, P, Q, A: fn(c, *(np.atleast_1d(np.asarray(v, float)) for v in (E, P, Q, A))))


def keqH_fixed(keq, pH):
    return lambda T: keq*10**-pH


def keqH_sc(T):
    return F.KEQ25*10**(F.DH*(F.xT(T) - F.xT(25)))


# name: (rate factory (pH, T) -> f(E, P, Q, A), Keq_H(T) in M or None, short label)
MODELS = {
    'ADH1_Sc (final)':                (sc_fn(INH_M4), keqH_sc),
    'ADH1_Sc_constants_only':         (sc_fn(INH_M0), keqH_sc),
    'Gould & Plapp 1990':             (fixed(GOULD, X.eval_ordered_bibi), keqH_fixed(GOULD['Keq'], 7.3)),
    'Dickenson & Dickinson 1975a':    (fixed(DICKENSON, X.eval_ordered_bibi), keqH_fixed(DICKENSON['Keq'], 7.05)),
    'Leskovac et al. 2002':           (lambda pH, T: leskovac_rate, keqH_fixed(7.25e-5, 7.0)),
    'Teusink 2000 family':            (fixed(TEUSINK, X.eval_teusink_family), keqH_fixed(TEUSINK['Keq'], 6.8)),
    'Smallbone 2013':                 (fixed(SMALLBONE, X.eval_smallbone), keqH_fixed(SMALLBONE['Keq'], 6.8)),
    'Hynne 2001':                     (fixed(HYNNE, X.eval_hynne), None),
}
OURS = ['ADH1_Sc (final)', 'ADH1_Sc_constants_only']

# ------------------------------------------------------------------ cross-validated versions of our two models
# For each paper: the consensus core is refitted without that paper's constants (Gould 1988 and Gould & Plapp 1990
# are dropped together: same raw data), and for ADH1_Sc the M4 inhibition terms are refitted, on that core, without
# that paper's digitized panels. The paper is then predicted. Keq stays fixed at the measured value (eQuilibrator,
# whose training data include Baecklin 1958), so Baecklin stays indirectly in-sample.
LOPO = {'ADH1_Sc (final)': 'ADH1_Sc, paper left out', 'ADH1_Sc_constants_only': 'ADH1_Sc_constants_only, paper left out'}
LOPO_CONST = {'Gould 1988 (thesis)': ('Gould 1988', 'Gould 1990'), 'Gould & Plapp 1990': ('Gould 1988', 'Gould 1990'),
              'Plapp et al. 2023': ('Plapp 2023/24',), 'Plapp 2024': ('Plapp 2023/24',),
              'Dickenson & Dickinson 1975a': ('Dickenson 1975',), 'Wratten & Cleland 1963': ('Wratten 1963',),
              'Hayes & Velick 1954': ('Hayes 1954',)}
LOPO_DIG = {'Dickinson & Monger 1973': 'Dickinson & Monger 1973', 'Wratten & Cleland 1963': 'Wratten & Cleland 1963',
            'Abuin et al. 2008': 'Abuin 2008', 'Dickenson & Dickinson 1978': 'Dickenson & Dickinson 1978'}
_LOPO_CACHE = {}


def lopo_factory(model, paper):
    """(rate factory, Keq_H) of `model` refitted without `paper`; cached in lopo_fits.json."""
    key = f'{model}|{paper}'
    if key in _LOPO_CACHE:
        return _LOPO_CACHE[key]
    drop = LOPO_CONST.get(paper, ())
    obs = [o for o in F.constants() if o['study'] not in drop]
    try:
        m = F.consensus(obs=obs) if drop else M
    except np.linalg.LinAlgError:          # Dickenson 1975 is the only temperature series: T terms not identifiable
        _LOPO_CACHE[key] = (None, None)
        return _LOPO_CACHE[key]
    inh = INH_M0
    if model == 'ADH1_Sc (final)':
        cache = str(_P.RESULTS_DIR / 'lopo_fits.json')
        store = json.load(open(cache)) if os.path.exists(cache) else {}
        if key not in store:
            pass
            import fit_inhibition as FI
            d = L.digitized()
            if paper in LOPO_DIG:
                d = d[d.paper != LOPO_DIG[paper]].reset_index(drop=True)
            if drop or paper in LOPO_DIG:
                inh_p, _ = FI.fit(m, m.b, d, FI.PARAMS['M4'])
            else:
                inh_p = INH_M4
            store[key] = {k: (None if not np.isfinite(v) else float(v)) for k, v in inh_p.items()}
            json.dump(store, open(cache, 'w'), indent=1)
            print('  refitted', key, flush=True)
        inh = {k: (np.inf if v is None else v) for k, v in store[key].items()}
    fac = lambda pH, T, m=m, inh=inh: (lambda E, P, Q, A, c=L.constants(m, m.b, inh, pH, T): L.rate(c, E, P, Q, A))
    _LOPO_CACHE[key] = (fac, keqH_sc)
    return _LOPO_CACHE[key]


# ------------------------------------------------------------------ apparent constants of any rate law
_OX = np.array([[0.05, 5.0], [0.05, 100.0], [1.5, 5.0], [1.5, 100.0]])        # (A NAD+, E ethanol), mM
_RED = np.array([[0.01, 0.1], [0.01, 5.0], [0.2, 0.1], [0.2, 5.0]])           # (Q NADH, P acetaldehyde), mM


def _dalziel(f, grid, ox):
    """e/v = phi0 + phi1/S1 + phi2/S2 + phi12/(S1 S2) from 4 initial rates (exact for ordered Bi-Bi)."""
    B = np.array([[1, 1/s1, 1/s2, 1/(s1*s2)] for s1, s2 in grid])
    z = np.zeros(4)
    v = np.abs(f(grid[:, 1], z, z, grid[:, 0]) if ox else f(z, grid[:, 1], grid[:, 0], z))
    if np.any(~np.isfinite(v)) or np.any(v <= 0):
        return None
    return np.linalg.solve(B, 1/v)


def apparent(f):
    """Apparent constants (mM, s-1) from a rate function. Ox: 1 = NAD+, 2 = ethanol; red: 1 = NADH, 2 = acetaldehyde."""
    out = {}
    po = _dalziel(f, _OX, True)
    if po is not None:
        out.update(phi0=po[0], phi1=po[1], phi2=po[2], phi12=po[3],
                   V1=1/po[0], Ka=po[1]/po[0], Kb=po[2]/po[0], Kia=po[3]/po[2],
                   **{'V1/Kb': 1/po[2], 'k1': 1/po[1], 'k2': po[3]/(po[1]*po[2])})
    pr = _dalziel(f, _RED, False)
    if pr is not None:
        out.update({"phi'0": pr[0], "phi'1": pr[1], "phi'2": pr[2], "phi'12": pr[3],
                    'V2': 1/pr[0], 'Kq': pr[1]/pr[0], 'Kp': pr[2]/pr[0], 'Kiq': pr[3]/pr[2],
                    'V2/Kp': 1/pr[2], 'k8': 1/pr[1]})
    return out


RATEPOW = {'V1': 1, 'V2': 1, 'V1/Kb': 1, 'V2/Kp': 1, 'k1': 1, 'k2': 1, 'k8': 1,
           'phi0': -1, 'phi1': -1, 'phi2': -1, 'phi12': -1, "phi'0": -1, "phi'1": -1, "phi'2": -1, "phi'12": -1}


# ------------------------------------------------------------------ datasets
GOULD_SETS = [
    ('Gould 1988 raw: pH 7.3 thesis figs', lambda e, pH: abs(pH - 7.3) < 0.01),
    ('Gould 1988 raw: NAD+ varied vs pH', lambda e, pH: e.startswith('KAKIQ') and abs(pH - 7.3) > 0.01),
    ('Gould 1988 raw: NADH varied vs pH', lambda e, pH: e.startswith('KQKIA') and abs(pH - 7.3) > 0.01),
    ('Gould 1988 raw: acetaldehyde varied vs pH', lambda e, pH: e.startswith('KP') and not e.startswith('KPKIB') and abs(pH - 7.3) > 0.01),
    ('Gould 1988 raw: pH 9 product inhibition', lambda e, pH: e.startswith(('KBKIP9', 'KPKIB9'))),
    ('Gould 1988 raw: NADH controls (WTV2H)', lambda e, pH: e.startswith('WTV2H')),
]
PAPER = {  # dataset prefix -> paper
    'Gould 1988': 'Gould 1988 (thesis)', 'Gould 1990': 'Gould & Plapp 1990', 'Dickinson 1973': 'Dickinson & Monger 1973',
    'Wratten 1963': 'Wratten & Cleland 1963', 'Abuin 2008': 'Abuin et al. 2008', 'Dickenson 1978': 'Dickenson & Dickinson 1978',
    'Dickenson 1975a': 'Dickenson & Dickinson 1975a', 'Plapp 2023': 'Plapp et al. 2023', 'Plapp 2024': 'Plapp 2024',
    'Backlin 1958': 'Bäcklin 1958', 'Hayes 1954': 'Hayes & Velick 1954'}


def rate_datasets():
    """{dataset: DataFrame} of rate rows and Dalziel-coefficient rows with columns SP, pH, T_C, y, kind, group."""
    out = {}
    g = L.gould_raw()
    g['T_C'] = pd.to_numeric(g.T_C, errors='coerce').fillna(30.0)
    g['pH'] = pd.to_numeric(g.pH, errors='coerce')
    for c in SP:
        g[c] = pd.to_numeric(g[c], errors='coerce').fillna(0.0)
    for name, sel in GOULD_SETS:
        m = np.array([sel(e, p) for e, p in zip(g.experiment, g.pH)])
        out[name] = g[m].reset_index(drop=True)
    assert sum(len(v) for v in out.values()) == len(g), 'Gould experiments not all assigned'
    d = L.digitized()
    lab = {'Dickinson1973': 'Dickinson 1973', 'Wratten1963': 'Wratten 1963', 'Abuin2008': 'Abuin 2008', 'Dickenson1978': 'Dickenson 1978'}
    for panel, dd in d.groupby('panel', sort=False):
        src, fig = panel.split(' ', 1)
        out[f'{lab[src]} {fig}'] = dd.reset_index(drop=True)
    return out


def constants_datasets():
    """{dataset: DataFrame(q, value_mM_s, pH, T_C)} with the model quantity name q."""
    out = {}
    uconv = {'uM': 1e-3, 'mM': 1.0, 's^-1': 1.0, 's-1': 1.0, 'mM^-1 s^-1': 1.0, 's': 1.0, 'uM.s': 1e-3, 'uM2.s': 1e-6}

    def add(name, df):
        df = df.copy()
        df['T_C'] = pd.to_numeric(df.T_C.astype(str).str.extract(r'([\d.]+)')[0], errors='coerce').fillna(30.0)
        df['y'] = df.value.astype(float)*df.units.map(uconv)
        assert df.y.notna().all(), (name, df.units.unique())
        out[name] = df[['q', 'y', 'pH', 'T_C']].reset_index(drop=True)

    g = pd.read_csv(str(_P.source_csv('Gould1990_fig1_digitized.csv')))
    add('Gould 1990 Fig. 1', g.assign(q=g.parameter))
    t = pd.read_csv(str(_P.source_csv('Gould1988_T10_T19_constants.csv')))
    t['q'] = t.symbol_in_paper
    add('Gould 1988 Table 10', t[t.source_location.str.startswith('Table 10')])
    add('Gould 1988 Table 19', t[t.source_location.str.startswith('Table 19')])
    for f, name in (('Plapp2023_S1_constants.csv', 'Plapp 2023 Table S1'), ('Plapp2024_S4S_constants.csv', 'Plapp 2024 Table 4S')):
        t = pd.read_csv(str(_P.source_csv(f)))
        add(name, t.assign(q=t.symbol_in_paper.str.replace('/Et', '', regex=False)))
    t = pd.read_csv(str(_P.source_csv('Dickenson1975a_T1-3_constants.csv')))
    t = t[(t.parameter == 'Dalziel_coefficient') & (t.derivation == 'fitted')]
    t['q'] = t.symbol_in_paper
    for tab in ('Table 1', 'Table 2', 'Table 3'):
        add(f'Dickenson 1975a {tab}', t[t.source_location.str.startswith(tab)])
    return out


def equilibrium_datasets():
    out = {}
    b = pd.read_csv(str(_P.source_csv('Backlin1958_equilibria.csv')))
    for tab, bb in b.groupby(b.source_location.str.split(',').str[0], sort=False):
        out[f'Backlin 1958 {tab}'] = bb[['Keq_reported_pM', 'T_C']].reset_index(drop=True)
    h = pd.read_csv(str(_P.source_csv('Hayes1954_equilibria.csv')))
    ok = ~h.notes.str.contains('NOT reproduced|shifted by enzyme binding')
    out['Hayes 1954 Table IV'] = h.loc[ok, ['Keq_reported_pM', 'T_C']].reset_index(drop=True)
    return out


# ------------------------------------------------------------------ in-sample flags: 2 fitted directly, 1 indirectly
def training(model, ds):
    if model in LOPO.values():
        return 1 if ds.startswith('Backlin 1958') else 0
    D = ('Dickinson 1973', 'Wratten 1963', 'Abuin 2008', 'Dickenson 1978')
    if model in OURS:
        if ds.startswith(('Gould 1988 Table', 'Plapp 20', 'Dickenson 1975a')):
            return 2
        if model == 'ADH1_Sc (final)' and ds.startswith(D):
            return 2
        if ds.startswith(('Gould 1990', 'Gould 1988 raw', 'Wratten 1963', 'Backlin 1958')):
            return 1                  # Gould's constants come from the raw file; Wratten's from these figures; Baecklin in eQuilibrator
    if model == 'Gould & Plapp 1990':
        if ds == 'Gould 1988 raw: pH 7.3 product inhibition':
            return 2
        if ds.startswith(('Gould 1990', 'Gould 1988 Table')):
            return 1
    if model == 'Dickenson & Dickinson 1975a' and ds in ('Dickenson 1975a Table 1', 'Dickenson 1975a Table 2'):
        return 2
    return 0


# ------------------------------------------------------------------ scoring
def score_rates(fac, d):
    if fac is None:
        return None, False
    """Log residuals (scale per group removed). Groups the model cannot predict (zero rate) are dropped."""
    res, dropped = [], 0
    for (grp, pH, T), rows in d.groupby(['group', 'pH', 'T_C'], sort=False):
        f = fac(pH, T)
        if rows.kind.iloc[0] == 'rate':
            X_ = rows[SP].to_numpy(float).T
            p = np.abs(f(*X_))
        else:
            j = {'phi0': 0, 'phi1': 1, 'phi2': 2, 'phi12': 3}[rows.kind.iloc[0]]
            p = np.array([_phis_red(f, e)[j] for e in rows.ethanol_mM.to_numpy(float)])
        y = rows.y.to_numpy(float)
        if not np.all(np.isfinite(p)) or np.any(p <= 1e-12*np.nanmax(np.abs(p) + 1e-300)) or np.nanmax(p) <= 0:
            dropped += 1; continue
        r = np.log(y) - np.log(p)
        res.append(pd.Series(r, index=rows.index).rename(grp))
    if not res:
        return None, True
    out = np.concatenate([s.to_numpy() - s.mean() for s in res])
    return out, dropped > 0


_PQ = L._PQ; _B = L._B


def _phis_red(f, E):
    """Dalziel coefficients of acetaldehyde reduction at ethanol E, any rate law (same grid as adhlib.phis)."""
    v = np.abs(f(np.full(4, E), _PQ[:, 0], _PQ[:, 1], np.zeros(4)))
    return np.linalg.solve(_B, 1/v)


def score_constants(fac, d):
    if fac is None:
        return None, False
    q, y, pw, pred = [], [], [], []
    partial = False
    for _, r in d.iterrows():
        a = apparent(fac(r.pH, r.T_C))
        if r.q not in a or not np.isfinite(a[r.q]) or a[r.q] <= 0:
            partial = True; continue
        y.append(np.log(r.y)); pred.append(np.log(a[r.q])); pw.append(RATEPOW.get(r.q, 0))
    if not y:
        return None, True
    y, pred, pw = map(np.array, (y, pred, pw))
    res = y - pred
    if np.any(pw != 0):                                       # one free log scale for turnover-containing quantities
        s = np.sum(pw*res)/np.sum(pw**2)
        res = res - pw*s
    return res, partial


def score_keq(keqH, d):
    if keqH is None:
        return None, True
    pred = np.array([keqH(T)*1e12 for T in d.T_C.astype(float)])
    return np.log(d.Keq_reported_pM.to_numpy(float)) - np.log(pred), False


def fold_pct(res):
    return 100*(np.exp(np.sqrt(np.mean(np.asarray(res)**2))) - 1)


def paper_of(ds):
    for k, v in PAPER.items():
        if ds.startswith(k):
            return v
    raise KeyError(ds)


def main():
    rds, cds, eds = rate_datasets(), constants_datasets(), equilibrium_datasets()
    kinds = {**{k: 'rates' for k in rds}, **{k: 'constants' for k in cds}, **{k: 'equilibrium' for k in eds}}
    for k, v in rds.items():
        if v.kind.iloc[0] != 'rate':
            kinds[k] = 'Dalziel coefficients'
    rows = []
    names = list(MODELS) + list(LOPO.values())
    inv = {v: k for k, v in LOPO.items()}

    def get(mname, ds):
        return MODELS[mname] if mname in MODELS else lopo_factory(inv[mname], paper_of(ds))
    for mname in names:
        print(mname, flush=True)
        for ds, d in rds.items():
            fac, _ = get(mname, ds)
            res, part = score_rates(fac, d); rows.append((mname, ds, res, part, len(d), d.group.nunique()))
        for ds, d in cds.items():
            fac, _ = get(mname, ds)
            res, part = score_constants(fac, d); rows.append((mname, ds, res, part, len(d), 1))
        for ds, d in eds.items():
            _, keqH = get(mname, ds)
            res, part = score_keq(keqH, d); rows.append((mname, ds, res, part, len(d), 0))
    long = pd.DataFrame([dict(model=m, dataset=ds, paper=paper_of(ds), data_type=kinds[ds], n_values=n, n_free_scales=ns,
                              n_scored=(0 if r is None else len(r)), error_pct=(np.nan if r is None else fold_pct(r)),
                              rms_log10=(np.nan if r is None else float(np.sqrt(np.mean(r**2))/np.log(10))),
                              partial=bool(p) and r is not None, in_sample=training(m, ds),
                              _res=r)
                         for m, ds, r, p, n, ns in rows])
    long.drop(columns='_res').to_csv(str(_P.RESULTS_DIR / 'matrix_errors_long.csv'), index=False, float_format='%.4g')

    # by paper: RMS over the paper's datasets, each dataset counted equally
    pp = []
    for (m, paper), g in long.groupby(['model', 'paper'], sort=False):
        ok = g[g.rms_log10.notna()]
        pp.append(dict(model=m, paper=paper, n_datasets=len(g), n_scored=len(ok),
                       error_pct=(100*(10**np.sqrt(np.mean(ok.rms_log10**2)) - 1) if len(ok) else np.nan),
                       partial=bool(len(ok) < len(g) or ok.partial.any()), in_sample=int(g.in_sample.max())))
    paper = pd.DataFrame(pp)
    paper.to_csv(_P.RESULTS_DIR / 'matrix_errors_by_paper_long.csv', index=False, float_format='%.4g')

    for tag, df, col in (('dataset', long, 'dataset'), ('paper', paper, 'paper')):
        mat = df.pivot(index='model', columns=col, values='error_pct').loc[list(MODELS) + list(LOPO.values())]
        mat.round(1).to_csv(_P.RESULTS_DIR / f'matrix_by_{tag}.csv')
    figures(long, paper, kinds)
    report(long, paper)


# ------------------------------------------------------------------ figures
SEQ = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']      # sequential blue, light -> dark


def order_and_cluster(mat):
    """Columns sorted by median log error across models (most accurate first) and a hierarchical clustering of the
    columns on their pattern across models (log error centred per column, correlation distance, average linkage).
    Models with missing cells (Hynne) are left out of the clustering."""
    from scipy.cluster.hierarchy import linkage, leaves_list
    lg = np.log10(1 + mat/100)
    sort_cols = lg.median(axis=0).sort_values().index.tolist()
    full = lg.dropna(axis=0, how='any')
    Z = linkage(full.T.to_numpy(), method='average', metric='correlation')
    clus_cols = [full.columns[i] for i in leaves_list(Z)]
    return sort_cols, clus_cols, Z, full


def heatmap(ax, mat, flags, partial, cols, rows, cmap, norm, fs=6.5):
    import matplotlib.colors as mc
    A = mat.loc[rows, cols].to_numpy(float)
    ax.imshow(np.ma.masked_invalid(A), cmap=cmap, norm=norm, aspect='auto', interpolation='nearest')
    na = np.isnan(A)
    ax.imshow(np.where(na, 1.0, np.nan), cmap=mc.ListedColormap(['#eeeeee']), aspect='auto', interpolation='nearest')
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            v = A[i, j]
            if np.isnan(v):
                ax.text(j, i, 'n/a', ha='center', va='center', fontsize=fs - 1, color='#888888'); continue
            dark = norm(v) > 0.55
            s = f'{v:.0f}' if v < 999.5 else f'{v/1000:.0f}k'
            s += ('†' if partial.loc[r, c] else '')
            ax.text(j, i, s, ha='center', va='center', fontsize=fs, color='white' if dark else '#222222')
            fl = flags.loc[r, c]
            if fl:
                ax.add_patch(__import__('matplotlib').patches.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                             ec='#d62728', lw=2.2 if fl == 2 else 1.4, ls='-' if fl == 2 else (0, (2, 1.5)), zorder=6))
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=8)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=60, ha='right', fontsize=7)
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
    ax.grid(which='minor', color='white', lw=1.5); ax.grid(which='major', visible=False)
    ax.tick_params(which='both', length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def figures(long, paper, kinds):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.colors as mc
    from scipy.cluster.hierarchy import dendrogram
    plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans'})
    cmap = mc.LinearSegmentedColormap.from_list('seqblue', SEQ)
    norm = mc.LogNorm(vmin=5, vmax=1000, clip=True)
    for tag, df, col, fn in (('dataset', long, 'dataset', 'fig1'), ('paper', paper, 'paper', 'fig3')):
        mat = df.pivot(index='model', columns=col, values='error_pct')
        flags = df.pivot(index='model', columns=col, values='in_sample').fillna(0).astype(int)
        part = df.pivot(index='model', columns=col, values='partial').fillna(False).astype(bool)
        sort_cols, clus_cols, Z, full = order_and_cluster(mat.drop(index=list(LOPO.values())))
        lg = np.log10(1 + mat/100)
        rows = [r for r in lg.apply(lambda r: np.sqrt(np.nanmean(r**2)), axis=1).sort_values().index if r not in LOPO.values()]
        rows = [x for r in rows for x in ([r, LOPO[r]] if r in LOPO else [r])]
        overall = (100*(10**lg.apply(lambda r: np.sqrt(np.nanmean(r**2)), axis=1) - 1)).round(0)
        rlab = {r: f'{r}  ({overall[r]:.0f}%)' for r in rows}
        w = max(14, 0.42*len(sort_cols) + 4.5)
        fnote = ('Cell: typical fold error of the model on that ' + tag + ', %. Parameters fixed; only enzyme/unit scales free. '
                 'Solid red box: model fitted to these data; dashed: fitted to constants derived from them. † partly predictable. '
                 'Row label: RMS over ' + tag + 's. "paper left out": refitted without that paper, then used to predict it.')
        if tag == 'dataset':                      # portrait tables (fig1, fig3)
            fig1_grouped(long)
        else:
            fig3_by_paper(long, paper)
        m2 = mat.rename(index=rlab); f2 = flags.rename(index=rlab); p2 = part.rename(index=rlab)
        # clustered
        fig = plt.figure(figsize=(w, 7.2 if tag == 'dataset' else 6.6))
        gs = fig.add_gridspec(2, 2, height_ratios=[1, 2.6], width_ratios=[40, 1], hspace=0.02, wspace=0.02)
        axd = fig.add_subplot(gs[0, 0]); axh = fig.add_subplot(gs[1, 0]); axc = fig.add_subplot(gs[1, 1])
        dendrogram(Z, ax=axd, labels=list(full.columns), color_threshold=0.7*max(Z[:, 2]), above_threshold_color='#999999', no_labels=True)
        axd.set_xlim(0, 10*len(clus_cols)); axd.axis('off')
        axd.set_title(f'Clustering of {tag}s by which models fit them\n(correlation distance of log error across models, '
                      'average linkage; Hynne and cross-validated rows left out)', loc='left', fontsize=10, fontweight='bold')
        heatmap(axh, m2, f2, p2, clus_cols, [rlab[r] for r in rows], cmap, norm)
        axh.set_xlim(-.5, len(clus_cols) - .5)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=axc)
        cb.set_label('error (%)'); cb.set_ticks([5, 10, 20, 50, 100, 200, 500, 1000]); cb.set_ticklabels(['5', '10', '20', '50', '100', '200', '500', '≥1000'])
        fig.text(0.01, 0.005, __import__('textwrap').fill(fnote, 170), fontsize=7, color='#555555')
        fig.subplots_adjust(left=0.17 if tag == 'dataset' else 0.24, right=0.95, top=0.92, bottom=0.36 if tag == 'dataset' else 0.3)
        fig.savefig(_P.FIGURES_DIR / f'{"diag_fig2" if tag == "dataset" else "diag_fig4"}_matrix_by_{tag}_clustered.png', dpi=200, facecolor='white')
        plt.close(fig)
        pd.DataFrame({'sorted_order': pd.Series(sort_cols), 'clustered_order': pd.Series(clus_cols)}).to_csv(
            _P.RESULTS_DIR / f'matrix_column_order_by_{tag}.csv', index=False)


# ------------------------------------------------------------------ fig1: datasets (rows) x models (columns), grouped
YEAR = {'Hayes & Velick 1954': 1954, 'Bäcklin 1958': 1958, 'Wratten & Cleland 1963': 1963, 'Dickinson & Monger 1973': 1973,
        'Dickenson & Dickinson 1975a': 1975, 'Dickenson & Dickinson 1978': 1978, 'Gould 1988 (thesis)': 1988,
        'Gould & Plapp 1990': 1990, 'Abuin et al. 2008': 2008, 'Plapp et al. 2023': 2023, 'Plapp 2024': 2024}
ROMAN = {'I': 1, 'II': 2, 'III': 3, 'IV': 4, 'V': 5, 'VI': 6, 'VII': 7, 'VIII': 8, 'IX': 9, 'X': 10}


def item_key(ds):
    """Within a paper: figures 1..n, then tables 1..n, then sets without a figure number (Gould's raw file)."""
    import re
    m = re.search(r'(Fig\.|Table) (\w+?)([a-z]?)$', ds)
    if not m:
        return (2, [s for s, _ in GOULD_SETS].index(ds) if ds in [s for s, _ in GOULD_SETS] else 99, '')
    num = int(m.group(2)) if m.group(2).isdigit() else ROMAN.get(m.group(2) + m.group(3).upper(), ROMAN.get(m.group(2), 99))
    return (0 if m.group(1) == 'Fig.' else 1, num, m.group(3) if m.group(2).isdigit() else '')


def short_label(ds):
    """Dataset name without its paper prefix (the paper is the group header)."""
    for k in PAPER:
        if ds.startswith(k):
            lab = ds[len(k):].strip()
            return 'Raw data, ' + lab[len('raw:'):].strip() if lab.startswith('raw:') else lab
    return ds


def model_columns(long):
    """Our models, each followed by its cross-validated column, then published models by RMS error over datasets."""
    mat = long.pivot(index='dataset', columns='model', values='error_pct')
    rms = np.log10(1 + mat/100).apply(lambda c: np.sqrt(np.nanmean(c**2)))
    pub = [m for m in rms.sort_values().index if m not in OURS and m not in LOPO.values()]
    return [x for m in OURS for x in (m, LOPO[m])] + pub


def table_figure(rows, mat, flags, part, numcols, cols, title, subtitle, note, fname):
    """Portrait table: rows (datasets or papers) x model columns, with numeric columns (e.g. n) left of the cells.
    rows: ('group', label) bold header | ('data', key, label) cell row | ('blank',) spacer |
          ('rms', label, values{model: %}, numbers[...]) bold summary row."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.colors as mc
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import NullLocator
    import textwrap
    plt.rcParams.update({'font.size': 10.5, 'font.family': 'DejaVu Sans'})
    cmap = mc.LinearSegmentedColormap.from_list('seqblue', SEQ)
    norm = mc.LogNorm(vmin=5, vmax=1000, clip=True)
    head = {'ADH1_Sc (final)': 'ADH1_Sc (final)', 'ADH1_Sc, paper left out': '  paper left out',
            'ADH1_Sc_constants_only': 'ADH1_Sc_constants_only', 'ADH1_Sc_constants_only, paper left out': '  paper left out'}
    nr, nc, nn = len(rows), len(cols), len(numcols)
    labw, cw, rh, nw = 3.85, 0.56, 0.245, 0.52          # inches: scaled for ~1.5x larger legible labels
    W = labw + nn*nw + nc*cw + 0.40
    top_in = 2.45
    bot_in = 1.40 if note else 0.92
    H = top_in + nr*rh + bot_in
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([(labw + nn*nw)/W, bot_in/H, nc*cw/W, nr*rh/H])
    axn = fig.add_axes([labw/W, bot_in/H, nn*nw/W, nr*rh/H])
    for a in (ax, axn):
        a.set_ylim(nr - .5, -.5); a.axis('off')
    ax.set_xlim(-.5, nc - .5); axn.set_xlim(0, nn)

    def label(i, txt, indent, bold):
        ax.annotate(txt, xy=(0, i), xycoords=('figure fraction', 'data'), xytext=(indent, 0), textcoords='offset points',
                    ha='left', va='center', fontsize=10.5 if bold else 10.0, fontweight='bold' if bold else 'normal', color='#222222')

    def rule(y, lw):
        ax.plot([-.5, nc - .5], [y, y], color='#444444', lw=lw, clip_on=False)
        axn.plot([0, nn], [y, y], color='#444444', lw=lw, clip_on=False)

    grouped = any(r[0] == 'group' for r in rows)
    for i, r in enumerate(rows):
        kind = r[0]
        if kind == 'blank':
            continue
        if kind == 'group':
            rule(i + .5, 0.8); label(i, r[1], 5, True); continue
        if kind == 'data':
            key = r[1]
            label(i, r[2], 15 if grouped else 5, False)
            for k, (_, nv) in enumerate(numcols):
                axn.text(k + 0.85, i, f'{int(nv[key]):d}', ha='right', va='center', fontsize=10.0, color='#222222')
            vals = mat.loc[key, cols]
        else:
            rule(i - .5, 1.0); label(i, r[1], 5, True)
            for k, v in enumerate(r[3]):
                axn.text(k + 0.85, i, f'{int(v):d}', ha='right', va='center', fontsize=10.0, fontweight='bold')
            vals = r[2]
        for j, c in enumerate(cols):
            v = vals[c]
            if np.isnan(v):
                ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, fc='#eeeeee', ec='white', lw=1.4))
                ax.text(j, i, 'n/a', ha='center', va='center', fontsize=8.5, color='#888888'); continue
            ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, fc=cmap(norm(v)), ec='white', lw=1.4))
            s = f'{v:.0f}' if v < 999.5 else f'{v/1000:.0f}k'
            if (kind == 'data' and part.loc[key, c]) or (kind == 'rms' and c == 'Hynne 2001'):
                s += '†'
            ax.text(j, i, s, ha='center', va='center', fontsize=9.6, color='white' if norm(v) > 0.55 else '#222222',
                    fontweight='bold' if kind == 'rms' else 'normal')
            if kind == 'data' and flags.loc[key, c]:
                fl = flags.loc[key, c]
                ax.add_patch(Rectangle((j - .45, i - .45), .9, .9, fill=False, ec='#d62728', lw=1.8 if fl == 2 else 1.3,
                                       ls='-' if fl == 2 else (0, (2, 1.2)), zorder=6))
    for j, c in enumerate(cols):
        ax.text(j, -0.9, head.get(c, c), rotation=58, ha='left', va='bottom', fontsize=10.5, rotation_mode='anchor',
                fontstyle='italic' if c in LOPO.values() else 'normal')
    for k, (h, _) in enumerate(numcols):
        axn.text(k + 0.85, -0.9, h, ha='right', va='bottom', fontsize=10.5, fontweight='bold')
    fig.text(0.008, 1 - 0.14/H, title, fontsize=14.0, fontweight='bold', va='top')
    fig.text(0.008, 1 - 0.42/H, subtitle, fontsize=10.5, color='#444444', va='top')
    cb_y = (0.78 if note else 0.44) / H
    cax = fig.add_axes([0.18/W, cb_y, 3.1/W, 0.12/H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
    cb.set_ticks([10, 30, 100, 300, 1000]); cb.set_ticklabels(['10', '30', '100', '300', '≥1000'])
    cb.ax.xaxis.set_minor_locator(NullLocator())
    cb.ax.tick_params(labelsize=9.0, length=3); cb.outline.set_visible(False)
    cb.set_label('error (%)', fontsize=9.8, labelpad=2)
    lx = (0.18 + 3.1 + 0.55)/W                           # legend for the in-sample outlines, beside the colour bar
    for k, (lw, ls, txt) in enumerate(((1.8, '-', 'model fitted to these data'),
                                       (1.3, (0, (2, 1.2)), 'model fitted to constants derived from these data'))):
        y0 = ((0.95 if note else 0.60) - 0.28*k)/H
        lax = fig.add_axes([lx, y0 - 0.095/H, 0.38/W, 0.19/H]); lax.set_xlim(0, 1); lax.set_ylim(0, 1); lax.axis('off')
        lax.add_patch(Rectangle((0.03, 0.05), 0.94, 0.9, fc='#cce3fd', ec='#d62728', lw=lw, ls=ls))
        fig.text(lx + 0.45/W, y0, txt, fontsize=9.5, va='center', color='#222222')
    if note:
        fig.text(0.008, 0.08/H, textwrap.fill(note, int(W*16)), fontsize=8.5, color='#555555', va='bottom')
    fig.savefig(_P.FIGURES_DIR / (fname + '.png'), dpi=300, facecolor='white')
    fig.savefig(_P.FIGURES_DIR / (fname + '.pdf'), facecolor='white')
    plt.close(fig)


NOTE_COMMON = ('Parameters fixed; only enzyme/unit scales free. "paper left out": consensus refitted without that paper, then '
               'used to predict it (n/a: Dickenson 1975a, the only temperature series, cannot be left out). † partly '
               'predictable (Hynne 2001 is irreversible).')


def fig1_grouped(long):
    mat = long.pivot(index='dataset', columns='model', values='error_pct')
    flags = long.pivot(index='dataset', columns='model', values='in_sample').fillna(0).astype(int)
    part = long.pivot(index='dataset', columns='model', values='partial').fillna(False).astype(bool)
    nval = long.drop_duplicates('dataset').set_index('dataset').n_values
    paper = {ds: paper_of(ds) for ds in mat.index}
    papers = sorted(set(paper.values()), key=lambda p: (YEAR[p], p))          # old to new
    order = {p: sorted([d for d in mat.index if paper[d] == p], key=item_key) for p in papers}
    cols = model_columns(long)
    rms = 100*(10**np.log10(1 + mat/100).apply(lambda c: np.sqrt(np.nanmean(c**2))) - 1)
    rows = []
    for g in papers:
        rows.append(('group', g))
        rows += [('data', d, short_label(d)) for d in order[g]]
    rows += [('blank',), ('rms', 'RMS over datasets', rms, [nval.sum()])]
    table_figure(rows, mat, flags, part, [('n', nval)], cols,
                 'Yeast ADH1 kinetic models against every extracted literature dataset',
                 'Typical fold error, %. Datasets grouped by paper (oldest first), then in figure and table order.',
                 '',
                 'fig1_matrix_by_dataset')
    ds_rows = [d for g in papers for d in order[g]]
    out = pd.DataFrame([dict(paper=paper[d], year=YEAR[paper[d]], dataset=d, data_type=long.loc[long.dataset == d, 'data_type'].iloc[0],
                             n=int(nval[d]), **mat.loc[d, cols].round(1).to_dict()) for d in ds_rows])
    out.to_csv(str(_P.RESULTS_DIR / 'matrix_by_dataset.csv'), index=False)


def fig3_by_paper(long, paper):
    mat = paper.pivot(index='paper', columns='model', values='error_pct')
    flags = paper.pivot(index='paper', columns='model', values='in_sample').fillna(0).astype(int)
    part = paper.pivot(index='paper', columns='model', values='partial').fillna(False).astype(bool)
    one = long.drop_duplicates('dataset')
    npts = one.groupby('paper').n_values.sum()
    nsets = one.groupby('paper').dataset.count()
    papers = sorted(mat.index, key=lambda p: (YEAR[p], p))
    cols = model_columns(long)
    rms = 100*(10**np.log10(1 + mat/100).apply(lambda c: np.sqrt(np.nanmean(c**2))) - 1)
    rows = [('data', p, p) for p in papers] + [('blank',), ('rms', 'RMS over papers', rms, [nsets.sum(), npts.sum()])]
    table_figure(rows, mat, flags, part, [('sets', nsets), ('n', npts)], cols,
                 'Yeast ADH1 kinetic models against every extracted literature paper',
                 'Typical fold error, %: RMS over the paper\'s datasets, each counted equally. Papers oldest first.',
                 'sets: datasets (figures or tables; Gould\'s raw file split into 7 assay sets). n: data points. '
                 'Outline: strongest in-sample flag of any dataset from the paper. ' + NOTE_COMMON,
                 'fig3_matrix_by_paper')
    out = pd.DataFrame([dict(paper=p, year=YEAR[p], datasets=int(nsets[p]), n=int(npts[p]), **mat.loc[p, cols].round(1).to_dict())
                        for p in papers])
    out.to_csv(str(_P.RESULTS_DIR / 'matrix_by_paper.csv'), index=False)


def report(long, paper):
    with pd.option_context('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 200):
        print(long.pivot(index='dataset', columns='model', values='error_pct').round(0).to_string())
        print()
        print(paper.pivot(index='paper', columns='model', values='error_pct').round(0).to_string())


if __name__ == '__main__':
    main()
