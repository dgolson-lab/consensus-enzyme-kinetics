"""Step 3: joint fit of the published constants and the digitized rates.

One objective with two kinds of data:
  constants  ../parameter_comparison/constants.csv, exactly as in the consensus fit (fitlib): pH spline +
             temperature term per quantity, Hull scale, an offset per paper and quantity shrunk towards zero
             (tau), within-paper scatter sig (both taken from the consensus fit), Huber loss.
  rates      the digitized panels (adhlib.digitized), each series with a free scale (profiled out), log
             residuals with scatter SIG_RATE, each panel worth N_EFF independent points (the points of one
             experiment share errors, so they are not independent).
Keq and the reaction enthalpy are fixed at the measured values (Kia follows from the Haldane relation).
Inhibition terms as in step 2, variant M4: Kib(pH), Kib2, Kip, Keb.
Gould's raw rates are never fitted: they are the test.

Outputs: joint_scores.csv, joint_constants_pH.csv (constants at pH 6-9.2, 25 and 30 C for each model),
joint_fit.json (parameters, for the figures)
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import json, os, sys
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import adhlib as L
import fit_inhibition as S2

F = L.F
SIG_RATE = 0.08                 # ln units, scatter of one rate around the model within an experiment
INH = ['kb0', 'kb1', 'Kib2', 'Kip', 'Keb']


def design(m, obs):
    rows = [m.row(F.PARTS[o['k']][0], o['pH'], o['T'], o['hull'])
            - (m.row(F.PARTS[o['k']][1], o['pH'], o['T'], o['hull']) if F.PARTS[o['k']][1] else 0) for o in obs]
    X = np.array(rows); y = np.array([o['y'] - m.rhs(o['k'], o['pH']) for o in obs])
    g = sorted({(o['study'], o['k']) for o in obs})
    Z = np.array([[float((o['study'], o['k']) == x) for x in g] for o in obs])
    return X, y, Z


class Joint:
    def __init__(self, obs, d, n_eff=5.0, m0=None):
        self.m = F.Model(); self.obs = obs; self.d = d.reset_index(drop=True)
        m0 = m0 or F.consensus(obs=obs)
        self.tau, self.sig = m0.tau, m0.sig
        self.X, self.y, self.Z = design(self.m, obs)
        self.nb = self.X.shape[1]; self.nu = self.Z.shape[1]
        self.bfix = np.array([np.log10(F.KEQ25) - F.DH*F.xT(25), F.DH])      # log10 Keq(30 C), enthalpy
        n = self.d.groupby('panel').panel.transform('size').to_numpy(float)
        self.w = np.sqrt(np.minimum(1.0, n_eff/n))/SIG_RATE if len(self.d) else np.array([])
        self.x0 = np.concatenate([m0.b[:-2], np.zeros(self.nu), [S2.START[k] for k in INH]])
        self.inh0 = np.array([S2.START[k] for k in INH]); self.inh_sd = np.array([S2.PRIOR_SD[k] for k in INH])

    def unpack(self, x):
        b = np.concatenate([x[:self.nb - 2], self.bfix])
        u = x[self.nb - 2:self.nb - 2 + self.nu]
        inh = S2.inh_from(x[-len(INH):], INH)
        return b, u, inh

    def resid(self, x):
        b, u, inh = self.unpack(x)
        rc = (self.y - self.X@b - self.Z@u)/self.sig
        ru = u/self.tau
        parts = [rc, ru, (x[-len(INH):] - self.inh0)/self.inh_sd*0.05]
        if len(self.d):
            rr = L.log_resid(lambda pH, T: L.constants(self.m, b, inh, pH, T), self.d).to_numpy()
            parts.append(rr*self.w)
        return np.concatenate(parts)

    def fit(self):
        r = least_squares(self.resid, self.x0, loss='huber', f_scale=2.0, x_scale='jac', max_nfev=400)
        self.x = r.x; self.b, self.u, self.inh = self.unpack(r.x)
        return self


def score(m, b, inh, d, by):
    res = L.log_resid(lambda pH, T: L.constants(m, b, inh, pH, T), d)
    return L.summarize(res, d, by)


def const_table(models):
    rows = []
    for name, (m, b, inh) in models.items():
        for T in (25.0, 30.0):
            for pH in (6.0, 7.0, 7.3, 8.0, 9.0):
                c = L.constants(m, b, inh, pH, T)
                c['Kia'] = c['V1']*c['Kp']*c['Kiq']/(c['V2']*c['Kb']*c['Keq'])
                rows.append(dict(model=name, T_C=T, pH=pH, **{k: c[k] for k in
                            ('V1', 'V2', 'Ka', 'Kb', 'Kp', 'Kq', 'Kia', 'Kiq', 'Kib', 'Kib2', 'Kip', 'Keb')}))
    return pd.DataFrame(rows)


def constants_rms(m, b, obs, u=None):
    X, y, Z = design(m, obs)
    e = y - X@b - (Z@u if u is not None else 0)
    return float(np.sqrt(np.median(e**2)))


def main(loo=True):
    d = L.digitized(); g = L.gould_raw()
    sets = {'with Gould constants': F.constants(),
            'without Gould constants': [o for o in F.constants() if 'Gould' not in o['study']]}
    srows, models, store = [], {}, {}
    inh_fit = json.load(open(str(_P.RESULTS_DIR / 'inhibition_fit.json')))
    for sname, obs in sets.items():
        m0 = F.consensus(obs=obs)
        core = 'consensus' if sname.startswith('with ') else 'consensus without Gould'
        cand = {'consensus (M0)': (m0, m0.b, dict(L.CONSENSUS_INH)),
                'step 2 (M4)': (m0, m0.b, {k: (np.inf if v is None else v) for k, v in inh_fit[f'{core}|M4'].items()})}
        for n_eff in (2.0, 5.0, 20.0):
            J = Joint(obs, d, n_eff=n_eff, m0=m0).fit()
            cand[f'step 3 joint (N_EFF {n_eff:g})'] = (J.m, J.b, J.inh)
            store[f'{sname}|N_EFF {n_eff:g}'] = dict(b=J.b.tolist(), inh={k: float(v) for k, v in J.inh.items()},
                                                      tau=J.tau, sig=J.sig)
            print(sname, n_eff, 'done', flush=True)
        for name, (m, b, inh) in cand.items():
            per, tot = score(m, b, inh, d, 'panel')
            _, gt = score(m, b, inh, g, 'experiment')
            gin = g[g.pH.between(6.0, 9.2)]
            _, gti = score(m, b, inh, gin, 'experiment')
            row = dict(constants=sname, model=name, digitized_fit=tot, gould_test_all=gt, gould_test_pH6_9_2=gti,
                       constants_median_abs_resid_log10=constants_rms(m, b, obs),
                       **{f'fit {k}': v for k, v in per.items()})
            srows.append(row); models[f'{sname} | {name}'] = (m, b, inh)
            print(f'{sname:24s} {name:28s} digitized {tot:.3f}  Gould {gt:.3f} (pH 6-9.2 {gti:.3f})', flush=True)
        if loo:                                   # leave one paper out, default weighting
            for p in d.paper.unique():
                dtr = d[d.paper != p].reset_index(drop=True); dte = d[d.paper == p].reset_index(drop=True)
                J = Joint(obs, dtr, n_eff=5.0, m0=m0).fit()
                inh2, _ = S2.fit(m0, m0.b, dtr, INH)
                for name, (m, b, inh) in (('consensus (M0)', cand['consensus (M0)']), ('step 2 (M4)', (m0, m0.b, inh2)),
                                          ('step 3 joint (N_EFF 5)', (J.m, J.b, J.inh))):
                    srows.append(dict(constants=sname, model=name, loo_paper=p, loo_error=score(m, b, inh, dte, 'panel')[1]))
                print(sname, 'LOO', p, flush=True)
    out = pd.DataFrame(srows)
    out.to_csv(str(_P.RESULTS_DIR / 'joint_scores.csv'), index=False, float_format='%.4f')
    const_table(models).to_csv(str(_P.RESULTS_DIR / 'joint_constants_pH.csv'), index=False, float_format='%.4g')
    json.dump(store, open(str(_P.RESULTS_DIR / 'joint_fit.json'), 'w'), indent=1)


if __name__ == '__main__':
    main(loo='--no-loo' not in sys.argv)
