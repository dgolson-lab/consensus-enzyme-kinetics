"""Step 2: refit only the inhibition terms to the digitized rates; core constants stay at the consensus.

Variants (nested):
  M0  consensus: Kib 70 mM, Kib2 200 mM, Kip 1.5 mM, no Ksi
  M1  refit Kib, Kib2, Kip
  M2  M1 + pH dependence of Kib (log10 Kib = kb0 + kb1 (pH - 7.3))
  M3  M2 + Ksi (high ethanol inhibits ethanol oxidation, uncompetitive)
  M4  M2 + Keb (ethanol binds free enzyme, competing with both coenzymes)
Objective: log residuals, each series with a free scale, each figure panel counting equally, soft-L1 loss,
weak priors (1 log10 unit) on log constants around the consensus values.
Tests: leave one paper out (refit without it, predict it), and Gould's raw rates (never fitted), each with the
core constants of the consensus and of the consensus without Gould data.
Outputs: inhibition_params.csv, inhibition_scores.csv, inhibition_fit.json
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import json, os
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import adhlib as L

PARAMS = {'M0': [], 'M1': ['kb0', 'Kib2', 'Kip'], 'M2': ['kb0', 'kb1', 'Kib2', 'Kip'],
          'M3': ['kb0', 'kb1', 'Kib2', 'Kip', 'Ksi'], 'M4': ['kb0', 'kb1', 'Kib2', 'Kip', 'Keb']}
LOG = {'Kib2', 'Kip', 'Ksi', 'Keb'}                         # fitted as log10; kb0, kb1 already log10 scale
START = dict(kb0=np.log10(70.), kb1=0.0, Kib2=np.log10(200.), Kip=np.log10(1.5), Ksi=np.log10(3000.), Keb=np.log10(1000.))
PRIOR_SD = dict(kb0=1.0, kb1=1.0, Kib2=1.0, Kip=1.0, Ksi=1.5, Keb=1.5)


def inh_from(x, names):
    inh = dict(L.CONSENSUS_INH)
    for n, v in zip(names, x):
        inh[n] = 10**v if n in LOG else v
    return inh


def objective(m, b, d, names):
    w = 1/np.sqrt(d.groupby('panel').panel.transform('size').to_numpy(float))
    x0 = np.array([START[n] for n in names]); sd = np.array([PRIOR_SD[n] for n in names])

    def f(x):
        inh = inh_from(x, names)
        r = L.log_resid(lambda pH, T: L.constants(m, b, inh, pH, T), d).to_numpy()
        return np.concatenate([r*w, (x - x0)/sd*0.05])
    return f, x0


def fit(m, b, d, names):
    if not names:
        return dict(L.CONSENSUS_INH), None
    f, x0 = objective(m, b, d, names)
    r = least_squares(f, x0, loss='soft_l1', f_scale=0.02, x_scale=1.0)
    J = r.jac; cov = np.linalg.pinv(J.T@J)*np.mean(r.fun**2)*len(r.fun)/max(len(r.fun) - len(x0), 1)
    return inh_from(r.x, names), dict(zip(names, np.sqrt(np.diag(cov))))


def score(m, b, inh, d, by):
    res = L.log_resid(lambda pH, T: L.constants(m, b, inh, pH, T), d)
    return L.summarize(res, d, by)


def main():
    d = L.digitized(); g = L.gould_raw()
    cores = {'consensus': L.F.consensus(),
             'consensus without Gould': L.F.consensus(obs=[o for o in L.F.constants() if 'Gould' not in o['study']])}
    prow, srow, store = [], [], {}
    for cname, m in cores.items():
        for v, names in PARAMS.items():
            inh, se = fit(m, m.b, d, names)
            store[(cname, v)] = inh
            prow.append(dict(core=cname, variant=v, Kib_pH7_3=10**inh['kb0'], Kib_slope_log10_per_pH=inh['kb1'],
                             Kib_pH6=10**(inh['kb0'] - 1.3*inh['kb1']), Kib_pH9=10**(inh['kb0'] + 1.7*inh['kb1']),
                             Kib2=inh['Kib2'], Kip=inh['Kip'], Ksi=inh['Ksi'], Keb=inh['Keb'],
                             se_log10=json.dumps({k: round(float(s), 3) for k, s in (se or {}).items()})))
            per, tot = score(m, m.b, inh, d, 'panel')
            _, gtot = score(m, m.b, inh, g, 'experiment')
            # leave one paper out
            loo = {}
            for p in d.paper.unique():
                if names:
                    inh_p, _ = fit(m, m.b, d[d.paper != p].reset_index(drop=True), names)
                else:
                    inh_p = inh
                dp = d[d.paper == p].reset_index(drop=True)
                loo[p] = score(m, m.b, inh_p, dp, 'panel')[1]
            row = dict(core=cname, variant=v, digitized_all=tot, gould_raw_test=gtot,
                       **{f'LOO {p}': s for p, s in loo.items()},
                       LOO_all=float(np.exp(np.sqrt(np.mean(np.log(list(loo.values()))**2)))),
                       **{f'fit {k}': s for k, s in per.items()})
            srow.append(row)
            print(cname, v, f'digitized {tot:.3f}  LOO {row["LOO_all"]:.3f}  Gould test {gtot:.3f}', flush=True)
    pd.DataFrame(prow).to_csv(str(_P.RESULTS_DIR / 'inhibition_params.csv'), index=False, float_format='%.4g')
    pd.DataFrame(srow).to_csv(str(_P.RESULTS_DIR / 'inhibition_scores.csv'), index=False, float_format='%.4f')
    json.dump({f'{c}|{v}': {k: (None if not np.isfinite(x) else float(x)) for k, x in inh.items()}
               for (c, v), inh in store.items()}, open(str(_P.RESULTS_DIR / 'inhibition_fit.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
