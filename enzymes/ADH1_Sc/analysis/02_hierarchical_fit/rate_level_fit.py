"""Would a global fit to rates beat the fit to published constants?  -> rate_level_fit.csv

Few papers publish raw rates, so initial rates are rebuilt from each published set of constants on a 5 x 5 grid
(the substrate range the papers used, 0.4 to 4 x Km of the consensus). One set of spline, temperature and enzyme-scale
parameters is fitted to all the rates. Every paper counts equally, as does each direction within a paper.
Test: leave one paper out, predict its rates, and allow one free enzyme scale per direction.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv
from scipy.optimize import least_squares
from fitlib import *
NAMES = {'ox': ('V1', 'Ka', 'Kb', 'Kia'), 'red': ('V2', 'Kq', 'Kp', 'Kiq')}
m0 = consensus()
def con(m, k, pH, T, hull): a, b = PARTS[k]; return m.pred(a, pH, T, hull)[0] - (m.pred(b, pH, T, hull)[0] if b else 0)
F = np.geomspace(.4, 4, 5)
def rate(V, Ka, Kb, Kia, A, B): return np.log10(V*A*B/(Kia*Kb + Ka*B + Kb*A + A*B))
sets = []
for r in csv.DictReader(open(_P.SUMMARY_DIR / 'constants.csv', encoding='utf-8')):
    pH = float(r['pH'])
    if not (r['in_fit'] == 'yes' and r['V'] and r['Kd'] and r['Kc'] and r['Ks'] and 5.5 <= pH <= 9.3): continue
    d = r['direction']; T = float(r['T_C']); h = r['lab'] == 'Hull'; n = NAMES[d]
    A, B = [x.ravel() for x in np.meshgrid(F*10**con(m0, n[1], pH, T, h), F*10**con(m0, n[2], pH, T, h))]
    sets.append(dict(study=r['study'], d=d, pH=pH, T=T, h=h, A=A, B=B, y=rate(*[float(r[c]) for c in ('V', 'Kc', 'Ks', 'Kd')], A, B),
                     c=np.log10([float(r[c]) for c in ('V', 'Kc', 'Ks', 'Kd')])))
m = Model(); studies = sorted({s['study'] for s in sets} - {'Dickenson 1975'})     # the only temperature series, so it stays in
for s in sets:
    s['R'] = [(m.row(PARTS[k][0], s['pH'], s['T'], s['h']) - (m.row(PARTS[k][1], s['pH'], s['T'], s['h']) if PARTS[k][1] else 0), m.rhs(PARTS[k][0], s['pH'])) for k in NAMES[s['d']]]
def constants_of(b, s): return [10**np.clip(a@b + c, -8, 8) for a, c in s['R']]
def resid(b, s): return s['y'] - rate(*constants_of(b, s), s['A'], s['B'])
k26 = np.zeros(m.n); k26[-2] = 1; k26[-1] = xT(25)
def fit(tr):                                             # enzyme scale per paper is a penalised nuisance parameter
    st = sorted({s['study'] for s in tr}); n = {(s['study'], s['d']): 0 for s in tr}
    for s in tr: n[s['study'], s['d']] += 1
    prior = np.sqrt(np.diag(m0.C))
    def f(p):
        b, o = p[:m.n], dict(zip(st, p[m.n:])); e = [(resid(b, s) - o[s['study']])/.09/5/np.sqrt(n[s['study'], s['d']])*np.sqrt(8) for s in tr]
        return np.concatenate(e + [[(k26@b - np.log10(KEQ25))/.035], p[m.n:]/.09, (b - m0.b)/(10*prior)])   # last term only stops unconstrained directions drifting
    return least_squares(f, np.r_[m0.b, np.zeros(len(st))], loss='soft_l1', max_nfev=60).x[:m.n]
def score(b, te):
    e = []
    for d in ('ox', 'red'):
        q = [resid(b, s) for s in te if s['d'] == d]
        if q: q = np.concatenate(q); e.append(q - np.median(q))
    return 10**np.sqrt(np.mean(np.concatenate(e)**2))
out = []
for st in studies:
    tr, te = [s for s in sets if s['study'] != st], [s for s in sets if s['study'] == st]
    a = consensus(obs=[o for o in constants() if o['study'] != st]).b; b = fit(tr)
    c = 10**np.sqrt(np.mean([(np.array(s['c']) - np.log10(constants_of(a, s)))[1:]**2 for s in te])); c2 = 10**np.sqrt(np.mean([(np.array(s['c']) - np.log10(constants_of(b, s)))[1:]**2 for s in te]))
    out.append([st, len(te)] + [f'{x:.2f}' for x in (score(a, te), score(b, te), c, c2)]); print(out[-1])
b = fit(sets)
with open(_P.RESULTS_DIR / 'rate_level_fit.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['paper left out', 'sets', 'rates: fold error, constants fit', 'rates: fold error, rate fit', 'Km and Ki: fold error, constants fit', 'Km and Ki: fold error, rate fit']); w.writerows(out)
    w.writerow([]); w.writerow(['pH 7.3, 30 C', 'constants fit', 'rate fit'])
    for d in NAMES:
        for k in NAMES[d]:
            a, p = PARTS[k]; m.b = b; m.C = m0.C; v = [10**con(x, k, 7.3, 30, False) for x in (m0, m)]; w.writerow([k] + [f'{x:.3g}' for x in v]); print(k, *[f'{x:.3g}' for x in v])
