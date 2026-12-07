"""Which pH curve? Predicts data left out of the fit, for polynomials and natural cubic splines -> pH_curve_choice.csv."""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv
from fitlib import *
def ncs(kn):
    c = lambda x: max(x, 0)**3; K = len(kn)
    def f(pH):
        d = lambda k: (c(pH - kn[k]) - c(pH - kn[-1]))/(kn[-1] - kn[k])
        return np.array([1, pH - 7.3] + [(d(k) - d(K-2))/(kn[-1] - kn[0]) for k in range(K-2)])
    return f
poly = lambda n: (lambda pH: (pH - 7.3)**np.arange(n + 1.))
CURVES = {'straight line': poly(1), 'quadratic': poly(2), 'cubic': poly(3), 'spline, 3 knots (used)': basis, 'spline, 4 knots': ncs([6.1, 7.0, 8.0, 8.9]), 'spline, 5 knots': ncs([6.0, 6.8, 7.5, 8.2, 9.0])}

def errors(m, obs, folds, tau=.09, sig=.09):
    X = np.array([m.row(PARTS[o['k']][0], o['pH'], o['T'], o['hull']) - (m.row(PARTS[o['k']][1], o['pH'], o['T'], o['hull']) if PARTS[o['k']][1] else 0) for o in obs])
    y = np.array([o['y'] - m.rhs(o['k'], o['pH']) for o in obs]); g = [(o['study'], o['k']) for o in obs]; G = sorted(set(g))
    A = np.hstack([X, np.array([[float(a == b) for b in G] for a in g])]); n, q = m.n, len(G); kq = np.zeros(n + q); kq[n-2] = 1; kq[n-1] = xT(25); e = []
    for te in folds:
        w = np.ones((~te).sum())
        for _ in range(12):
            M = np.vstack([A[~te]*np.sqrt(w)[:, None]/sig, kq/.035, np.hstack([np.zeros((q, n)), np.eye(q)/tau]), 1e-3*np.eye(n + q)])
            b = np.linalg.lstsq(M, np.concatenate([y[~te]*np.sqrt(w)/sig, [np.log10(KEQ25)/.035], np.zeros(q + n + q)]), rcond=None)[0]
            w = np.minimum(1, 2*sig/np.maximum(abs(y[~te] - A[~te]@b), 1e-9))
        e.append(y[te] - A[te]@b)
    return 10**np.sqrt(np.mean(np.concatenate(e)**2))
if __name__ == '__main__':
    obs = constants(); pH = np.array([o['pH'] for o in obs]); st = np.array([o['study'] for o in obs])
    points = [(st == s) & (pH == p) for s in sorted(set(st)) for p in sorted(set(pH[st == s])) if ((st == s) & (pH != p)).any()]
    with open(_P.RESULTS_DIR / 'pH_curve_choice.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['curve', 'typical fold error, one pH point left out', 'typical fold error, pH < 6.3 or > 8.8 left out'])
        for k, fn in CURVES.items(): w.writerow([k] + [f'{errors(Model(fn), obs, fo):.2f}' for fo in (points, [pH < 6.3, pH > 8.8])])
    print(open(_P.RESULTS_DIR / 'pH_curve_choice.csv').read())
    m = consensus()                                  # data outside the fitted pH range: measured / predicted
    for o in constants(lo=0, hi=14):
        if 5.5 <= o['pH'] <= 9.3: continue
        a, b = PARTS[o['k']]; p = m.pred(a, o['pH'], o['T'], o['hull'])[0] - (m.pred(b, o['pH'], o['T'], o['hull'])[0] if b else 0)
        print(o['study'], o['pH'], o['k'], f"{10**(o['y'] - p):.2f}")
