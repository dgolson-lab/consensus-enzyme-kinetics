"""Consensus fit of the constants in constants.csv, in which every paper counts equally.

log10 y = spline in pH + E * x(T) + enzyme scale of the Hull laboratory (rates only) + paper offset
Each paper has its own offset for each constant, shrunk towards zero. Many-point papers therefore set the shape of
the curves but not their level. x(T) = (1/303.15 - 1/T) / (R ln 10), so E is an apparent energy in kJ/mol.
Kia is not free: it follows from the Haldane relation with a pH-independent Keq (KEQ25: eQuilibrator without the Jee 1989 outlier, I 0.25 M).

The spline is a natural cubic with knots at pH 6.2, 7.4 and 8.8: a0 + a1 (pH - 7.3) + a2 (S(pH) - S(7.3)). It is a straight
line outside the end knots. It predicts held-out data as well as a quadratic (choose_pH_curve.py); more knots do worse.
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent.parent))
import paths as _P
_P.add_stage_paths()
import csv, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
Q = ['V1', 'V1/Ka', 'V1/Kb', 'V2', 'V2/Kq', 'V2/Kp', 'Kiq']        # free quantities
ALL = Q[:3] + ['Kia'] + Q[3:]
RATE = {'V1', 'V1/Ka', 'V1/Kb', 'V2', 'V2/Kq', 'V2/Kp'}
xT = lambda T: (1/303.15 - 1/(np.asarray(T, float) + 273.15))/(0.0083145*np.log(10))

def load(flagged=False):
    obs = []
    for r in csv.DictReader(open(str(_P.SUMMARY_DIR / 'constants.csv'), encoding='utf-8')):
        if r['flag'] and not flagged: continue          # V/K plots need rates
        n = ('V1', 'Ka', 'Kb', 'Kia') if r['direction'] == 'ox' else ('V2', 'Kq', 'Kp', 'Kiq')
        b = dict(study=r['study'], lab=r['lab'], T=float(r['T_C']), pH=float(r['pH']))
        if r['Kd']: obs.append(dict(b, q=n[3], y=np.log10(float(r['Kd']))))
        if r['V']:
            V = float(r['V'])
            obs += [dict(b, q=n[0], y=np.log10(V)), dict(b, q=f'{n[0]}/{n[1]}', y=np.log10(V/float(r['Kc']))), dict(b, q=f'{n[0]}/{n[2]}', y=np.log10(V/float(r['Ks'])))]
    return obs

KEQ25 = 1.03e-11                        # M, 25 C; from compare_keq.py. Backlin 1958 data give 1.1-1.3e-11 at I 0.25 M (derived from 20 C)
DH = 47                                 # kJ/mol, reaction enthalpy, Burton 1974 (46.9 +/- 1); calorimetry gives 49.8
KNOTS = (6.2, 7.4, 8.8)
def S(pH, k=KNOTS):
    c = lambda x: max(x, 0)**3
    d = lambda i: (c(pH - k[i]) - c(pH - k[2]))/(k[2] - k[i])
    return (d(0) - d(1))/(k[2] - k[0])
def basis(pH): return np.array([1, pH - 7.3, S(pH) - S(7.3)])

class Model:
    def __init__(s, f=basis):
        s.f = f; s.d = len(f(7.3)) - 1; s.nb = s.d + 2; s.n = len(Q)*s.nb + 3             # + Hull scale, log Keq(30 C), dH_Keq
    def row(s, q, pH, T, hull):
        a = np.zeros(s.n); x = xT(T)
        if q == 'Kia':                                             # V1/Kb - V2/Kp + Kiq - pH - log Keq
            for k, c in (('V1/Kb', 1), ('V2/Kp', -1), ('Kiq', 1)): a += c*s.row(k, pH, T, False)
            a[-2] -= 1; a[-1] -= x; return a
        i = Q.index(q)*s.nb; a[i:i+s.d+1] = s.f(pH); a[i+s.d+1] = x
        if hull and q in RATE: a[-3] = 1
        return a
    def rhs(s, q, pH): return -pH if q == 'Kia' else 0.0             # known part of log Kia
    def pred(s, q, pH, T, hull=False):
        a = s.row(q, pH, T, hull); return a@s.b + s.rhs(q, pH), np.sqrt(a@s.C@a)

PARTS = {'V1': ('V1', None), 'Ka': ('V1', 'V1/Ka'), 'Kb': ('V1', 'V1/Kb'), 'Kia': ('Kia', None), 'V2': ('V2', None), 'Kq': ('V2', 'V2/Kq'), 'Kp': ('V2', 'V2/Kp'), 'Kiq': ('Kiq', None)}

def constants(only_fit=True, lo=5.5, hi=9.3):
    """One observation per reported constant (V1, Ka, Kb, Kia, V2, Kq, Kp, Kiq)."""
    out = []
    for r in csv.DictReader(open(str(_P.SUMMARY_DIR / 'constants.csv'), encoding='utf-8')):
        if (only_fit and r['in_fit'] != 'yes') or not lo <= float(r['pH']) <= hi: continue
        n = ('V1', 'Ka', 'Kb', 'Kia') if r['direction'] == 'ox' else ('V2', 'Kq', 'Kp', 'Kiq')
        for k, c in zip(n, ('V', 'Kc', 'Ks', 'Kd')):
            if r[c]: out.append(dict(study=r['study'], k=k, pH=float(r['pH']), T=float(r['T_C']), hull=r['lab'] == 'Hull', y=np.log10(float(r[c]))))
    return out

def _solve(m, obs, tau, sig, keq_sd=0.035):
    rows = [m.row(PARTS[o['k']][0], o['pH'], o['T'], o['hull']) - (m.row(PARTS[o['k']][1], o['pH'], o['T'], o['hull']) if PARTS[o['k']][1] else 0) for o in obs]
    X = np.array(rows); y = np.array([o['y'] - m.rhs(o['k'], o['pH']) for o in obs]); g = sorted({(o['study'], o['k']) for o in obs})
    Z = np.array([[float((o['study'], o['k']) == x) for x in g] for o in obs]); n, q = X.shape[1], len(g)
    k = np.zeros(n); k[-2] = 1; k[-1] = xT(25); yk = np.log10(KEQ25)
    h = np.zeros(n); h[-1] = 1; KK = np.array([k/keq_sd, h/3]); yK = np.array([yk/keq_sd, DH/3])          # measured Keq and reaction enthalpy
    V = np.linalg.inv(sig**2*np.eye(len(y)) + tau**2*Z@Z.T); H = X.T@V@X + KK.T@KK; b0 = np.linalg.solve(H, X.T@V@y + KK.T@yK); e = y - X@b0
    ll = -.5*(-np.linalg.slogdet(V)[1] + np.linalg.slogdet(H)[1] + e@V@e)
    A = np.hstack([X, Z]); w = np.ones(len(y)); P = np.hstack([np.zeros((q, n)), np.eye(q)/tau])
    for _ in range(40):                                                                       # Huber weights against single bad points
        M = np.vstack([A*np.sqrt(w)[:, None]/sig, np.hstack([KK, np.zeros((2, q))]), P]); Y = np.concatenate([y*np.sqrt(w)/sig, yK, np.zeros(q)])
        b = np.linalg.lstsq(M, Y, rcond=None)[0]; w = np.minimum(1, 2*sig/np.maximum(np.abs(y - A@b), 1e-9))
    return ll, b[:n], np.linalg.inv(M.T@M)[:n, :n]

def consensus(f=basis, obs=None):
    """Fitted Model; the between-paper (tau) and within-paper (sig) scatter are chosen by likelihood."""
    obs = obs or constants(); m = Model(f)
    m.ll, m.b, m.C, m.tau, m.sig = max(((*_solve(m, obs, t, s), t, s) for t in (.03, .06, .09, .12, .16, .2) for s in (.07, .09, .11, .13)), key=lambda z: z[0])
    return m
