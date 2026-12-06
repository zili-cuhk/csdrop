"""Pseudo-true parameters and robust targets for Experiment D (cells B01-B08) from samples of
40,000 observations. Each cell is generated as in R/dgp.R (copula family, tau0 and delta of
scenarios.csv, frozen dropout multiplier and administrative time), and the unpenalized joint
model is fitted under the Frank copula at tau in {0, 0.1, ..., 0.5} and under the Clayton and
Gumbel-Hougaard copulas at tau in {0.1, ..., 0.5}. The robust targets are the intersections of
S_eta = {|x| > 0.05} over the Frank grid and over the three families.
Usage (from results/pseudotrue): python3 ../../pseudotrue/pathB_targets.py [../../scenarios.csv]
Writes pathB_targets.json and prints S_eta and the robust targets by cell.
"""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dgp import csm, CUT, A1, A2, AC0, coefs, inv_cumhaz, rfrank

ETA = 0.05
FRANK = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
OTHER = [0.1, 0.2, 0.3, 0.4, 0.5]


def rcop(family, tau, n, rng):
    """(U, V) with U = S_T(T) and V = S_C(C), as rcop() of R/dgp.R."""
    th = csm.tau2theta(family, tau)
    if family == 'frank':
        return rfrank(th, n, rng)
    u, w = rng.random(n), rng.random(n)
    if family == 'clayton':
        v = ((w ** (-th / (1 + th)) - 1) * u ** (-th) + 1) ** (-1 / th)
        return u, v
    al = 1 / th                                   # Gumbel-Hougaard by a positive stable frailty
    W = rng.random(n) * np.pi; E = rng.exponential(size=n)
    S = np.sin(al * W) / np.sin(W) ** (1 / al) * (np.sin((1 - al) * W) / E) ** ((1 - al) / al)
    E1, E2 = rng.exponential(size=n), rng.exponential(size=n)
    return np.exp(-(E1 / S) ** al), np.exp(-(E2 / S) ** al)


def gen(n, p, signal, family, tau, delta, mC, a, rng):
    L = np.linalg.cholesky(0.3 ** np.abs(np.subtract.outer(np.arange(p), np.arange(p))))
    Z = rng.standard_normal((n, p)) @ L.T
    B = coefs(signal, p)
    e1, e2, eC = np.exp(Z @ B[0]), np.exp(Z @ B[1]), np.exp(Z @ B[2])
    u, v = rcop(family, tau, n, rng)
    T = inv_cumhaz(-np.log(u), np.outer(e1, A1) + np.outer(e2, A2))
    m = np.searchsorted(CUT, T, side='right') - 1
    p1 = e1 * A1[m] / (e1 * A1[m] + e2 * A2[m])
    J = np.where(rng.random(n) < p1, 1, 2)
    RC = np.outer(eC * np.exp(delta * (J == 1)), AC0)
    C = inv_cumhaz(-np.log(v) / mC, RC)
    Y = np.minimum(np.minimum(T, C), a)
    st = np.where((T <= C) & (T <= a), J, np.where(C <= a, 3, 0))
    return Y, st, Z, B


def names(S):
    lab = ('event 1', 'event 2', 'dropout')
    return [f'{lab[m]} Z{j + 1}' for m, j in zip(*np.where(S))]


sc_file = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scenarios.csv')
cells = [r for r in csv.DictReader(open(sc_file)) if r['exp'] == 'B']
opt = dict(csm.OPT); opt['refit_max_iter'] = 4000; opt['refit_tol'] = 1e-6; opt['coef_bound'] = 10
out = {}
for k, r in enumerate(cells):
    sid, signal, fam0 = r['sid'], r['signal'], r['family']
    tau0, delta, mC, a = float(r['tau']), float(r['delta']), float(r['mC']), float(r['a'])
    rng = np.random.default_rng(71 + k)
    Y, st, Z, B = gen(40000, 10, signal, fam0, tau0, delta, mC, a, rng)
    rates = [round(float(np.mean(st == c)), 3) for c in (1, 2, 3, 0)]
    print(sid, signal, fam0, tau0, delta, 'rates e1 e2 dropout admin', rates, flush=True)
    P = csm.prep(Y, st, Z, CUT, 2)
    res = {}
    for fam, grid in (('frank', FRANK), ('clayton', OTHER), ('gumbel', OTHER)):
        X = np.zeros((3, 10)); xi = csm.breslow_init(P, X)
        for t in sorted(grid, key=lambda t: abs(t - tau0)):   # warm starts outwards from tau0
            f = csm.fit(P, (fam, csm.tau2theta(fam, t)), X, xi, dict(kind='none'), opt=opt, unpen=True)
            X, xi = f['X'], f['xi']
            res[f'{fam}:{t:.1f}'] = dict(status=f['status'], X=f['X'].tolist())
    Sk = {key: np.abs(np.array(v['X'])) > ETA for key, v in res.items()}
    S0 = B != 0
    rob_frank = np.logical_and.reduce([Sk[f'frank:{t:.1f}'] for t in FRANK])
    rob_all = np.logical_and.reduce(list(Sk.values()))
    out[sid] = dict(signal=signal, family=fam0, tau0=tau0, delta=delta, rates=rates, Btrue=B.tolist(), res=res,
                    rob_frank=rob_frank.astype(int).tolist(), rob_all=rob_all.astype(int).tolist(),
                    rob_frank_extra=names(rob_frank & ~S0), rob_frank_missing=names(S0 & ~rob_frank),
                    rob_all_extra=names(rob_all & ~S0), rob_all_missing=names(S0 & ~rob_all))
    print('  status', sorted({v['status'] for v in res.values()}))
    print('  robust Frank: extra', out[sid]['rob_frank_extra'], 'missing', out[sid]['rob_frank_missing'])
    print('  robust families: extra', out[sid]['rob_all_extra'], 'missing', out[sid]['rob_all_missing'], flush=True)
json.dump(out, open('pathB_targets.json', 'w'))
