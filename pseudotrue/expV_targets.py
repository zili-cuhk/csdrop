"""Pseudo-true parameters for the cells V01-V02 (Frank tau0 = 0.5, moderate signals, with
dropout hazard multiplied by exp(delta) when the first event is of type 1), from samples of
40,000 observations. Fits at tau = 0.5 (the target of copCR) and tau = 0 (the target of CR-GSELO).
Writes expV_targets.json and prints S_eta (|x| > 0.05) by margin.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dgp
from dgp import csm, CUT, A1, A2, AC0, coefs, inv_cumhaz, rfrank

CAL = {0.5: (0.640851523859648, 9.48451079757547),    # V01, R/calibrate.R
       1.0: (0.466342807019851, 9.50128639911844)}    # V02


def gen(n, p, signal, tau, delta, mC, a, rng):
    L = np.linalg.cholesky(0.3 ** np.abs(np.subtract.outer(np.arange(p), np.arange(p))))
    Z = rng.standard_normal((n, p)) @ L.T
    B = coefs(signal, p)
    e1, e2, eC = np.exp(Z @ B[0]), np.exp(Z @ B[1]), np.exp(Z @ B[2])
    u, v = rfrank(csm.tau2theta('frank', tau), n, rng)
    T = inv_cumhaz(-np.log(u), np.outer(e1, A1) + np.outer(e2, A2))
    m = np.searchsorted(CUT, T, side='right') - 1
    p1 = e1 * A1[m] / (e1 * A1[m] + e2 * A2[m])
    J = np.where(rng.random(n) < p1, 1, 2)
    RC = np.outer(eC * np.exp(delta * (J == 1)), AC0)
    C = inv_cumhaz(-np.log(v) / mC, RC)
    Y = np.minimum(np.minimum(T, C), a)
    st = np.where((T <= C) & (T <= a), J, np.where(C <= a, 3, 0))
    return Y, st, Z, B


out = {}
for delta in (0.5, 1.0):
    rng = np.random.default_rng(61)
    Y, st, Z, B = gen(40000, 10, 'moderate', 0.5, delta, *CAL[delta], rng)
    print(f'delta={delta} rates e1 e2 dropout admin',
          [round(float(np.mean(st == k)), 3) for k in (1, 2, 3, 0)], flush=True)
    P = csm.prep(Y, st, Z, CUT, 2)
    opt = dict(csm.OPT); opt['refit_max_iter'] = 4000; opt['refit_tol'] = 1e-6; opt['coef_bound'] = 10
    X = np.zeros((3, 10)); xi = csm.breslow_init(P, X)
    for t in (0.5, 0.0):
        f = csm.fit(P, ('frank', csm.tau2theta('frank', t)), X, xi, dict(kind='none'), opt=opt, unpen=True)
        S = np.abs(f['X']) > 0.05
        out[f'{delta}_{t}'] = dict(status=f['status'], X=f['X'].tolist())
        print(f'  fit tau={t}: {f["status"]}  S_eta', {m: (np.where(S[m])[0] + 1).tolist() for m in range(3)}, flush=True)
        print('   ', np.array2string(f['X'], precision=3, suppress_small=True).replace('\n', '\n    '), flush=True)
json.dump(dict(Btrue=coefs('moderate', 10).tolist(), res=out), open('expV_targets.json', 'w'))
