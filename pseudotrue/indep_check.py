"""Check of Proposition 3(i) in the Supplementary Material: covariates generated independently of all
others keep pseudo-true coefficients of zero in every margin at every working association.
A sample of the baseline design (p = 10, Frank copula at tau0) is extended by three independent
N(0, 1) covariates, and the unpenalized working model is fitted at tau0, at tau = 0 and at tau = -0.3.
The output gives the largest absolute coefficient of the three added covariates and the dropout
coefficients of Z3, Z5 and Z6, which can leak (Web Figure of the support leakage).
Usage: python3 indep_check.py strong 0.5 40000      Output: indep_check_<signal>_<tau0>.json
"""
import numpy as np, sys, json, time
from dgp import *
signal, tau0, n = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(31)
Y, st, Z, B = gen(n, 10, signal, tau0, rng)
Z = np.hstack([Z, rng.standard_normal((n, 3))])
p = Z.shape[1]
P = csm.prep(Y, st, Z, CUT, 2)
opt = dict(csm.OPT); opt['refit_max_iter'] = 4000; opt['refit_tol'] = 1e-6; opt['coef_bound'] = 10
X, xi = np.zeros((3, p)), None
xi = csm.breslow_init(P, X)
out = []
for t in (tau0, 0.0, -0.3):                       # warm starts from tau0 outwards
    t0 = time.time()
    f = csm.fit(P, ('frank', csm.tau2theta('frank', t)), X, xi, dict(kind='none'), opt=opt, unpen=True)
    X, xi = f['X'], f['xi']
    Br, _ = csm.to_raw(P, f['X'], f['xi'])
    Br = np.asarray(Br)
    added = np.abs(Br[:, 10:]).max()
    leak = {f'dZ{j + 1}': float(Br[2, j]) for j in (2, 4, 5)}
    out.append(dict(tau=t, status=f['status'], max_added=float(added), dropout=leak, B=Br.tolist()))
    print(f"tau={t:5.2f} {f['status']} max|added|={added:.4f} dropout Z3,Z5,Z6={np.round(list(leak.values()), 4).tolist()}"
          f" ({time.time() - t0:.1f}s)", flush=True)
json.dump(dict(signal=signal, tau0=tau0, n=n, res=out), open(f'indep_check_{signal}_{tau0}.json', 'w'))
