"""Baseline-partition sensitivity of the lung adenocarcinoma analysis (Table 6 and the Web Table of the
baseline partitions). For each of four partitions, the Frank analyses at tau in {-0.3, 0, 0.2, 0.5} are
rerun with the tuning rule of Section 5 (EBIC_1 and the sparsity grid extended to gamma_P = 0.5), as in
run_orig.py, and the selected supports and cohort-averaged CIFs at 12, 24, and 36 months are recorded.
The Aalen-Johansen estimates at the same times are added for comparison.
Partitions: the cutpoints of the main analysis (2.6 and 7.5 months), with 17.3 added, with 14.4 and 24.0
added, or with 12, 18, and 30 added.
Usage: python3 run_partitions.py          Output: out/partitions.json and a printed summary
"""
import os, sys, json
import numpy as np
_H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _H)
import csm_app as csm, orig_alg
from prep import prepare
from run_app import VARS, status_of, info_wald

TIMES = np.array([12., 24., 36.])
GRID = (-0.3, 0.0, 0.2, 0.5)
EXTRA = {'2.6, 7.5': [], '2.6, 7.5, 17.3': [17.3], '2.6, 7.5, 14.4, 24.0': [14.4, 24.0],
         '2.6, 7.5, 12, 18, 30': [12., 18., 30.]}


def aalen_johansen(d, times):
    Y = d['Y']; st = d['e1'] * 1 + d['e2'] * 2
    ts = np.unique(Y[st > 0]); S = 1.0; F = np.zeros((2, len(ts) + 1)); tt = [0.0]
    for i, t in enumerate(ts):
        nr = (Y >= t).sum(); d1 = ((Y == t) & (st == 1)).sum(); d2 = ((Y == t) & (st == 2)).sum()
        F[0, i + 1] = F[0, i] + S * d1 / nr; F[1, i + 1] = F[1, i] + S * d2 / nr; S *= 1 - (d1 + d2) / nr; tt.append(t)
    idx = np.searchsorted(np.array(tt), times, side='right') - 1
    return F[:, idx]


def run(d, grid=GRID, extra=EXTRA):
    st = status_of(d); c0 = list(d['cut'][1:3]); out = {}
    for lab, add in extra.items():
        cut = np.array([0.0] + c0 + list(add) + [np.inf])
        itv = np.searchsorted(cut[1:-1], d['Y'], side='left')
        counts = [[int(d[k][itv == j].sum()) for j in range(len(cut) - 1)] for k in ('e1', 'e2', 'dr')]
        P = csm.prep(d['Y'], st, d['Z'], cut, 2); res = {}
        for tau in grid:
            cop = ('frank', csm.tau2theta('frank', tau))
            r = orig_alg.select(P, cop)
            if 'sel' not in r:
                res[str(tau)] = dict(status=r.get('status', 'failed')); print(lab, tau, res[str(tau)], flush=True); continue
            row = r['sel'][1]; S = row['S']                                   # EBIC with gamma_E = 1
            se, rc, g, Xp, xp = info_wald(P, cop, row['X'], row['xi'], S)
            F = csm.cif(P, Xp, xp, d['Z'], TIMES).mean(1)
            terms = [(int(m), VARS[j]) for (m, j) in np.argwhere(S)]
            res[str(tau)] = dict(status='ok', terms=terms, cif=np.round(F, 6).tolist())
            print(lab, tau, terms, np.round(F, 3).tolist(), flush=True)
        out[lab] = dict(cuts=cut[1:-1].tolist(), counts=counts, fits=res)
    return out


if __name__ == '__main__':
    d = prepare('exclude_unknown')
    out = run(d)
    out['aalen_johansen'] = np.round(aalen_johansen(d, TIMES), 6).tolist()
    print('Aalen-Johansen', out['aalen_johansen'])
    json.dump(out, open(os.path.join(_H, 'out', 'partitions.json'), 'w'), indent=1)
    print('wrote', os.path.join(_H, 'out', 'partitions.json'))
