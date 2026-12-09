"""Sensitivity of the TCGA-LUAD selection to misclassified censoring types.

Usage: python misclass_path.py <setting> <r0> <r1>
Reassigns the censoring type of randomly chosen records among the 433 patients whose censoring
type is known (data/tcga_exclude_unknown.csv: 26 dropouts and 165 administratively censored
records) and refits the proposed method over the Frank grid of the bootstrap (boot_path.py) with
the tuning rule of Section 5, recording the EBIC_1 supports and refitted coefficients.

Settings (counts rounded half up):
  none    the original classification (run with r0 = 0, r1 = 1)
  sym05   5% of the dropouts to administrative censoring and 5% of the administratively
          censored records to dropout (1 and 8 records)
  sym10   the same with 10% (3 and 17 records)
  sym20   the same with 20% (5 and 33 records)
  d2a20   20% of the dropouts to administrative censoring only (5 records)
  a2d20   20% of the administratively censored records to dropout only (33 records)
Replicate r of a setting uses numpy.random.RandomState(20261209 + 1000 * k + r), k the position of
the setting in SETTINGS. Writes out/misclass_<setting>_<r0>_<r1>.jsonl, one line per replicate.
"""
import os, sys, json
import numpy as np

_H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(_H, '..', 'python'))
import csm

SETTINGS = {'none': (0.0, 0.0), 'sym05': (0.05, 0.05), 'sym10': (0.10, 0.10), 'sym20': (0.20, 0.20),
            'd2a20': (0.20, 0.0), 'a2d20': (0.0, 0.20)}          # (share of dropouts, share of administrative)
GRID = [-0.3, 0.0, 0.2, 0.5]                                     # Frank grid of the bootstrap
GP = (0, .025, .05, .075, .10, .125, .25, .5); GE = (0, .25, .5, 1)   # tuning rule of Section 5


def half_up(x):
    return int(np.floor(x + 0.5))


def reassign(st, setting, r):
    """Status vector with reassigned censoring types (3 = dropout, 0 = administrative)."""
    qd, qa = SETTINGS[setting]
    rng = np.random.RandomState(20261209 + 1000 * list(SETTINGS).index(setting) + r)
    drop, adm = np.flatnonzero(st == 3), np.flatnonzero(st == 0)
    md, ma = half_up(qd * len(drop)), half_up(qa * len(adm))
    to_adm = rng.choice(drop, md, replace=False) if md else np.array([], int)
    to_drop = rng.choice(adm, ma, replace=False) if ma else np.array([], int)
    s = st.copy(); s[to_adm] = 0; s[to_drop] = 3
    return s, to_adm, to_drop


def main():
    setting, r0, r1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    D = np.loadtxt(os.path.join(_H, 'data', 'tcga_exclude_unknown.csv'), delimiter=',', skiprows=1)
    c = np.atleast_1d(np.loadtxt(os.path.join(_H, 'data', 'tcga_exclude_unknown_cuts.csv'), delimiter=','))
    cuts = np.concatenate([[0], c, [np.inf]])
    Y, st0, Z = D[:, 0], D[:, 1].astype(int), D[:, 2:]
    os.makedirs(os.path.join(_H, 'out'), exist_ok=True)
    path = os.path.join(_H, 'out', f'misclass_{setting}_{r0}_{r1}.jsonl')
    if os.path.exists(path):
        os.remove(path)
    for r in range(r0, r1):
        st, to_adm, to_drop = reassign(st0, setting, r)
        rec = dict(setting=setting, r=r, n_to_adm=len(to_adm), n_to_drop=len(to_drop),
                   n_drop=int((st == 3).sum()), n_adm=int((st == 0).sum()),
                   n_event=int(((st == 1) | (st == 2)).sum()), fits={})
        for t in GRID:
            try:
                res = csm.gselo_select(Y, st, Z, cuts, 2, 'frank', t, gP_grid=GP, gE=GE)
                if res['status'] != 'ok':
                    rec['fits'][str(t)] = None; continue
                s = res['sel'][1]
                rec['fits'][str(t)] = dict(S=s['S'].astype(int).tolist(), X=np.round(s['X'], 6).tolist())
            except Exception as e:
                rec['fits'][str(t)] = dict(error=repr(e))
        with open(path, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
        print(setting, r, flush=True)


if __name__ == '__main__':
    main()
