"""Web Tables of coefficient estimation for every scenario with n in {400, 600}.
  tab_est_A_<signal>_tau<tau>.tex   baseline scenarios, p in {10, 40}, from results/summary/metrics/metrics_estimation.csv
  tab_est_P_<signal>_tau<tau>.tex   larger dimensions, p in {100, 200}, from results/summary/largep/largep_estimation.csv
For each active coefficient, SelRate is the selection rate, and Bias, SE (Monte Carlo standard deviation),
ASE (average model-based standard error of the refit), and CP (coverage of the 95% Wald interval) are
computed over the replications in which the coefficient was selected. Oracle uses the true supports.
Reads from results/ (or from the directory in CSDROP_RESULTS) and writes to output/tables/.
Usage: python3 tables/build_est.py
"""
import os, pathlib as _pl
import numpy as np, pandas as pd

ROOT = _pl.Path(__file__).resolve().parents[1]
RES = _pl.Path(os.environ.get('CSDROP_RESULTS', ROOT / 'results'))
OUT = ROOT / 'output' / 'tables'; OUT.mkdir(parents=True, exist_ok=True)

# Method labels written by earlier versions of the aggregation scripts.
OLD_LABELS = {r'^(copHCR|copCR)\b': 'CopCR', r'^HDCR\b': 'CR-GSELO', r'^LWWS\b': 'MPL'}


def current_labels(df):
    """Rename the method labels of summaries written by earlier versions of the code."""
    if 'method' in df.columns:
        df['method'] = df['method'].replace(regex=OLD_LABELS)
    return df


NS = (400, 600)                                   # sample sizes reported in the paper
TRUE = {'event1': (1, 2, 5), 'event2': (1, 3, 6), 'dropout': (2, 4, 7)}
NAME = {'event1': r'\beta_{1%d}', 'event2': r'\beta_{2%d}', 'dropout': r'\beta_{C%d}'}


def f3(x):
    return '--' if x is None or not np.isfinite(x) else f'{x:.3f}'.replace('-', '$-$')


def table(E, signal, tau, ps, name):
    E = E[(E.signal == signal) & np.isclose(E.tau, tau)]
    L = [r'\begin{tabular}{llrrrrrrcrrrrrcrrrr}', r'\toprule',
         r' & & & \multicolumn{5}{c}{CopCR} & & \multicolumn{5}{c}{CR-GSELO} & & \multicolumn{4}{c}{Oracle}\\',
         r'\cmidrule{4-8}\cmidrule{10-14}\cmidrule{16-19}',
         r'$(n,p)$ & Parameter & True & SelRate & Bias & SE & ASE & CP & & SelRate & Bias & SE & ASE & CP & & Bias & SE & ASE & CP\\',
         r'\midrule']
    for n in NS:
        for p in ps:
            first = True
            for m in ('event1', 'event2', 'dropout'):
                for j in TRUE[m]:
                    cells = []
                    for meth, sel in (('CopCR', True), ('CR-GSELO', True), ('Oracle', False)):
                        x = E[(E.n == n) & (E.p == p) & (E.method == meth) & (E.margin == m) & (E['var'] == j)]
                        if len(x) == 0:
                            cells.append(' & '.join(['--'] * (5 if sel else 4))); continue
                        x = x.iloc[0]
                        v = ([x.SelRate] if sel else []) + [x.Bias, x.SE, x.ASE, x.CP]
                        cells.append(' & '.join(f3(a) for a in v))
                    tv = E[(E.n == n) & (E.p == p) & (E.margin == m) & (E['var'] == j)]['true']
                    lead = (f'$({n},{p})$' if first else '') + f' & ${NAME[m] % j}$ & ' + (f3(tv.iloc[0]) if len(tv) else '--')
                    L.append(lead + ' & ' + ' & & '.join(cells) + r'\\')
                    first = False
            L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    (OUT / name).write_text('\n'.join(L) + '\n')
    print('wrote', OUT / name)


if __name__ == '__main__':
    A = current_labels(pd.read_csv(RES / 'summary' / 'metrics' / 'metrics_estimation.csv'))
    P = current_labels(pd.read_csv(RES / 'summary' / 'largep' / 'largep_estimation.csv'))
    for signal in ('moderate', 'strong'):
        for tau in (0.0, 0.2, 0.5):
            table(A[A.sid.str.startswith('A')], signal, tau, (10, 40), f'tab_est_A_{signal}_tau{tau}.tex')
            table(P, signal, tau, (100, 200), f'tab_est_P_{signal}_tau{tau}.tex')
