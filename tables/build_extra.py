"""Web Tables of the baseline scenarios with additional comparators: margin-specific Pcorr (event 1,
event 2, dropout) and the CIF error of CopCR, CR-GSELO, CopCR treating administrative censoring as
dropout (CopCR*), and the cause-specific lasso tuned by BIC, CV-min or CV-1se, together with the
CIF error of the Fine--Gray lasso. Each entry averages the eight scenario means (n in {400, 600},
p in {10, 40}, two signal levels) at one value of tau0.

Usage:  python3 tables/build_extra.py [root] [outdir]
        root    project root with scenarios.csv and results/{prop,comp} (default .)
        outdir  default <root>/output/tables
Outputs: tab_supp_A_pcorr_extra.tex, tab_supp_A_cif.tex and extra_comparators.csv.
The EBIC criterion of the proposed fits is EBIC1.00 (the rule chosen in the tuning pilot).
"""
import sys, os, glob
import numpy as np, pandas as pd

root = sys.argv[1] if len(sys.argv) > 1 else '.'
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, 'output', 'tables')
os.makedirs(out, exist_ok=True)
CRIT = 'EBIC1.00'
TRUE = {'event1': {1, 2, 5}, 'event2': {1, 3, 6}, 'dropout': {2, 4, 7}}
MARG = ['event1', 'event2', 'dropout']
TAUS = (0.0, 0.2, 0.5)

sc = pd.read_csv(os.path.join(root, 'scenarios.csv'))
A = sc[(sc.exp == 'A') & (sc.n <= 600)].copy()


def load(sub, pat):
    f = sorted(glob.glob(os.path.join(root, 'results', sub, pat)))
    return pd.concat([pd.read_csv(x, dtype=str) for x in f], ignore_index=True) if f else None


def sup(s):
    if not isinstance(s, str) or s.strip() == '':
        return set()
    return {int(float(x)) for x in s.split(';') if x not in ('', 'nan', 'NaN')}


def tf(tau):
    return {0.0: 'PROP_T00', 0.2: 'PROP_T02', 0.5: 'PROP_T05'}[round(float(tau), 1)]


def methods(tau):
    """label, (subdirectory, fit, criterion), has a dropout margin"""
    return [('CopCR', ('prop', tf(tau), CRIT), True),
            ('CR-GSELO ($\\tau=0$)', ('prop', 'PROP_T00', CRIT), True),
            ('CopCR$^\\ast$', ('prop', 'PROP_LUMP', CRIT), True),
            ('Cause-specific lasso, BIC', ('comp', 'CS_LASSO', 'bic'), True),
            ('Cause-specific lasso, CV-min', ('comp', 'CS_LASSO', 'cv_min'), True),
            ('Cause-specific lasso, CV-1se', ('comp', 'CS_LASSO', 'cv_1se'), True),
            ('Fine--Gray lasso, CV-min', ('comp', 'FG_LASSO', 'cv_min'), False),
            ('Fine--Gray lasso, CV-1se', ('comp', 'FG_LASSO', 'cv_1se'), False)]


def pcorr(sub, fit, crit, sid):
    d = load(sub, f'sel_{fit}_{sid}_*.csv')
    if d is None:
        return None
    d = d[d.criterion == crit]
    rows = []
    for rep, g in d.groupby('rep'):
        if len(g) != 3 or g.margin.nunique() != 3 or not (g.status == 'ok').all():
            continue
        rows.append({m: sup(g[g.margin == m].support.iloc[0]) == TRUE[m] for m in MARG})
    R = pd.DataFrame(rows)
    return R.mean() if len(R) else None


def ise(sub, fit, crit, sid):
    d = load(sub, f'cif_{fit}_{sid}_*.csv')
    if d is None:
        return None
    d = d[d.criterion == crit].copy()
    d['ise'] = d.ise.astype(float) * 1e3
    return d.pivot_table(index='rep', columns='cause', values='ise')


rows = []
for _, c in A.iterrows():
    tau = round(float(c.tau), 1)
    base = ise('prop', tf(tau), CRIT, c.sid)
    for lab, (sub, fit, crit), has_d in methods(tau):
        r = dict(sid=c.sid, n=c.n, p=c.p, signal=c.signal, tau=tau, method=lab)
        if has_d:
            pc = pcorr(sub, fit, crit, c.sid)
            if pc is not None:
                r.update({f'P_{m}': pc[m] for m in MARG})
        I = ise(sub, fit, crit, c.sid)
        if I is not None:
            J = I.join(base, how='inner', rsuffix='_cop')
            for k in ('1', '2'):
                r[f'ISE{k}'] = I[k].mean()
                dif = J[k] - J[k + '_cop']
                r[f'D{k}'] = dif.mean()
                r[f'D{k}_se'] = dif.std(ddof=1) / np.sqrt(len(dif))
                r[f'ISE{k}_se'] = I[k].std(ddof=1) / np.sqrt(len(I))
        rows.append(r)
D = pd.DataFrame(rows)
D.to_csv(os.path.join(out, 'extra_comparators.csv'), index=False)

g = D.groupby(['tau', 'method'], sort=False)
avg = g.mean(numeric_only=True)
cnt = g.size()
assert (cnt == 8).all(), cnt
# Monte Carlo standard error of an average of eight independent scenario means
se8 = g.agg({c: lambda s: np.sqrt((s ** 2).sum()) / len(s) for c in ('ISE1_se', 'ISE2_se', 'D1_se', 'D2_se')})
print('largest MC SE of the means and differences by method')
print(se8.groupby(level='method', sort=False).max().round(3).to_string())

labs = [m[0] for m in methods(0.0)]
f3 = lambda x: '--' if pd.isna(x) else f'{x:.3f}'
f2 = lambda x: '--' if pd.isna(x) else f'{x:.2f}'.replace('-', '$-$')

L = [r'\begin{tabular}{lrrrrrrrrr}', r'\toprule',
     r' & \multicolumn{3}{c}{$\tau_0=0$} & \multicolumn{3}{c}{$\tau_0=0.2$} & \multicolumn{3}{c}{$\tau_0=0.5$}\\',
     r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}',
     r'Method & E1 & E2 & D & E1 & E2 & D & E1 & E2 & D\\', r'\midrule']
for lab in labs[:6]:
    cells = []
    for t in TAUS:
        x = avg.loc[(t, lab)]
        cells += [f3(x.P_event1), f3(x.P_event2), f3(x.P_dropout)]
    L.append(lab + ' & ' + ' & '.join(cells) + r'\\')
L += [r'\bottomrule', r'\end{tabular}']
open(os.path.join(out, 'tab_supp_A_pcorr_extra.tex'), 'w').write('\n'.join(L) + '\n')

L = [r'\begin{tabular}{lrrrrrr}', r'\toprule',
     r' & \multicolumn{2}{c}{$\tau_0=0$} & \multicolumn{2}{c}{$\tau_0=0.2$} & \multicolumn{2}{c}{$\tau_0=0.5$}\\',
     r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}',
     r'Method & Cause 1 & Cause 2 & Cause 1 & Cause 2 & Cause 1 & Cause 2\\', r'\midrule']
for i, lab in enumerate(labs):
    cells = []
    for t in TAUS:
        x = avg.loc[(t, lab)]
        for k in ('1', '2'):
            cells.append(f2(x[f'ISE{k}']) if i == 0 else f'{f2(x[f"ISE{k}"])} ({f2(x[f"D{k}"])})')
    L.append(lab + ' & ' + ' & '.join(cells) + r'\\')
L += [r'\bottomrule', r'\end{tabular}']
open(os.path.join(out, 'tab_supp_A_cif.tex'), 'w').write('\n'.join(L) + '\n')
print(avg[['P_event1', 'P_event2', 'P_dropout', 'ISE1', 'ISE2', 'D1', 'D2']].round(3).to_string())
