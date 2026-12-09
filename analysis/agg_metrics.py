"""Performance measures of the revised simulation section, in the format of
Liu, Wang, Wang and Song (Statistica Sinica 36, 999-1022), extended by margin,
by the split of false positives, and by the CIF error.

Usage:  python3 analysis/agg_metrics.py [root] [outdir] [root_largep] [--tables-only]
        root         project root with scenarios.csv and results/{liu,prop,comp}
        outdir       default <root>/results/summary/metrics
        root_largep  root with the larger-dimension results (results/prop_gamma and
                     results/comp for the cells P01-P24); default root
        --tables-only  rebuild the LaTeX tables from the CSV files already in outdir

Selection, for each margin (event 1, event 2, dropout) and for the joint model
  Pcorr      proportion of replications whose selected support equals the true one
  FP         average number of falsely selected coefficients, split into
             Leak   covariates active in the other part (the dropout covariates for an
                    event margin, the event covariates for the dropout margin), the
                    coordinates that can leak under a misspecified association
             Noise  the remaining falsely selected covariates
             The event part is the sum over the two event margins.
  FN         average number of missed active coefficients
  Size       average number of selected coefficients
  MSE        (b - b0)' Sigma (b - b0) with Sigma_jk = 0.3^|j-k|, summed over margins
CIF prediction
  ISE        integrated squared error of the subject-level CIF on [0, 6], x 10^3
Estimation of each active coefficient (Experiment A, refits with Wald SEs)
  SelRate    proportion of replications selecting the coefficient
  Bias, SE (Monte Carlo SD), ASE (mean Wald SE), CP (95% Wald), over the replications
             that select it, and UCP, the proportion of all replications that select
             it and cover the true value

Methods. CopCR is the proposed method at the true association, CR-GSELO the same
procedure under working independence, Lasso the cause-specific Cox lasso with BIC
refits, MPL the two-margin model of Liu et al. (2026) fitted for each cause, and
Oracle the unpenalized fit on the true supports. MPL has no dropout margin (its
censoring margin combines dropout, the other event and administrative censoring),
only its event part and its CIF error are reported.
Experiment A uses the refits in results/liu for CopCR, CR-GSELO, Oracle, and Full;
the other cells use the selected fits in results/prop and results/prop_gamma.

Outputs (outdir): metrics_selection.csv, metrics_ise.csv, metrics_estimation.csv and
the LaTeX tables tab_sel_<signal>_tau<tau>.tex, tab_ise.tex, tab_est_dropout.tex,
tab_mechanisms.tex, tab_misspecification.tex and tab_largep_<tau>.tex.
"""
import sys, os, glob, numpy as np, pandas as pd

TABLES_ONLY = '--tables-only' in sys.argv
# EBIC criterion of CopCR and CR-GSELO (--crit=EBIC0.25, say) and of MPL (--mpl-crit=...). The
# default EBIC1.00 is the rule of the December 2026 rerun (sparsity grid extended to gamma_P = 0.5,
# chosen by the tuning pilot), whose refits with Wald SEs in results/liu use the EBIC1.00 supports.
CRIT = next((a.split('=', 1)[1] for a in sys.argv if a.startswith('--crit=')), 'EBIC1.00')
LCRIT = next((a.split('=', 1)[1] for a in sys.argv if a.startswith('--mpl-crit=')), 'EBIC1.00')
LIUCRIT = 'EBIC1.00'          # criterion of the supports refitted in results/liu (lsf/rerun/liu.lsf)
argv = [a for a in sys.argv[1:] if a != '--tables-only' and not a.startswith('--crit=')
        and not a.startswith('--mpl-crit=')]
root = argv[0] if len(argv) > 0 else '.'
out = argv[1] if len(argv) > 1 else os.path.join(root, 'results', 'summary', 'metrics')
rootP = argv[2] if len(argv) > 2 else root
os.makedirs(out, exist_ok=True)

# Method labels written by earlier versions of the aggregation scripts.
OLD_LABELS = {r'^(copHCR|copCR)\b': 'CopCR', r'^HDCR\b': 'CR-GSELO', r'^LWWS\b': 'MPL'}


def current_labels(df):
    """Rename the method labels of summaries written by earlier versions of the code."""
    if 'method' in df.columns:
        df['method'] = df['method'].replace(regex=OLD_LABELS)
    return df


MARG = ['event1', 'event2', 'dropout']
EVENTS = ['event1', 'event2']
TRUE = {'event1': {1, 2, 5}, 'event2': {1, 3, 6}, 'dropout': {2, 4, 7}}
LEAK = {'event1': {4, 7}, 'event2': {2, 4, 7}, 'dropout': {1, 3, 5, 6}}


def coefs(signal, p):
    B = np.zeros((3, p))
    if signal == 'moderate':
        B[0, [0, 1, 4]] = [0.50, -0.50, 0.40]
        B[1, [0, 2, 5]] = [-0.50, 0.50, -0.40]
        B[2, [1, 3, 6]] = [0.50, -0.50, 0.40]
    else:
        B[0, [0, 1, 4]] = [1.00, -1.00, 0.80]
        B[1, [0, 2, 5]] = [-1.00, 1.00, -0.80]
        B[2, [1, 3, 6]] = [1.00, -1.00, 0.80]
    return B


def sup(s):
    if not isinstance(s, str) or s.strip() == '':
        return set()
    return {int(float(x)) for x in s.split(';') if x not in ('', 'nan', 'NaN')}


def vec(s, p, nan_to_zero=True):
    if not isinstance(s, str) or s == '':
        return np.zeros(p) if nan_to_zero else np.full(p, np.nan)
    v = np.array([float(x) for x in s.split(';')])
    if v.size != p:
        return np.full(p, np.nan)
    return np.nan_to_num(v, nan=0.0) if nan_to_zero else v


_cache = {}
def load(path_glob):
    if path_glob not in _cache:
        f = sorted(glob.glob(path_glob))
        _cache[path_glob] = (pd.concat([pd.read_csv(x, dtype=str) for x in f], ignore_index=True)
                             if f else None)
    return _cache[path_glob]


def sel_data(kind, r, fit, sid, crit=None):
    """Rows (rep, margin, support, coef, se, status) of one method in one cell."""
    if kind == 'liu':
        d = load(os.path.join(r, 'results', 'liu', f'liu_{sid}_*.csv'))
        if d is None:
            return None
        d = d[d.fit == fit]
    else:
        sub = {'prop': 'prop', 'gamma': 'prop_gamma', 'comp': 'comp'}[kind]
        d = load(os.path.join(r, 'results', sub, f'sel_{fit}_{sid}_*.csv'))
        if d is None:
            return None
        d = d[d.criterion == crit]
    if len(d) == 0:
        return None
    d = d.copy()
    d['rep'] = d.rep.astype(int)
    if 'se' not in d:
        d['se'] = ''
    return d


def per_rep(d, p, signal, margins):
    """One row per admissible replication with the selection measures of each margin."""
    B = coefs(signal, p)
    Sig = 0.3 ** np.abs(np.subtract.outer(np.arange(p), np.arange(p)))
    rows = []
    for rep, g in d.groupby('rep'):
        g = g[g.margin.isin(margins)]
        if len(g) != len(margins) or not (g.status == 'ok').all() or g.margin.nunique() != len(margins):
            continue
        rec = dict(rep=rep)
        for m in margins:
            r = g[g.margin == m].iloc[0]
            S = sup(r.support); act = TRUE[m]; k = MARG.index(m)
            e = vec(r.coef, p) - B[k]
            rec.update({f'{m}|corr': S == act, f'{m}|fp': len(S - act), f'{m}|leak': len((S - act) & LEAK[m]),
                        f'{m}|fn': len(act - S), f'{m}|size': len(S),
                        f'{m}|mse': float(e @ Sig @ e) if np.all(np.isfinite(e)) else np.nan})
        rows.append(rec)
    R = pd.DataFrame(rows)
    if len(R) == 0:
        return R
    for k in ('fp', 'leak', 'fn', 'size', 'mse'):
        R[f'joint|{k}'] = sum(R[f'{m}|{k}'] for m in margins)
    R['joint|corr'] = np.logical_and.reduce([R[f'{m}|corr'] for m in margins])
    R['events|corr'] = R['event1|corr'] & R['event2|corr']
    for k in ('fp', 'leak', 'fn', 'size', 'mse'):
        R[f'events|{k}'] = R[f'event1|{k}'] + R[f'event2|{k}']
    for m in margins + ['joint', 'events']:
        R[f'{m}|noise'] = R[f'{m}|fp'] - R[f'{m}|leak']
    return R


def summarize(R, margins):
    out = []
    n = len(R)
    for m in margins + ['joint', 'events']:
        pc = R[f'{m}|corr'].mean()
        out.append(dict(margin=m, reps=n, Pcorr=pc, Pcorr_se=np.sqrt(pc * (1 - pc) / n),
                        FP=R[f'{m}|fp'].mean(), Leak=R[f'{m}|leak'].mean(), Noise=R[f'{m}|noise'].mean(),
                        FN=R[f'{m}|fn'].mean(), Size=R[f'{m}|size'].mean(),
                        MSE=R[f'{m}|mse'].mean(), MSE_se=R[f'{m}|mse'].std(ddof=1) / np.sqrt(n)))
    return out


def ise_of(kind, r, fit, sid, crit):
    sub = {'prop': 'prop', 'gamma': 'prop_gamma', 'comp': 'comp'}[kind]
    d = load(os.path.join(r, 'results', sub, f'cif_{fit}_{sid}_*.csv'))
    if d is None:
        return {}
    d = d[d.criterion == crit]
    if len(d) == 0:
        return {}
    v = d.groupby('cause').ise.apply(lambda s: s.astype(float).mean() * 1e3)
    return {f'ISE{c}': v.get(str(c), np.nan) for c in (1, 2)}


def methods_of(sc, r):
    """(label, selection source, ISE source); a source is (kind, root, fit, criterion)."""
    exp, sid, tau = sc.exp, sc.sid, sc.tau
    if exp == 'A':
        tf = {0.0: 'PROP_T00', 0.2: 'PROP_T02', 0.5: 'PROP_T05'}[round(float(tau), 1)]
        # the refits with Wald SEs in results/liu use the LIUCRIT supports
        selC = ('liu', r, 'PROP', None) if CRIT == LIUCRIT else ('prop', r, tf, CRIT)
        selH = ('liu', r, 'WI', None) if CRIT == LIUCRIT else ('prop', r, 'PROP_T00', CRIT)
        return [('CopCR', selC, ('prop', r, tf, CRIT)),
                ('CR-GSELO', selH, ('prop', r, 'PROP_T00', CRIT)),
                ('Lasso', ('comp', r, 'CS_LASSO', 'bic'), ('comp', r, 'CS_LASSO', 'bic')),
                ('MPL', ('prop', r, 'LIU2026', LCRIT), ('prop', r, 'LIU2026', LCRIT)),
                ('Oracle', ('liu', r, 'ORACLE', None), None),
                ('Full', ('liu', r, 'FULL', None), None)]
    if exp in ('S', 'H', 'B', 'V'):
        if exp == 'B':
            frank = load(os.path.join(r, 'results', 'prop', f'sel_PROP_FRANK_{sid}_*.csv')) is not None
            cop = 'PROP_FRANK' if frank else 'PROP_ORACLE'
        else:
            cop = 'PROP_TRUE'
        C = CRIT
        M = [('CopCR', ('prop', r, cop, C), ('prop', r, cop, C))]
        if exp == 'B' and cop == 'PROP_FRANK':
            M.append(('CopCR, true family', ('prop', r, 'PROP_ORACLE', C), ('prop', r, 'PROP_ORACLE', C)))
        if sid == 'S07':
            M.append(('CopCR, M = 5', ('prop', r, 'PROP_Q5', C), ('prop', r, 'PROP_Q5', C)))
        return M + [('CR-GSELO', ('prop', r, 'PROP_T00', C), ('prop', r, 'PROP_T00', C)),
                    ('Lasso', ('comp', r, 'CS_LASSO', 'bic'), ('comp', r, 'CS_LASSO', 'bic')),
                    ('MPL', ('prop', r, 'LIU2026', LCRIT), ('prop', r, 'LIU2026', LCRIT))]
    if exp == 'P':
        return [('CopCR', ('gamma', r, 'PROP_TRUE', 'EBIC1.00'), ('gamma', r, 'PROP_TRUE', 'EBIC1.00')),
                ('CR-GSELO', ('gamma', r, 'PROP_T00', 'EBIC1.00'), ('gamma', r, 'PROP_T00', 'EBIC1.00')),
                ('Lasso', ('comp', r, 'CS_LASSO', 'bic'), ('comp', r, 'CS_LASSO', 'bic'))]
    return []


# ----------------------------------------------------------------- compute
def compute():
    S = pd.read_csv(os.path.join(root, 'scenarios.csv'))
    S = S[S.exp.isin(['A', 'S', 'B', 'H', 'V'])]
    if rootP != root or 'P' not in set(S.exp):
        SP = pd.read_csv(os.path.join(rootP, 'scenarios.csv'))
        SP = SP[SP.exp == 'P']
    else:
        SP = S.iloc[0:0]
    cells = [(sc, root) for _, sc in S.iterrows()] + [(sc, rootP) for _, sc in SP.iterrows()]

    sel_rows, ise_rows, est_rows = [], [], []
    for sc, r in cells:
        p = int(sc.p)
        for lab, src, isrc in methods_of(sc, r):
            d = sel_data(src[0], src[1], src[2], sc.sid, src[3])
            if d is None:
                continue
            margins = EVENTS if lab == 'MPL' else MARG
            R = per_rep(d, p, sc.signal, margins)
            if len(R) == 0:
                continue
            for row in summarize(R, margins):
                if lab == 'MPL' and row['margin'] == 'joint':
                    for k in ('Pcorr', 'Pcorr_se', 'FP', 'Leak', 'Noise', 'FN', 'Size', 'MSE', 'MSE_se'):
                        row[k] = np.nan
                sel_rows.append(dict(sid=sc.sid, exp=sc.exp, n=sc.n, p=p, signal=sc.signal, tau=sc.tau,
                                     delta=sc.delta, family=sc.family, method=lab, **row))
            if isrc is not None:
                ise_rows.append(dict(sid=sc.sid, exp=sc.exp, n=sc.n, p=p, signal=sc.signal, tau=sc.tau,
                                     method=lab, **ise_of(isrc[0], isrc[1], isrc[2], sc.sid, isrc[3])))
            # estimation of the active coefficients from the refits with Wald SEs
            if src[0] == 'liu' and lab in ('CopCR', 'CR-GSELO', 'Oracle'):
                B = coefs(sc.signal, p)
                ok = d.groupby('rep').status.apply(lambda s: (s == 'ok').all() and len(s) == 3)
                dd = d[d.rep.isin(ok.index[ok.values])]
                for k, m in enumerate(MARG):
                    gm = dd[dd.margin == m].sort_values('rep')
                    Bh = np.array([vec(c, p) for c in gm.coef])
                    SE = np.array([vec(s, p, nan_to_zero=False) for s in gm.se])
                    for j in np.flatnonzero(B[k]):
                        b0 = B[k, j]; est = Bh[:, j]; se = SE[:, j]; s = est != 0
                        cov = np.where(s & np.isfinite(se), np.abs(est - b0) <= 1.959964 * se, False)
                        est_rows.append(dict(sid=sc.sid, n=sc.n, p=p, signal=sc.signal, tau=sc.tau, method=lab,
                                             margin=m, var=j + 1, true=b0, reps=len(est), SelRate=s.mean(),
                                             Bias=(est[s] - b0).mean() if s.any() else np.nan,
                                             SE=est[s].std(ddof=1) if s.sum() > 1 else np.nan,
                                             ASE=np.nanmean(se[s]) if s.any() else np.nan,
                                             CP=cov[s].mean() if s.any() else np.nan, UCP=cov.mean()))

    SEL = pd.DataFrame(sel_rows); ISE = pd.DataFrame(ise_rows); EST = pd.DataFrame(est_rows)
    SEL.to_csv(os.path.join(out, 'metrics_selection.csv'), index=False)
    ISE.to_csv(os.path.join(out, 'metrics_ise.csv'), index=False)
    EST.to_csv(os.path.join(out, 'metrics_estimation.csv'), index=False)
    print(f'selection rows {len(SEL)}, ISE rows {len(ISE)}, estimation rows {len(EST)}')
    return SEL, ISE, EST


if TABLES_ONLY:
    SEL = current_labels(pd.read_csv(os.path.join(out, 'metrics_selection.csv')))
    ISE = current_labels(pd.read_csv(os.path.join(out, 'metrics_ise.csv')))
    EST = current_labels(pd.read_csv(os.path.join(out, 'metrics_estimation.csv')))
else:
    SEL, ISE, EST = compute()


# ----------------------------------------------------------------- LaTeX
def f3(x):
    return '--' if x is None or not np.isfinite(x) else f'{x:.3f}'.replace('-', '$-$')


def f2(x):
    return '--' if x is None or not np.isfinite(x) else f'{x:.2f}'.replace('-', '$-$')


def get(df, **kw):
    m = np.ones(len(df), bool)
    for k, v in kw.items():
        m &= (df[k] == v).values
    return df[m]


def write(name, lines):
    with open(os.path.join(out, name), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


def part_cells(x_ev, x_d, mse=True, sel=True):
    """Pcorr, Leak, Noise, FN (and MSE) for the event part and for the dropout part.
    With sel=False (Oracle, which uses the true supports, and Full, which includes all
    covariates) only the MSE is shown."""
    out = []
    for x in (x_ev, x_d):
        if x is None or len(x) == 0 or not np.isfinite(x.iloc[0].Pcorr):
            out += ['--'] * (5 if mse else 4)
            continue
        x = x.iloc[0]
        out += ([f3(x.Pcorr), f2(x.Leak), f2(x.Noise), f2(x.FN)] if sel else ['--'] * 4) + \
               ([f3(x.MSE)] if mse else [])
    return out


def tab_sel(signal, tau, ns=(400, 600), ps=(10, 40), suffix='', joint=False):
    meths = ['Full', 'Lasso', 'MPL', 'CR-GSELO', 'CopCR', 'Oracle']
    jc, jh, jr = ('cr', r' & & Joint', r' & & ') if joint else ('', '', '')
    L = [r'\begin{tabular}{llrrrrrcrrrrr' + jc + '}', r'\toprule',
         r' & & \multicolumn{5}{c}{Event part} & & \multicolumn{5}{c}{Dropout part}' + jr + r'\\',
         r'\cmidrule{3-7}\cmidrule{9-13}',
         r' & & & \multicolumn{2}{c}{FP} & & & & & \multicolumn{2}{c}{FP} & & ' + jr + r'\\',
         r'\cmidrule{4-5}\cmidrule{10-11}',
         r'$(n,p)$ & Method & Pcorr & Leak & Noise & FN & MSE & & Pcorr & Leak & Noise & FN & MSE' + jh + r'\\',
         r'\midrule']
    A = SEL[(SEL.exp == 'A') & (SEL.signal == signal) & (SEL.tau == tau)]
    for n in ns:
        for p in ps:
            for i, meth in enumerate(meths):
                c = part_cells(get(A, n=n, p=p, method=meth, margin='events'),
                               get(A, n=n, p=p, method=meth, margin='dropout'), sel=(meth not in ('Oracle', 'Full')))
                row = (f'$({n},{p})$' if i == 0 else '') + f' & {meth} & ' + ' & '.join(c[:5]) + ' & & ' + \
                    ' & '.join(c[5:])
                if joint:
                    x = get(A, n=n, p=p, method=meth, margin='joint')
                    row += ' & & ' + ('--' if meth in ('Oracle', 'Full') or len(x) == 0 else f3(x.iloc[0].Pcorr))
                L.append(row + r'\\')
            L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    write(f'tab_sel_{signal}_tau{tau}{suffix}.tex', L)


def tab_ise(signal='moderate', ns=(400, 600), ps=(10, 40), taus=(0.2, 0.5), suffix=''):
    meths = ['Lasso', 'MPL', 'CR-GSELO', 'CopCR']
    k = len(taus)
    cols = 'll' + 'crr' * k
    head = ' & ' + ''.join(r' & & \multicolumn{2}{c}{$\tau_0=' + f'{t:g}' + r'$}' for t in taus) + r'\\'
    rules = ''.join(r'\cmidrule{%d-%d}' % (4 + 3 * i, 5 + 3 * i) for i in range(k))
    L = [r'\begin{tabular}{' + cols + '}', r'\toprule', head, rules,
         r'$(n,p)$ & Method' + ' & & Cause 1 & Cause 2' * k + r'\\', r'\midrule']
    A = ISE[(ISE.exp == 'A') & (ISE.signal == signal)]
    for n in ns:
        for p in ps:
            for i, meth in enumerate(meths):
                cells = []
                for t in taus:
                    x = get(A, n=n, p=p, tau=t, method=meth)
                    cells += ['', f2(x.iloc[0].ISE1), f2(x.iloc[0].ISE2)] if len(x) else ['', '--', '--']
                L.append((f'$({n},{p})$' if i == 0 else '') + f' & {meth} & ' + ' & '.join(cells) + r'\\')
            L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    write(f'tab_ise_{signal}{suffix}.tex', L)


def tab_est(signal='moderate', tau=0.5, ns=(400, 600), ps=(10, 40), margins=('dropout',), name='tab_est_dropout.tex',
            selrate=False):
    meths = ['CopCR', 'CR-GSELO', 'Oracle']
    names = {('event1', 1): r'$\beta_{11}$', ('event1', 2): r'$\beta_{12}$', ('event1', 5): r'$\beta_{15}$',
             ('event2', 1): r'$\beta_{21}$', ('event2', 3): r'$\beta_{23}$', ('event2', 6): r'$\beta_{26}$',
             ('dropout', 2): r'$\beta_{C2}$', ('dropout', 4): r'$\beta_{C4}$', ('dropout', 7): r'$\beta_{C7}$'}
    extra = 'r' if selrate else ''
    L = [r'\begin{tabular}{llr' + extra + 'rrrr' * 3 + '}', r'\toprule',
         r' & & ' + ('& ' if selrate else '') + '& ' + ' & '.join(r'\multicolumn{4}{c}{' + m + '}' for m in meths) + r'\\']
    o = 4 if selrate else 3
    L.append(''.join(r'\cmidrule{%d-%d}' % (o + 1 + 4 * k, o + 4 + 4 * k) for k in range(3)))
    L += [r'$(n,p)$ & Parameter & True & ' + ('SelRate & ' if selrate else '') + ' & '.join(['Bias & SE & ASE & CP'] * 3) + r'\\',
          r'\midrule']
    E = EST[(EST.signal == signal) & (EST.tau == tau)]
    for n in ns:
        for p in ps:
            first = True
            for m in margins:
                for j in sorted(TRUE[m]):
                    cells = []
                    for meth in meths:
                        x = get(E, n=n, p=p, method=meth, var=j, margin=m)
                        cells += ([f3(x.iloc[0].Bias), f3(x.iloc[0].SE), f3(x.iloc[0].ASE), f3(x.iloc[0].CP)]
                                  if len(x) else ['--'] * 4)
                    c0 = get(E, n=n, p=p, method='CopCR', var=j, margin=m)
                    lead = [f3(c0.iloc[0].true) if len(c0) else '--'] + ([f3(c0.iloc[0].SelRate) if len(c0) else '--'] if selrate else [])
                    L.append((f'$({n},{p})$' if first else '') + f' & {names[(m, j)]} & ' + ' & '.join(lead + cells) + r'\\')
                    first = False
            L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    write(name, L)


MECH = [('A15', 'Reference'), ('S01', r'Dropout 10\%'), ('S02', r'Dropout 35\%'),
        ('S03', r'Staggered entry, 15\%'), ('S04', r'Staggered entry, 30\%'), ('S05', r'$\tau_0=-0.3$'),
        ('S06', 'Rare second event')]
MISSPEC = [('S07', r'Weibull, $M=3$'), ('B01', 'Clayton'), ('B02', 'Gumbel--Hougaard'),
           ('B03', r'$\delta=0.5$, $\tau_0=0.2$'), ('B04', r'$\delta=1$, $\tau_0=0.2$'),
           ('V01', r'$\delta=0.5$, $\tau_0=0.5$'), ('V02', r'$\delta=1$, $\tau_0=0.5$')]
NS = (400, 600)                  # sample sizes reported in the paper


def tab_mech(settings, name, base=('CR-GSELO', 'Lasso', 'MPL'), mse=False):
    settings = [(sid, lab) for sid, lab in settings if sid in set(SEL.sid)]   # cells with results
    k = 5 if mse else 4                                                       # columns per part
    mh = ' & MSE' if mse else ''
    L = [r'\begin{tabular}{ll' + 'r' * k + 'c' + 'r' * k + 'crr}', r'\toprule',
         r' & & \multicolumn{%d}{c}{Event part} & & \multicolumn{%d}{c}{Dropout part} & & \multicolumn{2}{c}{ISE ($\times10^3$)}\\' % (k, k),
         r'\cmidrule{3-%d}\cmidrule{%d-%d}\cmidrule{%d-%d}' % (2 + k, 4 + k, 3 + 2 * k, 5 + 2 * k, 6 + 2 * k),
         r' & & & \multicolumn{2}{c}{FP} & & ' + ('& ' if mse else '') + r'& & \multicolumn{2}{c}{FP} & & ' + ('& ' if mse else '') + r'& & \\',
         r'\cmidrule{4-5}\cmidrule{%d-%d}' % (5 + k, 6 + k),
         r'Setting & Method & Pcorr & Leak & Noise & FN' + mh + r' & & Pcorr & Leak & Noise & FN' + mh + r' & & Cause 1 & Cause 2\\', r'\midrule']
    for sid, lab in settings:
        # the supplementary tables (mse=True) also give CopCR with the data-generating copula family
        meths = ['CopCR'] + (['CopCR, M = 5'] if sid == 'S07' else []) + \
            (['CopCR, true family'] if mse else []) + list(base)
        first = True
        for meth in meths:
            x = SEL[(SEL.sid == sid) & (SEL.method == meth)]
            if len(x) == 0:
                continue
            c = part_cells(x[x.margin == 'events'], x[x.margin == 'dropout'], mse=mse)
            z = ISE[(ISE.sid == sid) & (ISE.method == meth)]
            i1, i2 = (z.iloc[0].ISE1, z.iloc[0].ISE2) if len(z) else (np.nan, np.nan)
            mlab = meth.replace('M = 5', '$M=5$')
            L.append((lab if first else '') + f' & {mlab} & ' + ' & '.join(c[:k]) + ' & & ' + ' & '.join(c[k:]) +
                     f' & & {f2(i1)} & {f2(i2)}' + r'\\')
            first = False
        L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    write(name, L)


def tab_largep(tau=0.5, ns=(400, 600), ps=(100, 200), suffix='', joint=False):
    meths = ['Lasso', 'CR-GSELO', 'CopCR']
    jc, jh, jr = ('cr', r' & & Joint', r' & & ') if joint else ('', '', '')
    L = [r'\begin{tabular}{lllrrrrrcrrrrrcr' + jc + '}', r'\toprule',
         r' & & & \multicolumn{5}{c}{Event part} & & \multicolumn{5}{c}{Dropout part} & & ' + jr + r'\\',
         r'\cmidrule{4-8}\cmidrule{10-14}',
         r' & & & & \multicolumn{2}{c}{FP} & & & & & \multicolumn{2}{c}{FP} & & & & ' + jr + r'\\',
         r'\cmidrule{5-6}\cmidrule{11-12}',
         r'Signal & $(n,p)$ & Method & Pcorr & Leak & Noise & FN & MSE & & Pcorr & Leak & Noise & FN & MSE & & ISE' +
         jh + r'\\',
         r'\midrule']
    P = SEL[(SEL.exp == 'P') & (SEL.tau == tau)]
    Z = ISE[(ISE.exp == 'P') & (ISE.tau == tau)]
    for signal in ('moderate', 'strong'):
        firstS = True
        for n in ns:
            for p in ps:
                for i, meth in enumerate(meths):
                    c = part_cells(get(P, signal=signal, n=n, p=p, method=meth, margin='events'),
                                   get(P, signal=signal, n=n, p=p, method=meth, margin='dropout'))
                    z = get(Z, signal=signal, n=n, p=p, method=meth)
                    ise = z.iloc[0].ISE1 + z.iloc[0].ISE2 if len(z) else np.nan
                    row = (signal.capitalize() if firstS else '') + ' & ' + (f'$({n},{p})$' if i == 0 else '') + \
                        f' & {meth} & ' + ' & '.join(c[:5]) + ' & & ' + ' & '.join(c[5:]) + f' & & {f2(ise)}'
                    if joint:
                        x = get(P, signal=signal, n=n, p=p, method=meth, margin='joint')
                        row += ' & & ' + (f3(x.iloc[0].Pcorr) if len(x) else '--')
                    L.append(row + r'\\')
                    firstS = False
                L.append(r'\addlinespace')
    L[-1] = r'\bottomrule'
    L.append(r'\end{tabular}')
    write(f'tab_largep_{tau}{suffix}.tex', L)


# main text
tab_sel('moderate', 0.5)
tab_est()
tab_mech(MECH + MISSPEC, 'tab_mech_main.tex', base=('CR-GSELO',))
tab_largep(0.5)
# Supplementary Materials
for sg in ('moderate', 'strong'):
    for t in (0.0, 0.2, 0.5):
        tab_sel(sg, t, ns=NS, suffix='_supp', joint=True)
    tab_ise(sg, ns=NS, taus=(0.0, 0.2, 0.5), suffix='_supp')
tab_est(ns=NS, margins=tuple(MARG), name='tab_est_all_supp.tex', selrate=True)
tab_mech(MECH, 'tab_mechanisms_supp.tex', mse=True)
tab_mech(MISSPEC, 'tab_misspecification_supp.tex', mse=True)
for t in (0.0, 0.2, 0.5):
    tab_largep(t, ns=NS, suffix='_supp', joint=True)
print('tables written to', out)
