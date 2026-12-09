"""Patients without an observed event in the TCGA-LUAD cohort, by censoring type.

Usage: python censor_compare.py
Reads data/clinical.csv and data/LUAD_clinicalMatrix.tsv through prep.prepare (see README) and
compares the records classified as dropout and as administrative censoring, with the records of
unknown censoring type shown alongside:
  out/censor_compare.csv           baseline characteristics, follow-up times, SMDs, and P-values
  out/tab_supp_censor_compare.tex  Web Table of the comparison
  out/figure_tcga_followup.pdf     empirical distribution functions of the follow-up times
Age is in years, the binary characteristics are the covariates of the analysis, and the
follow-up time is the common recorded censoring time of overall survival and PFS (months).
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats

_H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _H)
from prep import prepare, LEG as LEG_PATH

OUT = os.path.join(_H, 'out'); os.makedirs(OUT, exist_ok=True)
VARS = [('age', 'Age (years)'), ('male', 'Male'), ('stage2', 'Stage II'), ('stage34', 'Stage III--IV'),
        ('nodepos', 'Node positive'), ('t34', 'T3--T4')]


def cohort():
    """All 474 records with complete covariates and a known or unknown censoring type."""
    a = prepare('unknown_as_admin'); x = prepare('exclude_unknown')
    known = set(x['id'])
    typ = np.where(a['e1'] == 1, 'pfs', np.where(a['e2'] == 1, 'death', np.where(a['dr'] == 1, 'dropout', 'admin')))
    typ = np.where((typ == 'admin') & ~np.isin(a['id'], list(known)), 'unknown', typ)
    Z = a['Z']
    return pd.DataFrame(dict(id=a['id'], type=typ, Y=a['Y'], age=10 * Z[:, 0], male=Z[:, 1], stage2=Z[:, 2],
                             stage34=Z[:, 3], nodepos=Z[:, 4], t34=Z[:, 5]))


def legacy_fields(ids):
    """Year of diagnosis and the approximate time from the last contact to the completion of the most
    recent clinical form in the legacy TCGA clinical data (diagnosis placed at mid-year)."""
    from prep import LEG
    l = pd.read_csv(LEG, sep='\t', dtype=str)
    l['fd'] = pd.to_datetime(l.form_completion_date, errors='coerce', format='mixed')
    g = l.groupby('_PATIENT')
    per = pd.DataFrame({'form': g.fd.max(),
                        'dxyear': g.year_of_initial_pathologic_diagnosis.apply(lambda s: pd.to_numeric(s, errors='coerce').max())})
    return per.reindex(ids)


def smd(x, y, binary):
    if binary:
        p, q = x.mean(), y.mean(); s = np.sqrt((p * (1 - p) + q * (1 - q)) / 2)
    else:
        s = np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2)
    return (x.mean() - y.mean()) / s if s > 0 else np.nan


def main():
    D = cohort()
    L = legacy_fields(D.id.to_numpy())
    D['dxyear'] = L.dxyear.to_numpy()
    fy = (L.form.dt.year + (L.form.dt.dayofyear - 1) / 365.25).to_numpy()
    D['gap'] = fy - (D.dxyear + 0.5) - D.Y / 12
    g = {t: D[D.type == t] for t in ('dropout', 'admin', 'unknown')}
    print('records:', D.type.value_counts().to_dict())
    rows = []
    for v, lab in VARS:
        b = v != 'age'
        d, a, u = (g[t][v].to_numpy() for t in ('dropout', 'admin', 'unknown'))
        if b:
            tab = [[d.sum(), len(d) - d.sum()], [a.sum(), len(a) - a.sum()]]
            pv = stats.fisher_exact(tab)[1]
        else:
            pv = stats.mannwhitneyu(d, a, alternative='two-sided').pvalue
        rows.append(dict(var=v, label=lab, binary=b, dropout=d, admin=a, unknown=u, smd=smd(d, a, b), p=pv))
    d, a, u = (g[t]['Y'].to_numpy() for t in ('dropout', 'admin', 'unknown'))
    fu = dict(var='followup', label='Follow-up (months)', binary=False, dropout=d, admin=a, unknown=u,
              smd=smd(d, a, False), p=stats.mannwhitneyu(d, a, alternative='two-sided').pvalue,
              ks=stats.ks_2samp(d, a).pvalue)
    rows.append(fu)
    for v, lab in (('dxyear', 'Year of diagnosis'), ('gap', 'Last contact to form completion (years)')):
        d, a, u = (g[t][v].dropna().to_numpy() for t in ('dropout', 'admin', 'unknown'))
        rows.append(dict(var=v, label=lab, binary=False, dropout=d, admin=a, unknown=u, smd=smd(d, a, False),
                         p=stats.mannwhitneyu(d, a, alternative='two-sided').pvalue))
    print(f"n with legacy fields: dxyear {[len(r['unknown']) for r in rows[-2:]]} (unknown group)")

    def num(v):
        t = f'{v:.1f}'
        return '0.0' if t == '-0.0' else (t.replace('-', '$-$') if v < 0 else t)

    def cell(x, b, med=False):
        if b:
            return f'{int(x.sum())} ({100 * x.mean():.0f})'
        if med:
            q1, q2, q3 = np.percentile(x, [25, 50, 75])
            if np.all(x == np.round(x)):
                return f'{q2:.0f} ({q1:.0f}, {q3:.0f})'
            return f'{num(q2)} ({num(q1)}, {num(q3)})'
        return f'{x.mean():.1f} ({x.std(ddof=1):.1f})'

    csv = []
    for r in rows:
        med = r['var'] in ('followup', 'dxyear', 'gap')
        csv.append(dict(characteristic=r['label'], summary='median (IQR)' if med else ('n (%)' if r['binary'] else 'mean (SD)'),
                        dropout=cell(r['dropout'], r['binary'], med), admin=cell(r['admin'], r['binary'], med),
                        unknown=cell(r['unknown'], r['binary'], med), smd=round(r['smd'], 3), p=r['p']))
    pd.DataFrame(csv).to_csv(os.path.join(OUT, 'censor_compare.csv'), index=False)
    fmtp = lambda p: '$<$0.001' if p < 0.001 else f'{p:.3f}'
    fmts = lambda x: ('$-$' if x < 0 else '') + f'{abs(x):.2f}'
    nd, na, nu = (len(g[t]) for t in ('dropout', 'admin', 'unknown'))
    kstxt = '$P<0.001$' if fu['ks'] < 0.001 else f"$P={fu['ks']:.3f}$"
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
         r'\caption{Baseline characteristics and follow-up times of the patients without an observed event in the lung '
         r'adenocarcinoma cohort, by censoring type.}\label{tab:supp-censor}',
         r'\begin{tabular}{lrrrrr}', r'\toprule',
         r' & Dropout & Administrative & & & Unknown\\',
         rf'Characteristic & ($n={nd}$) & ($n={na}$) & SMD & $P$-value & ($n={nu}$)\\', r'\midrule']
    for r in rows:
        med = r['var'] in ('followup', 'dxyear', 'gap')
        lab = r['label'] + (', median (IQR)' if med else (r', $n$ (\%)' if r['binary'] else ', mean (SD)'))
        L.append(f"{lab} & {cell(r['dropout'], r['binary'], med)} & {cell(r['admin'], r['binary'], med)} & "
                 f"{fmts(r['smd'])} & {fmtp(r['p'])} & {cell(r['unknown'], r['binary'], med)}\\\\")
    L += [r'\bottomrule', r'\end{tabular}',
          r'\par\smallskip{\footnotesize SMD, standardized mean difference between dropout and administrative censoring. '
          r'$P$-values compare dropout with administrative censoring by the Wilcoxon rank-sum test for age, follow-up time, '
          r"and the other continuous characteristics and by Fisher's exact test for the binary characteristics. The follow-up time is the recorded censoring time. "
          r"The time from the last contact to the completion of the most recent clinical form in the legacy TCGA clinical data is approximate, because only the year of diagnosis is available and diagnosis was placed at mid-year. "
          rf"The Kolmogorov--Smirnov test comparing the follow-up distributions gave {kstxt}.\par}}", r'\end{table}']
    open(os.path.join(OUT, 'tab_supp_censor_compare.tex'), 'w').write('\n'.join(L) + '\n')

    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': ['cmr10', 'STIXGeneral'], 'mathtext.fontset': 'cm',
                         'axes.formatter.use_mathtext': True, 'font.size': 8.5, 'axes.linewidth': 0.6,
                         'pdf.fonttype': 42})
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6))
    style = {'dropout': ('#d95f02', '-', f'Dropout ($n={nd}$)'), 'admin': ('#08519c', '-', f'Administrative ($n={na}$)'),
             'unknown': ('0.45', '--', f'Unknown ($n={nu}$)')}
    for k, (v, xl) in enumerate((('Y', 'Follow-up time (months)'), ('gap', 'Last contact to form completion (years)'))):
        ax = axs[k]
        for t, (col, ls, lab) in style.items():
            y = np.sort(g[t][v].dropna().to_numpy()); F = np.arange(1, len(y) + 1) / len(y)
            x0 = min(0.0, y[0])
            ax.step(np.concatenate([[x0], y]), np.concatenate([[0], F]), where='post', color=col, ls=ls, lw=1.1, label=lab)
        ax.set_xlabel(xl); ax.set_ylabel('Empirical distribution function' if k == 0 else '')
        ax.set_ylim(0, 1.02)
        if v == 'Y':
            ax.set_xlim(left=0)
        ax.set_title('(a)' if k == 0 else '(b)', fontsize=8.5, loc='left')
        ax.grid(color='0.92', lw=0.5); ax.spines[['top', 'right']].set_visible(False)
    axs[1].legend(frameon=False, fontsize=7.5, loc='lower right')
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'figure_tcga_followup.pdf')); plt.close(fig)
    import json
    l = pd.read_csv(LEG_PATH, sep='\t', dtype=str)
    l['lf'] = l.lost_follow_up.fillna('').str.strip().str.upper()
    gl = l.groupby('_PATIENT')
    cens = D[D.type.isin(['dropout', 'admin', 'unknown'])]
    lfset = gl.lf.apply(lambda s: tuple(sorted(set(x for x in s if x)))).reindex(cens.id)
    dlf = gl.days_to_last_followup.apply(lambda s: pd.to_numeric(s, errors='coerce').max()).reindex(cens.id) / 30.4375
    vit = gl.vital_status.apply(lambda s: tuple(sorted(set(s.dropna())))).reindex(cens.id)
    L2 = legacy_fields(cens.id.to_numpy())
    chk = dict(
        n=cens.type.value_counts().to_dict(),
        indicator_conflicts=int(sum(len(v) > 1 for v in lfset)),
        agree_1month=int((np.abs(cens.Y.to_numpy() - dlf.to_numpy()) <= 1).sum()),
        max_diff_months=float(np.nanmax(np.abs(cens.Y.to_numpy() - dlf.to_numpy()))),
        all_living=bool(all(v == ('LIVING',) for v in vit)),
        form_year_range={t: [int(L2.form[(cens.type == t).to_numpy()].dt.year.min()), int(L2.form[(cens.type == t).to_numpy()].dt.year.max())]
                         for t in ('dropout', 'admin', 'unknown')},
        form_year_median={t: float(L2.form[(cens.type == t).to_numpy()].dt.year.median()) for t in ('dropout', 'admin', 'unknown')},
        gap_median={t: float(np.nanmedian(g[t]['gap'])) for t in ('dropout', 'admin', 'unknown')},
        followup_median={t: float(np.median(g[t]['Y'])) for t in ('dropout', 'admin', 'unknown')},
        ks_p=float(fu['ks']))
    json.dump(chk, open(os.path.join(OUT, 'censor_checks.json'), 'w'), indent=1)
    print(json.dumps(chk, indent=1))
    print(pd.DataFrame(csv).to_string(index=False))
    print(f"Kolmogorov-Smirnov P = {fu['ks']:.4f}")


if __name__ == '__main__':
    main()
