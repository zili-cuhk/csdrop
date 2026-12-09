"""Web Tables of the tuning rule.
  tab_supp_pilot.tex     the pilot of lsf/pilot.lsf (replications 1001-1100), from results/pilot/pilot_summary.csv
                         of R/pilot_eval.R, for two starts and the minimum-EBIC candidate
  tab_tuning_summary.tex the EBIC coefficient on the 500 replications of the baseline scenarios, from the
                         metrics of analysis/agg_metrics.py run with --crit=BIC, EBIC0.25, EBIC0.50 and the
                         default EBIC1.00 (results/summary/metrics_<crit>/ and results/summary/metrics/)
Reads from results/ (or from the directory in CSDROP_RESULTS) and writes to output/tables/.
Usage: python3 tables/build_tuning.py
"""
import os, pathlib as _pl
import pandas as pd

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


def write(name, lines):
    (OUT / name).write_text('\n'.join(lines) + '\n')
    print('wrote', OUT / name)


def pilot():
    f = RES / 'pilot' / 'pilot_summary.csv'
    if not f.exists():
        print('skipped tab_supp_pilot.tex (no', f, ')'); return
    A = pd.read_csv(f, dtype={'gamma': str})
    A = A[(A.starts == 2) & (A.delta == 0)]
    n10, n40 = (int(A[A.p == p].reps.iloc[0]) for p in (10, 40))
    lab = {'0': '0 (BIC)', '0.25': '0.25', '0.5': '0.5', '1': '1', 'cc': r'$\gamma_{\mathrm{CC}}$'}
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{3pt}',
         r'\caption{Tuning pilot. Exact joint-support recovery (Pcorr) and average numbers of false positives (FP) and '
         r'false negatives (FN) summed over the three margins for the sparsity grid $\gamma_P\le0.125$ (default) or '
         r'$\gamma_P\le0.5$ (extended) and the EBIC coefficient $\gamma_E$, with the minimum-EBIC candidate selected. The '
         r'pilot used replications 1001 to 1100, which are not used elsewhere, of the six scenarios with $n=600$ and '
         r'$\tau_0=0.5$ ($p=10$), or $\tau_0\in\{0.2,0.5\}$ ($p=40$), under both signal strengths, so each entry with '
         f'$p=10$ is based on {n10} replications and each entry with $p=40$ on {n40}. '
         r'$\gamma_{\mathrm{CC}}=1-\log n/\{2\log(3p)\}$ is the coefficient of \citet{chen2008}. CopCR was fitted at the '
         r'true association.}\label{tab:supp-pilot}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{llrrrrrrcrrrrrr}', r'\toprule',
         r' & & \multicolumn{6}{c}{CopCR} & & \multicolumn{6}{c}{CR-GSELO}\\', r'\cmidrule(lr){3-8}\cmidrule(lr){10-15}',
         r' & & \multicolumn{3}{c}{$p=10$} & \multicolumn{3}{c}{$p=40$} & & \multicolumn{3}{c}{$p=10$} & \multicolumn{3}{c}{$p=40$}\\',
         r'\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){10-12}\cmidrule(lr){13-15}',
         r'Grid & $\gamma_E$ & Pcorr & FP & FN & Pcorr & FP & FN & & Pcorr & FP & FN & Pcorr & FP & FN\\', r'\midrule']
    for gi, grid in enumerate(('default', 'extended')):
        if gi: L.append(r'\addlinespace')
        for k, gam in enumerate(('0', '0.25', '0.5', '1', 'cc')):
            parts = []
            for fit in ('cop', 'ind'):
                c = []
                for p in (10, 40):
                    r = A[(A.grid == grid) & (A.gamma == gam) & (A.fit == fit) & (A.p == p)].iloc[0]
                    c.append(f'{r.joint:.3f} & {r.FP:.2f} & {r.FN:.2f}')
                parts.append(' & '.join(c))
            L.append((grid.capitalize() if k == 0 else '') + f' & {lab[gam]} & ' + ' & & '.join(parts) + r'\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_supp_pilot.tex', L)


def gamma_comparison():
    CR = [('metrics_BIC', '0 (BIC)'), ('metrics_EBIC0.25', '0.25'), ('metrics_EBIC0.50', '0.5'), ('metrics', '1')]
    if not all((RES / 'summary' / d / 'metrics_selection.csv').exists() for d, _ in CR):
        print('skipped tab_tuning_summary.tex (run analysis/agg_metrics.py with --crit=BIC, EBIC0.25 and EBIC0.50)'); return
    rows = []
    for d, lab in CR:
        S = current_labels(pd.read_csv(RES / 'summary' / d / 'metrics_selection.csv'))
        S = S[(S.exp == 'A') & S.n.isin([400, 600]) & (S.margin == 'joint') & S.method.isin(['CopCR', 'CR-GSELO'])].copy()
        S['crit'] = lab; rows.append(S)
    g = pd.concat(rows).groupby(['signal', 'p', 'method', 'crit'])[['Pcorr', 'FP', 'FN', 'MSE']].mean()
    head = ' & & & ' + ' & & '.join(r'\multicolumn{4}{c}{%s}' % (r'$\gamma_E=0$ (BIC)' if lab.startswith('0 ') else
                                                                   r'$\gamma_E=%s$' % lab) for _, lab in CR) + r'\\'
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{3pt}',
         r'\caption{Comparison of the EBIC coefficient $\gamma_E$ on the 500 replications of the baseline scenarios, '
         r'averaged over $n\in\{400,600\}$ and $\tau_0\in\{0,0.2,0.5\}$ (six equally weighted scenarios per '
         r'combination of signal level and $p$). Pcorr is the proportion of replications in which the selected supports of '
         r'all three margins equal the true supports, FP and FN are the average numbers of false positives and false '
         r'negatives summed over the three margins, and MSE is summed over the three margins. All fits used the extended '
         r'sparsity grid, and $\gamma_E=1$ is the value chosen in the tuning pilot.}\label{tab:tuning-summary}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{lrlrrrrcrrrrcrrrrcrrrr}', r'\toprule', head,
         r'\cmidrule(lr){4-7}\cmidrule(lr){9-12}\cmidrule(lr){14-17}\cmidrule(lr){19-22}',
         r'Signal & $p$ & Method & ' + ' & & '.join(['Pcorr & FP & FN & MSE'] * 4) + r'\\', r'\midrule']
    first = True
    for sig in ('moderate', 'strong'):
        for p in (10, 40):
            if not first: L.append(r'\addlinespace')
            first = False
            for k, m in enumerate(('CR-GSELO', 'CopCR')):
                cells = []
                for _, lab in CR:
                    r = g.loc[(sig, p, m, lab)]
                    cells.append(f'{r.Pcorr:.3f} & {r.FP:.2f} & {r.FN:.2f} & {r.MSE:.3f}')
                lead = f'{sig.capitalize()} & {p}' if k == 0 else ' & '
                L.append(f'{lead} & {m} & ' + ' & & '.join(cells) + r'\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_tuning_summary.tex', L)


if __name__ == '__main__':
    pilot(); gamma_comparison()
