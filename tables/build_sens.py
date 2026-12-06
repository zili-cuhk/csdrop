"""Web Tables of the sensitivity experiments (Experiments C to H) and of the profile
curvature, built from the summaries of analysis/agg_path.py, agg_pathB.py, agg_expD.py,
agg_expF.py and agg_expH.py and from the pseudo-true values in results/pseudotrue.
Reads from results/ (or from the directory in CSDROP_RESULTS) and writes to output/tables/.
Usage: python3 tables/build_sens.py
"""
import json, os, re, pathlib as _pl
import numpy as np, pandas as pd

ROOT = _pl.Path(__file__).resolve().parents[1]
RES = _pl.Path(os.environ.get('CSDROP_RESULTS', ROOT / 'results'))
OUT = ROOT / 'output' / 'tables'; OUT.mkdir(parents=True, exist_ok=True)
SUM = RES / 'summary'
CRIT = r'EBIC$_{1}$'


def f3(x):
    return '--' if x is None or not np.isfinite(x) else f'{x:.3f}'


def f2(x):
    return '--' if x is None or not np.isfinite(x) else f'{x:.2f}'


def rng3(v):
    v = np.asarray(v, float)
    return f'{v.min():.3f}--{v.max():.3f}'


def rng2(v):
    v = np.asarray(v, float)
    return f'{v.min():.2f}--{v.max():.2f}'


def write(name, lines):
    (OUT / name).write_text('\n'.join(lines) + '\n')
    print('wrote', OUT / name)


def tau_lab(t):
    return f'{t:g}'


# ------------------------------------------------------------------ Experiment C
def expC():
    S = pd.read_csv(SUM / 'path' / 'support_summary.csv')
    S = S[S.criterion == 'EBIC1.00']
    head = (r' & & & & \multicolumn{5}{c}{Pcorr} & \multicolumn{2}{c}{FP} & \multicolumn{2}{c}{FN}\\'
            r' \cmidrule(lr){5-9}\cmidrule(lr){10-11}\cmidrule(lr){12-13}'
            r' $n$ & $p$ & Signal & $\tau_0$ & $\tau=\tau_0$ & $\tau=0$ & $\tau=\widehat{\tau}$ & Full & Reduced & '
            r'$\tau=\tau_0$ & Full & $\tau=\tau_0$ & Full\\')
    L = [r'\begingroup\footnotesize\setlength{\tabcolsep}{3.5pt}',
         r'\begin{longtable}{rrlr rrrrr rr rr}',
         r'\caption{Support recovery across association grids using ' + CRIT + r' (500 replications). Pcorr is the '
         r'proportion of replications in which the selected joint support equals $\Szero$, for the single analyses at '
         r'$\tau=\tau_0$, at $\tau=0$, and at the profile estimate $\widehat{\tau}$, and for the robust support $\hSrob$ over '
         r'the full grid $\{0,0.1,\ldots,0.5\}$ and the reduced grid $\{0,0.1,0.3\}$. FP and FN are the average numbers of '
         r'false positives and false negatives of the single analysis at $\tau=\tau_0$ and of the robust support over the '
         r'full grid.}\label{tab:supp-expC}\\',
         r'\toprule', head, r'\midrule\endfirsthead',
         r'\multicolumn{13}{l}{\emph{Web Table \ref{tab:supp-expC} (continued)}}\\',
         r'\toprule ' + head + r' \midrule\endhead', r'\bottomrule\endlastfoot']
    for (n, p, sig, t0), g in S.groupby(['n', 'p', 'signal', 'tau0'], sort=True):
        m = g.set_index('method')
        single = lambda t, c='P_exact': m.loc[f'single tau={t:g}', c]
        rob = m.loc['robust G6 {0,...,0.5}']
        L.append(f'{n} & {p} & {sig.capitalize()} & {tau_lab(t0)} & {f3(single(t0))} & {f3(single(0))} & '
                 f"{f3(m.loc['profile tau-hat', 'P_exact'])} & {f3(rob.P_exact)} & "
                 f"{f3(m.loc['robust G3low {0,0.1,0.3}', 'P_exact'])} & {f2(single(t0, 'FP'))} & {f2(rob.FP)} & "
                 f"{f2(single(t0, 'FN'))} & {f2(rob.FN)} \\\\")
    L += [r'\end{longtable}', r'\endgroup']
    write('tab_supp_expC.tex', L)


# ------------------------------------------------------------------ Experiment D
DGP = [('clayton', 0.5, 0.0, r'Clayton, $\tau_0=0.5$'), ('gumbel', 0.5, 0.0, r'Gumbel--Hougaard, $\tau_0=0.5$'),
       ('frank', 0.2, 0.5, r'Frank, $\tau_0=0.2$, $\delta=0.5$'), ('frank', 0.2, 1.0, r'Frank, $\tau_0=0.2$, $\delta=1$')]


def expD():
    R = pd.read_csv(SUM / 'pathB' / 'pathB_selection.csv')
    cols = ['oracle (true family, true tau)', 'Frank tau-hat', '(family, tau)-hat', 'robust Frank [0,0.5]',
            'robust families x [0,0.5]']
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{4pt}',
         r'\caption{Support recovery under dependence-model misspecification. Proportion of replications in which the '
         r'selected joint support equals the true support ($n=600$, $p=10$, ' + CRIT + r', 500 replications). The grid of '
         r'$\tau$ is $\{0,0.1,\dots,0.5\}$.}\label{tab:supp-expD}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{llccccc}', r'\toprule',
         r' & & True family, & Frank, & Estimated family, & $\hSrob$, & $\hSrob$,\\',
         r'Data-generating model & Signal & $\tau=\tau_0$ & $\tau=\widehat{\tau}$ & $\tau=\widehat{\tau}$ & Frank & three families\\',
         r'\midrule']
    for fam, t0, d, lab in DGP:
        for k, sig in enumerate(('moderate', 'strong')):
            g = R[(R.fam == fam) & np.isclose(R.tau0, t0) & np.isclose(R.delta, d) & (R.signal == sig)].set_index('method')
            first = lab if k == 0 else ''
            L.append(f'{first} & {sig.capitalize()} & ' + ' & '.join(f3(g.loc[c, 'P_exact']) for c in cols) + r'\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_supp_expD.tex', L)

    tf = RES / 'pseudotrue' / 'pathB_targets.json'
    if not tf.exists() or 'P_eq_target' not in R.columns:
        print('skipped tab_supp_expD_targets.tex (run pseudotrue/pathB_targets.py and agg_pathB.py with the targets)')
        return
    T = json.load(open(tf))

    def extra(sid, key):
        x = T[sid][key]
        return ', '.join(re.sub(r'Z(\d+)', r'$Z_{\1}$', e) for e in x) if x else 'None'

    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{3pt}',
         r'\caption{Support recovery under dependence-model misspecification. Robust targets computed from the '
         r'pseudo-true parameters in samples of 40{,}000 observations, and the proportion of replications in which the '
         r'estimated robust support equals $\Szero$ or its robust target ($n=600$, $p=10$, ' + CRIT + r', 500 replications). '
         r'The third column lists the pairs in the robust target over the Frank grid that are not in $\Szero$. '
         r'The robust target over the three families is the same in every design.}\label{tab:supp-expD-targets}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{lllcccc}', r'\toprule',
         r' & & & \multicolumn{2}{c}{$\hSrob$, Frank} & \multicolumn{2}{c}{$\hSrob$, three families}\\',
         r'\cmidrule(lr){4-5}\cmidrule(lr){6-7}',
         r'Data-generating model & Signal & $\Srob^G\setminus\Szero$ & $=\Szero$ & $=\Srob^G$ & $=\Szero$ & $=\Srob^G$\\',
         r'\midrule']
    same = True
    for sig in ('moderate', 'strong'):
        for fam, t0, d, lab in DGP:
            g = R[(R.fam == fam) & np.isclose(R.tau0, t0) & np.isclose(R.delta, d) & (R.signal == sig)]
            sid = g.sid.iloc[0]; g = g.set_index('method')
            same &= T[sid]['rob_frank'] == T[sid]['rob_all']
            rf, ra = g.loc['robust Frank [0,0.5]'], g.loc['robust families x [0,0.5]']
            L.append(f'{lab} & {sig.capitalize()} & {extra(sid, "rob_frank_extra")} & {f3(rf.P_exact)} & '
                     f'{f3(rf.P_eq_target)} & {f3(ra.P_exact)} & {f3(ra.P_eq_target)}\\\\')
    if not same:
        L[3] = L[3].replace(r'The robust target over the three families is the same in every design.',
                            r'The robust target over the three families differs from the Frank target in some designs.')
        print('note: the robust targets over the Frank grid and over the three families differ in some designs')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_supp_expD_targets.tex', L)


# ------------------------------------------------------------------ Experiment E (n = 600)
def expE600():
    S = {'strong': pd.read_csv(SUM / 'expD' / 'expD_summary.csv'), 'moderate': pd.read_csv(SUM / 'expDm' / 'expD_summary.csv')}
    S = {k: v[v.n == 600].set_index('method') for k, v in S.items()}
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize', r'\setlength{\tabcolsep}{4pt}',
         r'\caption{Selection with a weak dropout effect ($n=600$, $p=10$, $\tau_0=0.5$, ' + CRIT + r', 200 replications). '
         r'The dropout effect of $Z_3$ is 0.15, and the other nine active coefficients are those of the baseline design. '
         r'For the analysis at each assumed $\tau$, Nine is the proportion of replications in which the selected supports '
         r'equal the true supports when the dropout effect of $Z_3$ is ignored, $Z_3$ is the proportion in which the dropout '
         r'effect of $Z_3$ is selected, and FP is the average number of falsely selected coefficients. The lower panel '
         r'summarizes the robust and possible supports, whose targets $\Srob^G$ and $\Spos^G$ are computed from the '
         r'pseudo-true values in a sample of 40{,}000 observations, and the profile estimate $\widehat{\tau}$.}\label{tab:expE}',
         r'\begin{tabular}{lrrrcrrr}', r'\toprule',
         r' & \multicolumn{3}{c}{Strong} & & \multicolumn{3}{c}{Moderate}\\', r'\cmidrule{2-4}\cmidrule{6-8}',
         r'Assumed $\tau$ & Nine & $Z_3$ & FP & & Nine & $Z_3$ & FP\\', r'\midrule']
    for t in (0.5, 0.4, 0.3, 0.2, 0.1, 0.0, -0.1, -0.2, -0.3):
        cells = []
        for sig in ('strong', 'moderate'):
            r = S[sig].loc[f'single tau={t}']
            cells.append(f'{r.P_exact_other9:.3f} & {r.P_Z3:.3f} & {r.FP_vs_S0:.2f}')
        lab = f'{t:g}'.replace('-', '$-$') + (r' (true)' if t == 0.5 else '')
        L.append(lab + ' & ' + ' & & '.join(cells) + r'\\')
    L += [r'\midrule', r' & \multicolumn{3}{c}{Strong} & & \multicolumn{3}{c}{Moderate}\\', r'\midrule']
    rows = [(r'$\hSrob=\Srob^G$, $\mathcal T=[-0.3,0.5]$', 'robust wide [-0.3,0.5]', 'P_eq_target'),
            (r'$Z_3$ in $\hSrob$, $\mathcal T=[-0.3,0.5]$', 'robust wide [-0.3,0.5]', 'P_Z3'),
            (r'$Z_3$ in $\hSpos$, $\mathcal T=[-0.3,0.5]$', 'possible wide [-0.3,0.5]', 'P_Z3'),
            (r'$\hSrob=\Srob^G$, $\mathcal T=[0.3,0.5]$', 'robust narrow [0.3,0.5]', 'P_eq_target'),
            (r'$\widehat{\tau}=0.5$', 'profile tau-hat', 'P_tauhat_true')]
    for lab, meth, col in rows:
        L.append(lab + ' & \\multicolumn{3}{c}{' + f'{S["strong"].loc[meth, col]:.3f}' + '} & & \\multicolumn{3}{c}{' +
                 f'{S["moderate"].loc[meth, col]:.3f}' + r'}\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    write('tab_supp_expE.tex', L)


# ------------------------------------------------------------------ Experiments F and G
CELL = {'A14': ('Moderate', 0.2), 'A15': ('Moderate', 0.5), 'A17': ('Strong', 0.2), 'A18': ('Strong', 0.5)}


def expF():
    F = pd.read_csv(SUM / 'expF' / 'expF_summary.csv')
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
         r'\caption{Bootstrap inference for CIF sensitivity bounds. Range over $t\in\{1,2,4,6\}$ of the coverage '
         r'probability (CP) and average width of the 95\% Imbens--Manski intervals and of the envelope intervals '
         r'\SIMexternaleqref{M-eq:envelope} with bootstrap standard errors, the coverage probability of the '
         r'Imbens--Manski interval with the Monte Carlo standard deviations of the bounds (CP$_{\mathrm{MC}}$), and the '
         r'ratio of the average bootstrap standard error of the bounds to their Monte Carlo standard deviation (ASE/SE) '
         r'($n=600$, $p=10$, ' + CRIT + r', 200 replications, 100 bootstrap samples, grid $\{0,0.25,0.5\}$).}\label{tab:supp-expF}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{lllcccccc}', r'\toprule',
         r' & & & \multicolumn{2}{c}{Imbens--Manski} & \multicolumn{2}{c}{Envelope} & & \\',
         r'\cmidrule(lr){4-5}\cmidrule(lr){6-7}',
         r'Signal & $\tau_0$ & Cause & CP & Width & CP & Width & CP$_{\mathrm{MC}}$ & ASE/SE\\', r'\midrule']
    for sid in ('A14', 'A15', 'A17', 'A18'):
        sig, t0 = CELL[sid]
        for c in (1, 2):
            g = F[(F.sid == sid) & (F.cause == c)]
            lead = f'{sig} & ${t0}$' if c == 1 else ' & '
            L.append(f'{lead} & {c} & {rng3(g.cover_boot)} & {rng3(g.width_boot)} & {rng3(g.cover_env)} & '
                     f'{rng3(g.width_env)} & {rng3(g.cover_mc)} & {rng2(np.r_[g.seL_over_sd, g.seU_over_sd])}\\\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_supp_expF.tex', L)

    G = pd.read_csv(SUM / 'expG' / 'expG_summary.csv')
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
         r'\caption{Bootstrap inference for CIF sensitivity bounds with nearly tied grid values. Range over '
         r'$t\in\{1,2,4,6\}$ of the coverage probability (CP) and average width of the 95\% Imbens--Manski and envelope '
         r'intervals with bootstrap standard errors, the coverage probability of the Imbens--Manski interval with the '
         r'Monte Carlo standard deviations of the bounds (CP$_{\mathrm{MC}}$), the median over replications of '
         r'$\widehat{\Delta}/\widehat{\sigma}$, where $\widehat{\Delta}=\widehat\mu_U-\widehat\mu_L$ is the estimated '
         r'width of the bounds and $\widehat{\sigma}=\max(\widehat\sigma_L,\widehat\sigma_U)$, and the ratio of the '
         r'average bootstrap standard error of the bounds to their Monte Carlo standard deviation (ASE/SE) ($n=600$, '
         r'$p=10$, $\tau_0=0.5$, ' + CRIT + r', 200 replications, 100 bootstrap samples, grid $\{0.4,0.45,0.5\}$).}\label{tab:supp-expG}',
         r'\setlength{\tabcolsep}{3pt}\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{llccccccc}', r'\toprule',
         r' & & \multicolumn{2}{c}{Imbens--Manski} & \multicolumn{2}{c}{Envelope} & & & \\',
         r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}',
         r'Signal & Cause & CP & Width & CP & Width & CP$_{\mathrm{MC}}$ & $\widehat{\Delta}/\widehat{\sigma}$ & ASE/SE\\',
         r'\midrule']
    for sid in ('A15', 'A18'):
        sig = CELL[sid][0]
        for c in (1, 2):
            g = G[(G.sid == sid) & (G.cause == c)]
            lead = sig if c == 1 else ''
            L.append(f'{lead} & {c} & {rng3(g.cover_boot)} & {rng3(g.width_boot)} & {rng3(g.cover_env)} & '
                     f'{rng3(g.width_env)} & {rng3(g.cover_mc)} & {rng2(g.width_over_se)} & '
                     f'{rng2(np.r_[g.seL_over_sd, g.seU_over_sd])}\\\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_supp_expG.tex', L)


# ------------------------------------------------------------------ Experiment H
def expH():
    H = pd.read_csv(SUM / 'expH' / 'expH_summary.csv')
    sc = pd.read_csv(ROOT / 'scenarios.csv').set_index('sid')
    H = H[H.sid.map(sc.n).isin([400, 600])]            # sample sizes reported in the paper
    M = H[H.G < H.G.max()].groupby('G')[['eL_mean', 'eL_q95', 'eU_mean', 'eU_q95']].max()   # the finest grid is the reference
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
         r'\caption{Discretization errors of the sensitivity bounds for cohort-averaged CIFs. For each subgrid size $G$, '
         r'entries are the largest scenario-specific mean or 95th percentile of the error relative to the corresponding '
         r"fine-grid bound's Monte Carlo standard deviation. The maxima are taken across four simulation scenarios with "
         r'$n=600$, $\tau_0\in\{0.2,0.5\}$, and both signal strengths, as well as both event causes and '
         r'$t\in\{1,2,4,6\}$ (' + CRIT + r', 200 replications per scenario). The fine grid contains 21 values over $[0,0.5]$.}',
         r'\label{tab:supp-expH}', r'\begin{tabular}{rrcccc}', r'\toprule',
         r' & & \multicolumn{2}{c}{Lower bound} & \multicolumn{2}{c}{Upper bound}\\',
         r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}',
         r'$G$ & $\nu$ & Max. mean & Max. 95th percentile & Max. mean & Max. 95th percentile\\', r'\midrule']
    for G, r in M.iterrows():
        L.append(f'{G} & {0.5 / (G - 1):.3f} & {r.eL_mean:.3f} & {r.eL_q95:.3f} & {r.eU_mean:.3f} & {r.eU_q95:.3f}\\\\')
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    write('tab_supp_expH.tex', L)


# ------------------------------------------------------------------ profile curvature
def info():
    f = RES / 'pseudotrue' / 'log_info_table.txt'
    if not f.exists():
        print('skipped tab_info.tex (no', f, ')'); return
    rows = [l.rstrip() for l in f.read_text().splitlines() if re.match(r'^(Strong|Moderate| ) ?&|^\\addlinespace', l)]
    L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
         r'\caption{Estimated profile log-likelihood curvature per observation and maximizer of the fitted quadratic for '
         r'partitions with $M$ intervals, using 40{,}000 observations from the Frank copula design with $p=10$ and '
         r'$\tau_0=0.5$. The full-covariate fits use a correctly specified Cox model and estimate '
         r'$\widetilde{\mathcal I}_{\tau_0}$. The reduced-covariate fits omit the ten predictive covariates and include '
         r'one independent standard normal covariate, so these fits need not be correctly specified.}\label{tab:info}',
         r'\begin{adjustbox}{max width=\linewidth}', r'\begin{tabular}{lrcccc}', r'\toprule',
         r' & & \multicolumn{2}{c}{With covariates} & \multicolumn{2}{c}{Without covariates}\\',
         r'\cmidrule(lr){3-4}\cmidrule(lr){5-6}',
         r'Signal & $M$ & Curvature & Maximizer & Curvature & Maximizer\\', r'\midrule'] + rows + \
        [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    write('tab_info.tex', L)


if __name__ == '__main__':
    expC(); expD(); expE600(); expF(); expH(); info()
