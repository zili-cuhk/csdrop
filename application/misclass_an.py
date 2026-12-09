"""Summary of misclass_path.py: selection under reassigned censoring types.

Usage: python misclass_an.py
Reads out/misclass_*.jsonl and writes
  out/misclass_summary.csv       by setting and tau: replicates, proportion of replicates whose
                                 EBIC_1 supports equal those of the original classification, and
                                 selection frequencies of every covariate in every margin
  out/tab_supp_misclass.tex      Web Table of the key quantities
"""
import os, sys, json, glob
import numpy as np, pandas as pd

_H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(_H, 'out')
VARS = ['age', 'male', 'stage2', 'stage34', 'nodepos', 't34']
MARG = ['event1', 'event2', 'dropout']
ORDER = ['sym05', 'sym10', 'sym20', 'd2a20', 'a2d20']
LABEL = {'sym05': r'5\% each way', 'sym10': r'10\% each way', 'sym20': r'20\% each way',
         'd2a20': r'20\% dropout to adm.', 'a2d20': r'20\% adm. to dropout'}

recs = [json.loads(l) for f in sorted(glob.glob(os.path.join(OUT, 'misclass_*.jsonl'))) for l in open(f)]
ref = [r for r in recs if r['setting'] == 'none']
if not ref:
    sys.exit('run misclass_path.py none 0 1 first')
REF = {t: np.array(v['S']) for t, v in ref[0]['fits'].items() if v and 'S' in v}
NEV = ref[0].get('n_event', 0)
rows = []
for s in ORDER:
    R = [r for r in recs if r['setting'] == s]
    if not R:
        continue
    for t, S0 in REF.items():
        F = [np.array(r['fits'][t]['S']) for r in R if r['fits'].get(t) and 'S' in r['fits'][t]]
        if not F:
            continue
        F = np.array(F)
        row = dict(setting=s, tau=float(t), reps=len(R), ok=len(F), same=np.mean([(f == S0).all() for f in F]),
                   any_dropout=np.mean(F[:, 2, :].any(1)))
        for m, mn in enumerate(MARG):
            for j, v in enumerate(VARS):
                row[f'{mn}_{v}'] = F[:, m, j].mean()
        rows.append(row)
T = pd.DataFrame(rows)
T.to_csv(os.path.join(OUT, 'misclass_summary.csv'), index=False)
pd.set_option('display.width', 200)
print(T[['setting', 'tau', 'ok', 'same', 'event1_stage2', 'event2_stage34', 'any_dropout']].round(3).to_string(index=False))

ref_txt = '; '.join(f"$\\tau={float(t):g}$: " + ', '.join(f'{m} {v}' for m in range(3) for v in range(6) if S0[m, v])
                    for t, S0 in REF.items())
L = [r'\begin{table}[!htbp]', r'\centering\footnotesize',
     r'\caption{Sensitivity of the selection to misclassified censoring types in the lung adenocarcinoma cohort '
     rf"({ref[0]['n_drop'] + ref[0]['n_adm'] + NEV} patients). In each replicate, the stated proportions of the {ref[0]['n_drop']} dropouts and the {ref[0]['n_adm']} administratively "
     r'censored records were reassigned to the other censoring type at random, and the proposed method was refitted '
     r'under the Frank copula with EBIC$_1$.}\label{tab:supp-misclass}',
     r'\begin{tabular}{llrrrr}', r'\toprule',
     r'Reassignment & $\tau$ & Same supports & Stage II, event 1 & Stage III--IV, event 2 & Any, dropout\\', r'\midrule']
for s in ORDER:
    x = T[T.setting == s]
    for i, (_, r) in enumerate(x.iterrows()):
        L.append(f"{LABEL[s] if i == 0 else ''} & ${r.tau:g}$ & {r.same:.2f} & {r.event1_stage2:.2f} & "
                 f"{r.event2_stage34:.2f} & {r.any_dropout:.2f}\\\\")
    if s != ORDER[-1] and len(x):
        L.append(r'\addlinespace')
L += [r'\bottomrule', r'\end{tabular}',
      r'\par\smallskip{\footnotesize Proportions over the replicates. Same supports, the EBIC$_1$ supports of all '
      r'three margins equal those of the original classification at the same $\tau$. Stage II, event 1 and Stage '
      r'III--IV, event 2, selection frequencies of these covariates for recorded PFS events and for death without an '
      r'earlier recorded PFS event. Any, dropout, proportion of replicates with at least one covariate selected for '
      r'dropout. adm., administrative censoring.\par}', r'\end{table}']
open(os.path.join(OUT, 'tab_supp_misclass.tex'), 'w').write('\n'.join(L) + '\n')
print('reference supports (margin, covariate index):', ref_txt)
