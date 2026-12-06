"""Table 6 and the Web Table of the baseline partitions from out/partitions.json (run_partitions.py).
For each partition, the table reports the cohort-averaged CIFs at 12, 24, and 36 months under the
independence copula (tau = 0) and the bounds over the Frank grid tau in {-0.3, 0, 0.2, 0.5}, with the
Aalen-Johansen estimates for comparison. The selected supports are printed.
Usage: python3 part_tables.py          Output: out/tab_app_part.tex (Table 6) and out/tab_supp_part.tex
"""
import os, json
from decimal import Decimal, ROUND_HALF_UP

_H = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(_H, 'out')
P = json.load(open(os.path.join(OUT, 'partitions.json')))
LABS = ['2.6, 7.5', '2.6, 7.5, 17.3', '2.6, 7.5, 14.4, 24.0', '2.6, 7.5, 12, 18, 30']
GRID = ['-0.3', '0.0', '0.2', '0.5']
MARGINS = ['recorded PFS event', 'death without earlier PFS', 'dropout']


def f3(x):
    return str(Decimal(repr(float(x))).quantize(Decimal('0.001'), rounding=ROUND_HALF_UP))


def rows(lab, main):
    cif = {t: P[lab]['fits'][t]['cif'] for t in GRID}
    out = []
    for k, ev in enumerate(['PFS', 'Death']):
        F0 = [f3(cif['0.0'][k][j]) for j in range(3)]
        lo = [f3(min(cif[t][k][j] for t in GRID)) for j in range(3)]
        hi = [f3(max(cif[t][k][j] for t in GRID)) for j in range(3)]
        first = lab if k == 0 else ''
        if main:
            out.append(f'{first} & {ev} & {F0[0]} & {F0[1]} & {F0[2]} & [{lo[1]}, {hi[1]}]\\\\')
        else:
            out.append(f'{first} & {ev} & {F0[0]} & {F0[1]} & {F0[2]} & [{lo[0]}, {hi[0]}] & '
                       f'[{lo[1]}, {hi[1]}] & [{lo[2]}, {hi[2]}]\\\\')
    return out


for lab in LABS:
    for t in GRID:
        r = P[lab]['fits'][t]
        sel = '; '.join(f'{MARGINS[m]}: {v}' for m, v in r['terms']) or 'none'
        print(f'cutpoints {lab:22s} tau {t:>4s}  {r["status"]}  {sel}')

aj = [[f3(P['aalen_johansen'][k][j]) for j in range(3)] for k in range(2)]
main = rows(LABS[0], True) + ['\\addlinespace'] + rows(LABS[3], True) + [
    '\\addlinespace',
    f'Aalen--Johansen & PFS & {aj[0][0]} & {aj[0][1]} & {aj[0][2]} & ---\\\\',
    f' & Death & {aj[1][0]} & {aj[1][1]} & {aj[1][2]} & ---\\\\']
supp = []
for lab in LABS:
    supp += rows(lab, False) + ['\\addlinespace']
supp += [f'Aalen--Johansen & PFS & {aj[0][0]} & {aj[0][1]} & {aj[0][2]} & & & \\\\',
         f' & Death & {aj[1][0]} & {aj[1][1]} & {aj[1][2]} & & & \\\\']
for name, body in [('tab_app_part.tex', main), ('tab_supp_part.tex', supp)]:
    with open(os.path.join(OUT, name), 'w') as fh:
        fh.write('\n'.join(body) + '\n')
    print('wrote', os.path.join(OUT, name))
