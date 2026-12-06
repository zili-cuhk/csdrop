"""Figure 1: population pseudo-true values (panel a), selection frequencies of the leaking coefficients and of the weak
dropout effect (panel b, strong signals), and exact recovery of the supports without the weak effect (panel c), all
from Experiment E at n = 600 except panel a, which uses the pseudo-true values of pseudotrue/expD_targets.py."""
import os as _os, pathlib as _pl
ROOT = _pl.Path(__file__).resolve().parents[1]
RES = _pl.Path(_os.environ.get('CSDROP_RESULTS', ROOT / 'results'))
OUTFIG = ROOT / 'output' / 'figures'; OUTFIG.mkdir(parents=True, exist_ok=True)
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family': ['cmr10', 'STIXGeneral'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 10, 'axes.linewidth': 0.6,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5,
                     'ytick.major.size': 2.5, 'axes.edgecolor': '#52514e', 'xtick.color': '#52514e',
                     'ytick.color': '#52514e', 'pdf.fonttype': 42})
ETA, TAU0 = 0.05, 0.5
INK, MUTED, GRID = '#0b0b0b', '#9b9a96', '#e6e5e1'
BLUE, ORANGE = '#2a78d6', '#eb6834'
XT = [-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5]; XTL = ['$-0.3$', '', '', '0', '', '', '0.3', '', '0.5']

# (a) pseudo-true values in the design of Experiment E (sample of 40,000)
T = json.load(open(RES / 'pseudotrue' / 'expD_targets.json'))
Bt = np.array(T['Btrue']); tg = sorted(T['res'], key=float); taus = np.array([float(t) for t in tg])
X = np.abs(np.array([T['res'][t]['X'] for t in tg]))
dep = (2, 2)                                       # dropout coefficient of covariate 3
truem = (Bt != 0).copy(); truem[dep] = False
zero = Bt == 0
true_min = X[:, truem].min(1); leak_max = X[:, zero].max(1); dep_val = X[:, dep[0], dep[1]]

# (b) single-analysis selection frequencies, n = 600 (strong signals)
N = 600
F = pd.read_csv(RES / 'summary' / 'expD' / 'expD_selfreq.csv')
true_cols = [f'{m}Z{j+1}' for i, m in enumerate(['e1', 'e2', 'd']) for j in range(10) if truem[i, j]]
# coefficients affected by support leakage: truly zero, with absolute pseudo-true value above eta at some tau
leaks = [f'{m}Z{j+1}' for i, m in enumerate(['e1', 'e2', 'd']) for j in range(10) if zero[i, j] and X[:, i, j].max() > ETA]
g = F[F.n == N].sort_values('tau')

# (c) exact recovery of the supports without the weak effect, n = 600, both signal levels
SS = {sig: pd.read_csv(RES / 'summary' / d / 'expD_summary.csv') for sig, d in (('strong', 'expD'), ('moderate', 'expDm'))}
rec = {}
for sig, S in SS.items():
    x = S[(S.n == N) & S.method.str.startswith('single tau=')].copy()
    x['tau'] = x.method.str.replace('single tau=', '').astype(float)
    rec[sig] = x.sort_values('tau')

fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.9))
def base(a):
    a.grid(axis='y', color=GRID, lw=0.5); a.set_axisbelow(True); a.spines[['top', 'right']].set_visible(False)
def taux(a):
    a.set_xlim(-0.33, 0.53); a.set_xticks(XT); a.set_xticklabels(XTL); a.set_xlabel(r"Assumed Kendall's $\tau$")
    a.axvline(TAU0, color=MUTED, lw=0.7, zorder=1)
    a.text(TAU0, a.get_ylim()[1], r' $\tau_0$', color='#52514e', fontsize=9.5, ha='left', va='top')

a = ax[0]; base(a)
a.set_ylim(0, 0.2); a.set_yticks([0, 0.05, 0.1, 0.15, 0.2])
a.axhline(ETA, color=INK, lw=0.6, zorder=1); a.text(-0.32, ETA + 0.004, r'$\eta$', fontsize=10, va='bottom')
a.plot(taus, leak_max, color=BLUE, lw=1.5, marker='v', ms=3.2, zorder=3)
a.plot(taus, dep_val, color=ORANGE, lw=1.5, marker='o', ms=3.2, zorder=3)
taux(a); a.set_ylabel('Absolute pseudo-true value')
a.set_title('(a) Pseudo-true values', fontsize=10, loc='left')

a = ax[1]; base(a)
a.set_ylim(0, 0.2); a.set_yticks([0, 0.05, 0.1, 0.15, 0.2])
a.plot(g.tau, g[leaks].max(axis=1), color=BLUE, lw=1.5, marker='v', ms=3.2, zorder=3)
a.plot(g.tau, g['dZ3'], color=ORANGE, lw=1.5, marker='o', ms=3.2, zorder=4)
taux(a); a.set_ylabel('Selection frequency')
a.set_title(f'(b) Selection, $n={N}$', fontsize=10, loc='left')

a = ax[2]; base(a)
a.set_ylim(0.5, 1.0); a.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
for sig, col, mk in (('strong', INK, 's'), ('moderate', MUTED, 'D')):
    r = rec[sig]
    a.plot(r.tau, r.P_exact_other9, color=col, lw=1.5, marker=mk, ms=3.2, zorder=3)
    a.text(0.16, 0.80 if sig == 'strong' else 0.955, sig.capitalize(), fontsize=8.5, ha='left', va='center', color=INK)
taux(a); a.set_ylabel('Proportion of replications')
a.set_title(f'(c) Recovery, $n={N}$', fontsize=10, loc='left')

h = [Line2D([], [], color=BLUE, lw=1.5, marker='v', ms=3.2, label='Leaking zero coefficients (largest)'),
     Line2D([], [], color=ORANGE, lw=1.5, marker='o', ms=3.2, label='Weak dropout effect')]
fig.legend(handles=h, loc='lower center', ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.015),
           handlelength=1.8, columnspacing=1.8)
fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=1.0)
fig.savefig(OUTFIG / 'figure_sensitivity.pdf')
print('true_min', true_min.min().round(3), 'dep', dep_val.round(3), 'leak', leak_max.round(3))
print({k: v[['tau', 'P_exact_other9', 'FP_vs_S0']].round(3).values.tolist() for k, v in rec.items()})
