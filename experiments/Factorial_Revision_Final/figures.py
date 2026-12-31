# Create factorial figures from the recorded summaries.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt
R = Path(__file__).resolve().parent
O = R / 'results'
F = R / 'manuscript/figures'
F.mkdir(exist_ok=True, parents=True)
e = pd.read_csv(O / 'effects.csv')
e = e[(e.year != 2008) & (e.tau == 0.2)]
s = pd.read_csv(O / 'search_summary.csv')
s = s[s.tau == 0.2]
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'axes.labelsize': 9, 'legend.fontsize': 8})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.05), layout='constrained')
factors = ['domain', 'battery', 'dispatch']
labels = ['Domain', 'Battery catalogue', 'Dispatch']
colors = ['#1f5b78', '#bd6d38']
for a, m, t in zip(ax, ['FR', 'target_mass'], ['(a) Global feasibility', '(b) Near-reference target mass']):
    for k, step in enumerate([10, 5]):
        q = e[(e.wind_step == step) & (e.metric == m)].groupby('factor').effect.agg(['median', 'min', 'max']).loc[factors] * 100
        y = np.arange(3) + (k - 0.5) * 0.19
        a.errorbar(q['median'], y, xerr=[q['median'] - q['min'], q['max'] - q['median']], fmt='o', capsize=3, color=colors[k], label=f'{step} MW grid', ms=4)
    a.axvline(0, color='.5', lw=0.7)
    a.set_yticks(range(3), labels)
    a.invert_yaxis()
    a.set_title(t, loc='left')
    a.set_xlabel('Factorial effect (percentage points)')
    a.grid(axis='x', alpha=0.2)
ax[0].legend(loc='lower right', frameon=False)
fig.savefig(F / 'factorial_effects.pdf', bbox_inches='tight')
plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), layout='constrained', sharey=True)
cs = {'RS': '#666666', 'GWO': '#346d9d', 'GA': '#c47f33', 'PSO': '#7c538e', 'DE': '#2b8a78'}
markers = ['o', 's', '^', 'D', 'v']
for b, a in enumerate(ax):
    for (alg, c), mk in zip(cs.items(), markers):
        q = s[(s.battery == b) & (s.algorithm == alg)].groupby(['year', 'budget']).success.mean().groupby('budget').median()
        a.plot(q.index, q.values * 100, label=alg, marker=mk, ms=3.5, lw=1.5, color=c)
    a.set_title('(a) Linked battery' if b == 0 else '(b) Expanded battery catalogue', loc='left')
    a.set_xlabel('Evaluation requests')
    a.set_ylim(-2, 103)
    a.grid(alpha=0.2)
    a.set_xticks([20, 100, 200, 420, 600])
    a.set_xticklabels([20, 100, 200, 420, 600])
ax[0].set_ylabel('Median target success (%)')
ax[1].legend(loc='upper left', frameon=False, ncol=2)
fig.savefig(F / 'factorial_search.pdf', bbox_inches='tight')
plt.close(fig)
