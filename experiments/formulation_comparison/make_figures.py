# Plot the archived structural and search summaries.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root = Path(__file__).resolve().parent
r = root / 'results'
dest = root / 'figures'
dest.mkdir(exist_ok=True)
p = pd.read_csv(r / 'profiles.csv')
s = pd.read_csv(r / 'solver_summary.csv')
colors = {'Li-R': '#22658d', 'P0-grid': '#bd5b32', 'Li-R-E>=50': '#7a8990', 'Li-R-5MW': '#5c8ca5'}
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': 0.22, 'savefig.dpi': 240})
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3), layout='constrained')
for model, label, ls in [('Li-R', 'Li-R', '-'), ('P0-grid', 'P0-grid', '-'), ('Li-R-E>=50', 'Li-R, E ≥ 50 MW', '--'), ('Li-R-5MW', 'Li-R, 5 MW wind step', ':')]:
    d = p[p.model == model]
    ax[0].plot(d.tau, d.FR * 100, marker='o', ms=4, label=label, color=colors[model], ls=ls)
    ax[1].plot(d.tau, d.NF * 100, marker='o', ms=4, color=colors[model], ls=ls)
for a, yl in zip(ax, ['Feasible ratio (%)', 'Feasible-neighbor fraction (%)']):
    a.set(xlabel='Grid-sales threshold', ylabel=yl, xticks=[0.1, 0.15, 0.2, 0.25, 0.3])
    a.grid(axis='y')
ax[0].legend(fontsize=8, frameon=False, loc='upper left')
ax[0].set_title('(a) Global feasibility', loc='left', fontweight='bold')
ax[1].set_title('(b) Local feasibility', loc='left', fontweight='bold')
fig.savefig(dest / 'e5_structure.pdf', bbox_inches='tight')
plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.55), sharey=True, layout='constrained')
markers = {'gwo': 'o', 'ga': 's', 'random': '^', 'enumeration': 'D'}
styles = {'gwo': '-', 'ga': '--', 'random': ':', 'enumeration': '-.'}
for a, tau in zip(ax, [0.1, 0.2]):
    for m in ['Li-R', 'P0-grid']:
        for alg in ['gwo', 'ga', 'random', 'enumeration']:
            d = s[(s.model == m) & (s.tau == tau) & (s.algorithm == alg)]
            a.plot(d.n_evaluations, d.near05 / 30 * 100, color=colors[m], ls=styles[alg], marker=markers[alg], ms=4, linewidth=1.2, alpha=0.9)
    a.set(xlabel='Evaluation requests (cap)', title=f'Threshold = {tau:.2f}', xticks=[20, 100, 200, 420, 600], ylim=(-4, 104))
    a.axvline(420, ls=':', lw=0.8, color='gray')
    a.grid(axis='y')
ax[0].set_ylabel('Within 0.5% of reference (%)')
from matplotlib.lines import Line2D
legend = [Line2D([0], [0], color=colors[m], lw=2, label=m) for m in ['Li-R', 'P0-grid']] + [Line2D([0], [0], color='0.25', ls=styles[a], marker=markers[a], ms=4, label=l) for a, l in [('gwo', 'Grey Wolf'), ('ga', 'Genetic'), ('random', 'Random'), ('enumeration', 'No replacement')]]
fig.legend(handles=legend, loc='outside lower center', ncols=3, fontsize=8, frameon=False)
fig.savefig(dest / 'e5_search.pdf', bbox_inches='tight')
plt.close(fig)
