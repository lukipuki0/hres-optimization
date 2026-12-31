# Summarize search effects and account for repeated evaluations.
# Public release: formatting only; numerical operations and settings unchanged.

"""Descriptive summaries of completed factorial lookup experiments."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
R = Path(__file__).resolve().parent / 'results'
p = pd.read_csv(R / 'search_checkpoints.csv.gz')
keys = ['year', 'tau', 'domain', 'battery', 'dispatch', 'algorithm', 'replicate']
assert len(p) == 168000 and (not p.duplicated(keys + ['budget']).any())
q = p.sort_values('budget')
assert (q.groupby(keys).success.diff().dropna() >= 0).all()
assert (q.groupby(keys).unique.diff().dropna() >= 0).all()
end = p[p.budget == 600].copy()
assert len(end) == 33600 and end.final_feasible.all() and (end.gap.min() >= -1e-12)
end = end[end.tau == 0.2].copy()
end['lower'] = end.hit_by100unique
end['upper'] = end.lower | ~end.reach100 & ~end.success
end['reach'] = end.reach100
c = end.groupby(['year', 'algorithm', 'battery', 'domain', 'dispatch']).agg(lower=('lower', 'mean'), upper=('upper', 'mean'), reach=('reach', 'mean'), unique=('unique', 'median')).reset_index()
c.groupby(['year', 'algorithm', 'battery'])[['lower', 'upper', 'reach', 'unique']].mean().reset_index().to_csv(R / 'unique_budget_bounds.csv', index=False)
s = pd.read_csv(R / 'search_summary.csv')
rows = []
for k, g in s.groupby(['year', 'tau', 'algorithm', 'budget']):
    for r in range(1, 4):
        for factors in itertools.combinations(['domain', 'battery', 'dispatch'], r):
            code = np.prod([2 * g[f].to_numpy() - 1 for f in factors], axis=0)
            rows.append(dict(zip(['year', 'tau', 'algorithm', 'budget'], k), factor=':'.join(factors), success_effect=2 * np.mean(code * g.success)))
pd.DataFrame(rows).to_csv(R / 'search_effects.csv', index=False)
print('PASS: checkpoint integrity, monotonicity, all terminal designs feasible; descriptive effects and bounds saved.')
