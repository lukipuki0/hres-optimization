# Compute target probabilities under the actual random proposal distribution.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import pandas as pd, numpy as np
r = Path(__file__).resolve().parent / 'results'
p = pd.read_csv(r / 'profiles.csv')
s = pd.read_csv(r / 'solver_summary.csv')
out = []
li = pd.read_csv(r / 'li_grid_5MW.csv')
li = li[li.wind_mw % 10 == 0]
p0 = pd.read_csv(r / 'p0_grid_10MW.csv')
for m, d in [('Li-R', li), ('P0-grid', p0)]:
    n = len(d)
    weights = np.ones(n) / n if m == 'Li-R' else np.where(d.battery_mw == 0, 3, 1) / (21 * 11 * 11 * 3)
    assert np.isclose(weights.sum(), 1)
    for t in [0.1, 0.2]:
        ref = p.loc[(p.model == m) & (p.tau == t), 'reference'].iloc[0]
        target = (d.agsr <= t + 1e-12) & (d.lcoe_cny_per_kwh <= ref * 1.005 + 1e-12)
        q = weights[target].sum()
        for b in [20, 100, 200, 420, 600]:
            obs = s[(s.model == m) & (s.tau == t) & (s.algorithm == 'random') & (s.n_evaluations == b)].near05.iloc[0]
            out.append(dict(model=m, tau=t, budget=b, target_count=int(target.sum()), physical_mass=target.mean(), proposal_mass=q, predicted=1 - (1 - q) ** b, observed=obs / 30))
pd.DataFrame(out).to_csv(r / 'random_target_mass.csv', index=False)
