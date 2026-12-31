# Aggregate the control results and compare equivalent catalogue designs.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import pandas as pd, numpy as np, json
R = Path(__file__).resolve().parent
O = R / 'results'
F = R.parent / 'Factorial_Revision_Final' / 'results'
a = pd.read_csv(O / 'matched.csv')
n = pd.read_csv(O / 'permuted.csv')
s = pd.read_csv(F / 'search_summary.csv')
s = s[(s.domain == 1) & (s.tau == 0.2) & s.budget.isin([100, 600])]
k = ['year', 'tau', 'domain', 'battery', 'dispatch', 'algorithm', 'budget']
j = s.merge(n.groupby(k).agg(shuffled=('success', 'mean'), shuffled_theory=('theory', 'first')).reset_index(), on=k, validate='one_to_one')
assert np.allclose(j.theory, j.shuffled_theory, rtol=0, atol=1e-14)
j['delta'] = j.success - j.shuffled
j.to_csv(O / 'permutation_contrasts.csv', index=False)
annual = j.groupby(['year', 'battery', 'algorithm', 'budget'])[['success', 'shuffled', 'delta']].mean().reset_index()
annual.to_csv(O / 'permutation_annual.csv', index=False)
assert len(a) == 14896 and len(n) == 2800 and (len(j) == 560)
b = pd.read_csv(O / 'bounds.csv')
h = pd.read_csv(O / 'height.csv')
assert len(b) == 112 and len(h) == 168 and (b.max_bound_minus_actual.max() <= 1e-10)
assert (b.pruned <= b.actual_infeasible).all()
print(annual.groupby(['battery', 'algorithm', 'budget'])[['success', 'shuffled', 'delta']].median().to_string())
print(b.groupby(['battery', 'tau'])[['low_n', 'low_pruned', 'n', 'pruned', 'actual_infeasible']].sum().to_string())
yrs = [2008, *range(2001, 2008), *range(2009, 2016)]
nc = 0
err = 0
for yr in yrs:
    for d in (0, 1):
        l = np.load(F / f'grid_{yr}_0{d}.npz')
        x = np.load(F / f'grid_{yr}_1{d}.npz')
        keys = {(e, p, h): i for i, (e, p, h) in enumerate(zip(x['e'], x['p'], x['h']))}
        ix = [(i, keys[k]) for i, k in enumerate(zip(l['e'], l['p'], l['h'])) if k in keys]
        nc += len(ix) * len(l['w'])
        i, j = zip(*ix)
        err = max(err, np.max(abs(l['f'][:, i] - x['f'][:, j])), np.max(abs(l['g'][:, i] - x['g'][:, j])))
assert nc == 12300 and err == 0
manifest = {'matched_profiles': len(a), 'permuted_runs': len(n) // 2 * 30, 'permuted_requests': len(n) // 2 * 30 * 600, 'permuted_checkpoints': len(n), 'physical_bound_checks': int(b.n.sum() / 2), 'max_bound_minus_actual': float(b.max_bound_minus_actual.max()), 'height_profiles': len(h), 'new_height_dispatch_evaluations': 14 * 2 * 41 * (20 + 620), 'duplicate_prior_design_policy_year': nc, 'max_cross_catalogue_objective_or_export_difference': float(err), 'status': 'PASS for stated checks; exploratory and same historical cohort'}
(O / 'manifest.json').write_text(json.dumps(manifest, indent=2))
print(manifest)
