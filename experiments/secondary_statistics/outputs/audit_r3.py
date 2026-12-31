# Reproduce annual contrasts and joint seed/year sensitivity.
# Public release: formatting only; numerical operations and settings unchanged.

import numpy as np, pandas as pd, hashlib, json
from pathlib import Path
from scipy.stats import wilcoxon, binomtest, spearmanr
from statsmodels.stats.multitest import multipletests
BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parents[1]
O = ROOT / 'work' / 'secondary_statistics'
O.mkdir(parents=True, exist_ok=True)
R = ROOT / 'results' / 'interannual'
A = ROOT / 'results' / 'interannual_analysis'
Y = list(range(2001, 2008)) + list(range(2009, 2016))
algs = ['gwo', 'ga', 'random']
names = ['S1_NF', 'S2_FVC', 'A_GWO', 'A_GA', 'A_RANDOM']
cols = ['delta_NF_10minus20', 'delta_FVC_10minus20'] + [f'{a}_delta_regret_10minus20' for a in algs]
sign = np.array([-1, -1, -1, 1, 1])
H = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
checks = []
for p in sorted(R.glob('*.done.json')):
    d = json.loads(p.read_text())
    stem = p.name.removesuffix('.done.json')
    checks.append({'stage': stem, 'csv_ok': H(R / (stem + '.csv')) == d['output'], 'metadata_ok': H(R / (stem + '.metadata.json')) == d['metadata']})
assert len(checks) == 56 and all((x['csv_ok'] and x['metadata_ok'] for x in checks))
pd.DataFrame(checks).to_csv(O / 'checkpoint_checks.csv', index=False)
repro = []
for suffix in ['year_effects', 'effect_summaries', 'secondary_success', 'symmetric_pairs']:
    p = O / f'reproduced_{suffix}.csv'
    q = A / f'A4_{suffix}.csv'
    x = pd.read_csv(p)
    z = pd.read_csv(q)
    pd.testing.assert_frame_equal(x, z, check_exact=False, atol=1e-14, rtol=1e-12)
    repro.append({'file': suffix, 'rows': len(x), 'match': True, 'exact_bytes': H(p) == H(q)})
pd.DataFrame(repro).to_csv(O / 'reproduction_check.csv', index=False)
X = []
cube = np.zeros((3, 14, 2, 30))
success = np.zeros((3, 14, 2, 30, 2), bool)
for i, y in enumerate(Y):
    s = pd.read_csv(R / f'structural_{y}.csv').set_index('tau')
    e = pd.read_csv(R / f'exact_{y}.csv').set_index('tau')
    r = pd.read_csv(R / f'solvers_{y}.csv')
    row = [s.loc[0.1, k] - s.loc[0.2, k] for k in ['NF_struct_5pct', 'FVC_all']]
    for j, a in enumerate(algs):
        seedset = []
        for k, t in enumerate([0.1, 0.2]):
            z = r[(r.algorithm == a) & (r.tau == t)].sort_values('rng_seed')
            assert len(z) == 30 and z.rng_seed.nunique() == 30 and z.feasible.all() and (z.n_evaluations == 600).all()
            seedset.append(z.rng_seed.to_numpy())
            v = z.lcoe_best.to_numpy() - e.loc[t, 'lcoe_star']
            cube[j, i, k] = v
            success[j, i, k] = v[:, None] / e.loc[t, 'lcoe_star'] <= np.array([0.005, 0.01])
        assert np.array_equal(*seedset)
        if i == 0:
            np.save(O / f'seeds_{a}.npy', seedset[0])
        else:
            assert np.array_equal(np.load(O / f'seeds_{a}.npy'), seedset[0])
        row.append(np.median(cube[j, i, 0]) - np.median(cube[j, i, 1]))
    X.append(row)
X = np.array(X)
assert np.allclose(X, pd.read_csv(A / 'A4_year_effects.csv')[cols], atol=1e-14, rtol=0)
rows = []
for j, n in enumerate(names):
    x = X[:, j]
    loo = np.array([np.median(np.delete(x, i)) for i in range(14)])
    pm = (x[:7][::-1] + x[7:]) / 2
    rows.append(dict(hypothesis=n, median=np.median(x), pre=np.median(x[:7]), post=np.median(x[7:]), pre_direction=sum(x[:7] * sign[j] > 0), post_direction=sum(x[7:] * sign[j] > 0), loo_min=loo.min(), loo_max=loo.max(), pair_direction=sum(pm * sign[j] > 0), pair_median=np.median(pm), wilcoxon=wilcoxon(x, method='exact').pvalue, sign_test=binomtest(sum(x > 0), 14, 0.5).pvalue))
df = pd.DataFrame(rows)
df['holm_wilcoxon'] = np.r_[multipletests(df.wilcoxon[:2], method='holm')[1], multipletests(df.wilcoxon[2:], method='holm')[1]]
df['holm_sign'] = np.r_[multipletests(df.sign_test[:2], method='holm')[1], multipletests(df.sign_test[2:], method='holm')[1]]
df.to_csv(O / 'independent_year_audit.csv', index=False)
rng = np.random.default_rng(20261216)
B = 10000
out = []
for j, a in enumerate(algs):
    ix = rng.integers(30, size=(B, 30))
    z = np.take(cube[j], ix, axis=-1)
    dd = np.median(z[:, 0], axis=-1) - np.median(z[:, 1], axis=-1)
    for L in [0, 2, 3]:
        if L:
            blocks = (rng.integers(0, 8 - L, size=(B, 2, int(np.ceil(7 / L))))[..., None] + np.arange(L)).reshape(B, 2, -1)[:, :, :7]
            blocks[:, 1, :] += 7
            yi = blocks.reshape(B, 14)
            v = np.median(dd[yi, np.arange(B)[:, None]], axis=1)
        else:
            v = np.median(dd, axis=0)
        out.append(dict(algorithm=a, block_length=L, median=np.median(v), low=np.quantile(v, 0.025), high=np.quantile(v, 0.975), direction_fraction=np.mean(v * sign[j + 2] > 0)))
pd.DataFrame(out).to_csv(O / 'shared_seed_sensitivity.csv', index=False)
res = []
for j, a in enumerate(algs):
    for k, eps in enumerate([0.005, 0.01]):
        d = success[j, :, 0, :, k].mean(axis=-1) - success[j, :, 1, :, k].mean(axis=-1)
        res.append(dict(algorithm=a, epsilon=eps, median=np.median(d), positive=sum(d > 0), negative=sum(d < 0), ties=sum(d == 0)))
pd.DataFrame(res).to_csv(O / 'secondary_success_audit.csv', index=False)
print(df.to_string(index=False))
print(pd.DataFrame(out).to_string(index=False))
print(pd.DataFrame(res).to_string(index=False))
rng = np.random.default_rng(20261217)
DD = []
for j in range(3):
    ix = rng.integers(30, size=(B, 30))
    z = np.take(cube[j], ix, axis=-1)
    DD.append(np.median(z[:, 0], axis=-1) - np.median(z[:, 1], axis=-1))
res = []
for a, b in [(0, 1), (0, 2), (1, 2)]:
    d = X[:, a + 2] - X[:, b + 2]
    z = DD[a] - DD[b]
    for L in [0, 2, 3]:
        if L:
            blocks = (rng.integers(0, 8 - L, size=(B, 2, int(np.ceil(7 / L))))[..., None] + np.arange(L)).reshape(B, 2, -1)[:, :, :7]
            blocks[:, 1, :] += 7
            yi = blocks.reshape(B, 14)
            v = np.median(z[yi, np.arange(B)[:, None]], axis=1)
        else:
            v = np.median(z, axis=0)
        res.append(dict(contrast=algs[a] + '-' + algs[b], block_length=L, observed_median=np.median(d), n_negative=sum(d < 0), low=np.quantile(v, 0.025), high=np.quantile(v, 0.975), negative_fraction=np.mean(v < 0)))
pd.DataFrame(res).to_csv(O / 'direct_algorithm_contrasts.csv', index=False)
print(pd.DataFrame(res).to_string(index=False))
