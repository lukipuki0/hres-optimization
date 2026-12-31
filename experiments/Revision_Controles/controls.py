# Construct matched-cardinality subsets and permuted-grid search controls.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import sys, json
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent
O = R / 'results'
F = R.parent / 'Factorial_Revision_Final'
sys.path.insert(0, str(F))
from search import run, ALGS
Y = [*range(2001, 2008), *range(2009, 2016)]
rng = np.random.default_rng(781291)
rows = []
null = []

def metrics(f, g, t, cut):
    F = g <= t + 1e-12
    ref = np.min(f[F]) if F.any() else np.nan
    K = int((F & (f <= ref * 1.005 + 1e-12)).sum()) if F.any() else None
    return dict(n=f.size, n_feasible=int(F.sum()), FR=F.mean(), reference=ref, target_count=K, target_mass=K / f.size if K is not None else np.nan, common_count=int((F & (f <= cut + 1e-12)).sum()), common_mass=(F & (f <= cut + 1e-12)).mean())
for yr in Y:
    for d in (0, 1):
        L = np.load(F / 'results' / f'grid_{yr}_0{d}.npz')
        E = np.load(F / 'results' / f'grid_{yr}_1{d}.npz')
        for dom in (0, 1):
            i = L['e'] >= 50 if dom else np.ones(len(L['e']), bool)
            j = E['e'] >= 50 if dom else np.ones(len(E['e']), bool)
            lf = L['f'][::2][:, i]
            lg = L['g'][::2][:, i]
            ef = E['f'][::2][:, j].reshape(*lf.shape, 31)
            eg = E['g'][::2][:, j].reshape(*lf.shape, 31)
            choices = rng.integers(0, 31, (100, *lf.shape))
            xs = np.take_along_axis(np.broadcast_to(ef, (100, *ef.shape)), choices[..., None], axis=-1)[..., 0]
            ys = np.take_along_axis(np.broadcast_to(eg, (100, *eg.shape)), choices[..., None], axis=-1)[..., 0]
            for t in (0.1, 0.2):
                cut = lf[lg <= t + 1e-12].min() * 1.005
                key = dict(year=yr, domain=dom, dispatch=d, tau=t)
                for typ, k, f, g in [('linked', -1, lf, lg), ('expanded', -1, ef, eg)] + [('fixed_slice', k, ef[:, :, k], eg[:, :, k]) for k in range(31)] + [('stratified_subset', k, xs[k], ys[k]) for k in range(100)]:
                    rows.append(dict(**key, type=typ, rep=k, **metrics(f, g, t, cut)))
                if dom != 1 or t != 0.2:
                    continue
                for b, f, g in [(0, lf, lg), (1, ef.reshape(ef.shape[0], -1), eg.reshape(eg.shape[0], -1))]:
                    ff = f.ravel()
                    gg = g.ravel()
                    weights = np.where(np.arange(len(ff)) % 31 == 0, 3, 1) if b else np.ones(len(ff), int)
                    groups = [np.flatnonzero(weights == w) for w in np.unique(weights)]
                    for rep in range(5):
                        ix = np.arange(len(ff))
                        for group in groups:
                            ix[group] = rng.permutation(group)
                        sf = ff[ix].reshape(f.shape)
                        sg = gg[ix].reshape(g.shape)
                        assert np.array_equal(weights, weights[ix])
                        assert metrics(f, g, t, cut) == metrics(sf, sg, t, cut)
                        for a, alg in enumerate(ALGS):
                            q = run(sf, sg, t, b, alg, 202612290 + a)
                            null.extend((dict(**key, battery=b, permutation=rep, algorithm=alg, budget=bud, success=float(q.loc[q.budget == bud, 'success'].mean()), theory=float(q.loc[q.budget == bud, 'theory'].iloc[0])) for bud in (100, 600)))
    print(yr, 'done', flush=True)
    pd.DataFrame(rows).to_csv(O / 'matched.csv', index=False)
    pd.DataFrame(null).to_csv(O / 'permuted.csv', index=False)
p = pd.read_csv(F / 'results' / 'search_checkpoints.csv.gz')
p = p[p.budget == 600].copy()
p['n'] = np.where(p.domain == 0, 420, 231) * np.where(p.battery == 0, 1, 31)
rr = []
for fraction in [0.01, 0.02, 0.04]:
    q = p.copy()
    q['relative_requests'] = np.maximum(1, np.floor(q.n * fraction)).astype(int)
    assert q.relative_requests.max() <= 600
    q['hit'] = (q.first_hit > 0) & (q.first_hit <= q.relative_requests)
    q['fraction'] = fraction
    rr.append(q.groupby(['year', 'tau', 'domain', 'battery', 'dispatch', 'algorithm', 'fraction', 'relative_requests']).hit.mean().reset_index())
pd.concat(rr).to_csv(O / 'relative_budget.csv', index=False)
print('PASS', len(rows), len(null), flush=True)
