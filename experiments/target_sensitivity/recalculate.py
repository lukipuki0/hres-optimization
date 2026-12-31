# Reclassify archived designs and incumbents at four economic tolerances.
# Public release: formatting only; numerical operations and settings unchanged.

"""Reanalyse existing factorial grids and search checkpoints (no dispatch reruns).
Usage: python recalculate.py /path/to/Factorial_Revision_Final /path/to/Revision_Controles
Outputs are written beside this script. Requires numpy, pandas.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd, json
O = Path(__file__).resolve().parent
F = Path(sys.argv[1])
C = Path(sys.argv[2])
P = F / 'results'
years = [*range(2001, 2008), *range(2009, 2016)]
epsilons = [0.005, 0.01, 0.02, 0.05]
eta = 1e-12
profiles = []
matched = []
curtailed = []
for y in years:
    z = {(b, d): dict(np.load(P / f'grid_{y}_{b}{d}.npz')) for b in (0, 1) for d in (0, 1)}
    for step in (5, 10):
        for tau in (0.1, 0.2):
            for dom in (0, 1):
                for d in (0, 1):
                    v = {}
                    for b in (0, 1):
                        q = z[b, d]
                        mask = q['e'] >= 50 if dom else np.ones(len(q['e']), bool)
                        f, g, l, gr = (q[k][::step // 5][:, mask] for k in ('f', 'g', 'load', 'grid'))
                        feasible = g <= tau + eta
                        assert feasible.any()
                        ref = f[feasible].min()
                        v[b] = (f, g, feasible, ref)
                        for eps in epsilons:
                            target = feasible & (f <= ref * (1 + eps) + eta)
                            profiles.append(dict(year=y, step=step, tau=tau, domain=dom, battery=b, dispatch=d, eps=eps, n=f.size, reference=ref, K=int(target.sum()), mass=target.mean(), FR=feasible.mean()))
                        if step == 5 and (dom, b, d) in ((0, 0, 0), (1, 1, 1)):
                            assert np.all(l + gr > 0)
                            assert np.all(g >= 0)
                            adjusted = gr * np.where(g > tau, tau / np.maximum(g, 1e-300), 1.0)
                            den = l + adjusted
                            assert np.all(den > 0)
                            ff = f * (l + gr) / den
                            gp = np.minimum(g, tau)
                            assert np.all(ff >= f - 1e-12) and np.all(gp <= tau)
                            assert np.allclose(ff[feasible & (g <= tau)], f[feasible & (g <= tau)], rtol=0, atol=1e-12)
                            assert ff.min() <= ref + 1e-12
                            curtailed.append(dict(year=y, tau=tau, model='Li-R' if b == 0 else 'EXT', n=f.size, original_ref=ref, curtail_ref=ff.min(), original_FR=feasible.mean(), curtail_FR=1.0, n_affected=int((g > tau).sum()), n_zero_den=int((den <= 0).sum())))
                    if step == 10:
                        f, g, ok, ref = v[1]
                        kshape = v[0][0].shape
                        assert f.size == 31 * np.prod(kshape)
                        for eps in epsilons:
                            cut = v[0][3] * (1 + eps)
                            k = (ok & (f <= cut + eta)).reshape(*kshape, 31).sum(axis=-1)
                            p = 1 - np.prod(1 - k / 31)
                            matched.append(dict(year=y, tau=tau, domain=dom, dispatch=d, eps=eps, n_pairs=k.size, expanded_common_count=int(k.sum()), probability=p, expected_count=k.sum() / 31))
p = pd.DataFrame(profiles)
p.to_csv(O / 'target_sensitivity.csv', index=False)
m = pd.DataFrame(matched)
m.to_csv(O / 'matched_common_probability.csv', index=False)
c = pd.DataFrame(curtailed)
c.to_csv(O / 'curtailment.csv', index=False)
old = pd.read_csv(P / 'profiles.csv').query('year != 2008').rename(columns={'wind_step': 'step', 'target_count': 'K', 'target_mass': 'mass'})
keys = ['year', 'step', 'tau', 'domain', 'battery', 'dispatch']
q = p.query('eps==0.005').merge(old, on=keys, suffixes=('_new', '_old'), validate='one_to_one')
assert len(q) == len(old) == 448
for col in ('n', 'K', 'mass', 'FR', 'reference'):
    np.testing.assert_allclose(q[col + '_new'], q[col + '_old'], rtol=0, atol=1e-12)
s = pd.read_csv(P / 'search_checkpoints.csv.gz')
assert len(s) == 168000
s0 = s.merge(p.query('step==10 and eps==0.005')[keys[:1] + keys[2:] + ['reference']], on=keys[:1] + keys[2:], validate='many_to_one')
assert len(s0) == len(s)
rr = []
for eps in epsilons:
    x = s0.copy()
    x['hit'] = x.final_feasible.astype(bool) & (x.objective <= x.reference * (1 + eps) + eta)
    if eps == 0.005:
        assert (x.hit == x.success).all()
    a = x.groupby(['year', 'tau', 'domain', 'battery', 'dispatch', 'algorithm', 'budget']).hit.mean().reset_index()
    a['eps'] = eps
    rr.append(a)
succ = pd.concat(rr)
succ.to_csv(O / 'search_sensitivity.csv', index=False)

def effects(data, keys, metric):
    a = data.groupby(keys + ['battery'])[metric].mean().unstack('battery')
    return (100 * (a[1] - a[0])).rename('effect_pp').reset_index()
e = effects(p, ['year', 'step', 'tau', 'eps'], 'mass')
e.to_csv(O / 'target_effects.csv', index=False)
se = effects(succ, ['year', 'tau', 'algorithm', 'budget', 'eps'], 'hit')
se.to_csv(O / 'search_effects.csv', index=False)
print('GATES: 448 original profiles and 168000 original checkpoint indicators reproduced')
print('Target count and mass, pooled restricted 10MW tau20')
print(p.query('domain==1 and step==10 and tau==0.2').groupby(['eps', 'battery'])[['K', 'mass']].median().to_string())
print('Negative mass effects:', int((e.effect_pp < 0).sum()), '/', len(e))
print('Search median contrasts at 100')
print(se.query('budget==100 and tau==0.2').groupby(['algorithm', 'eps']).effect_pp.median().unstack().to_string())
print('Exact matched probabilities, restricted tau20, pooled annual-policy')
print(m.query('domain==1 and tau==0.2').groupby('eps').probability.median())
mm = pd.read_csv(C / 'results/matched.csv').query('domain==1 and tau==0.2 and type=="stratified_subset"')
print('Empirical matched probability:', mm.assign(hit=mm.common_count > 0).groupby(['year', 'dispatch']).hit.mean().median())
print('Curtailment:')
print(c.groupby(['model', 'tau'])[['original_ref', 'curtail_ref', 'original_FR', 'curtail_FR']].median().to_string())
print('Checkpoints with feasible incumbents:', s0.final_feasible.sum(), '/', len(s0))
print('No new dispatch or search runs.')
(O / 'verification.json').write_text(json.dumps(dict(original_profiles_reproduced=len(q), checkpoint_indicators_reproduced=len(s), negative_mass_effects=int((e.effect_pp < 0).sum()), mass_effects=len(e), new_dispatch_runs=0, new_search_runs=0, matched_conditions=len(m), curtailment_profiles=len(c)), indent=2))
