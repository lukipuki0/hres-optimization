# Compare export and post-dispatch curtailment using archived energy balances.
# Public release: formatting only; numerical operations and settings unchanged.

"""Post-hoc algebraic factorial sensitivity; no new dispatch or search.
Usage: python recalculate_policy.py FACTORIAL_RESULTS BOUNDS_CSV
Inputs: extracted Manuscript_A_Factorial_Reproducibilidad.zip/results,
Revision_Controles/results/bounds.csv from Manuscript_A_Controles_Reproducibilidad.zip.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd
P = Path(sys.argv[1])
out = Path(__file__).parent
eta = 1e-12
rows = []
Y = [*range(2001, 2008), *range(2009, 2016)]
for y in Y:
    z = {(b, d): dict(np.load(P / f'grid_{y}_{b}{d}.npz')) for b in (0, 1) for d in (0, 1)}
    for step in (5, 10):
        for tau in (0.1, 0.2):
            for policy in ('export', 'curtail'):
                cells = {}
                for dom in (0, 1):
                    for b in (0, 1):
                        for d in (0, 1):
                            q = z[b, d]
                            mask = q['e'] >= 50 if dom else np.ones(len(q['e']), bool)
                            f, g, l, gr = (q[k][::step // 5][:, mask] for k in ('f', 'g', 'load', 'grid'))
                            assert np.isfinite(f).all() and (g >= 0).all() and (l + gr > 0).all()
                            ok = g <= tau + eta
                            if policy == 'curtail':
                                adj = gr * np.where(g > tau, tau / np.maximum(g, 1e-300), 1.0)
                                assert (l + adj > 0).all()
                                ff = f * (l + gr) / (l + adj)
                                assert (ff >= f - eta).all() and np.allclose(ff[g <= tau], f[g <= tau], rtol=0, atol=eta)
                                assert ff.min() <= f[ok].min() + eta
                                f = ff
                                ok = np.ones_like(ok)
                            cells[dom, b, d] = (f, ok, f[ok].min())
                common = cells[0, 0, 0][2]
                for (dom, b, d), (f, ok, ref) in cells.items():
                    for eps in (0.005, 0.01, 0.02, 0.05):
                        target = ok & (f <= ref * (1 + eps) + eta)
                        common_target = ok & (f <= common * (1 + eps) + eta)
                        if b:
                            a = target.reshape(f.shape[0], -1, 31)
                            p = (a.sum() + 2 * a[:, :, 0].sum()) / (f.size / 31 * 33)
                        else:
                            p = target.mean()
                        rows.append(dict(year=y, step=step, tau=tau, policy=policy, domain=dom, battery=b, dispatch=d, eps=eps, n=f.size, FR=ok.mean(), reference=ref, K=int(target.sum()), mass=target.mean(), common_K=int(common_target.sum()), common_mass=common_target.mean(), rs100=1 - (1 - p) ** 100))
a = pd.DataFrame(rows)
a.to_csv(out / 'policy_profiles.csv', index=False)
old = pd.read_csv(P / 'profiles.csv').query('year!=2008').rename(columns={'wind_step': 'step', 'target_count': 'K', 'target_mass': 'mass'})
keys = ['year', 'step', 'tau', 'domain', 'battery', 'dispatch']
chk = a.query('eps==0.005 and policy=="export"').merge(old, on=keys, suffixes=('_new', '_old'), validate='one_to_one')
assert len(chk) == 448
for c in ('n', 'FR', 'reference', 'K', 'mass'):
    np.testing.assert_allclose(chk[c + '_new'], chk[c + '_old'], rtol=0, atol=eta)
ss = pd.read_csv(P / 'search_summary.csv').query('algorithm=="RS" and budget==100')
chk = a.query('step==10 and eps==0.005 and policy=="export"').merge(ss, on=['year', 'tau', 'domain', 'battery', 'dispatch'], validate='one_to_one')
assert len(chk) == 224
np.testing.assert_allclose(chk.rs100, chk.theory, rtol=0, atol=eta)
chk['obs_effect_input'] = 100 * chk.success
obs = chk.groupby(['year', 'tau', 'battery']).success.mean().unstack()
obs = 100 * (obs[1] - obs[0])
print('RS observed median effects:', obs.groupby('tau').median().to_dict())
rows = []
for key, q in a.groupby(['year', 'step', 'tau', 'policy', 'eps']):
    for fac in ['domain', 'battery', 'dispatch']:
        for metric in ['FR', 'mass', 'common_mass', 'rs100', 'reference']:
            m = q.groupby(fac)[metric].mean()
            rows.append(dict(zip(['year', 'step', 'tau', 'policy', 'eps'], key), factor=fac, metric=metric, effect=(m[1] - m[0]) * (1 if metric == 'reference' else 100)))
e = pd.DataFrame(rows)
e.to_csv(out / 'policy_effects.csv', index=False)
s = e.groupby(['step', 'tau', 'policy', 'eps', 'factor', 'metric']).effect.agg(['median', 'min', 'max']).reset_index()
s.to_csv(out / 'policy_effect_summary.csv', index=False)
b = pd.read_csv(sys.argv[2])
b = b.groupby(['battery', 'tau'])[['n', 'pruned', 'actual_infeasible', 'low_n', 'low_pruned']].sum().reset_index()
b['fraction_domain'] = b.pruned / b.n
b['fraction_infeasible'] = b.pruned / b.actual_infeasible
b.to_csv(out / 'screening_totals.csv', index=False)
print('PASS: 448 baseline profiles and 224 RS theoretical probabilities reproduced; 448 curtailment cell profiles, four tolerances each.')
print(s.query('step==10 and eps==0.005 and factor=="battery"').to_string(index=False))
print(b.to_string(index=False))
