# Replay random search and compare its success with exact target probabilities.
# Public release: formatting only; numerical operations and settings unchanged.

"""Reproduce archived random-search target hits and unique counts, then
check the discrete proposal law on 10,000 new sequences per condition.
Usage: python audit_random_sampling.py /path/to/Manuscript_A_E5_Experimentacion.zip
No energy simulations; uses archived finite-grid oracle values.
"""
import sys, zipfile
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import binomtest
z = zipfile.ZipFile(sys.argv[1])
rd = lambda f: pd.read_csv(z.open('results/' + f + '.csv'))
s = rd('solver_checkpoints')
s = s[s.algorithm == 'random']
p = rd('profiles')
li = rd('li_grid_5MW')
li = li[li.wind_mw % 10 == 0].reset_index(drop=True)
ext = rd('p0_grid_10MW')
rows = []
replay = []
for name, d in [('Li-R', li), ('P0-grid', ext)]:
    w = np.sort(d.wind_mw.unique())
    e = np.sort(d.electrolyzer_mw.unique())
    isp = name == 'P0-grid'
    dims = [len(w), len(e)] + ([11, 3] if isp else [])
    idx = {tuple(row): i for i, row in enumerate(d[['wind_mw', 'electrolyzer_mw'] + (['battery_mw', 'battery_duration_h'] if isp else [])].to_numpy())}
    mapping = np.empty(dims, int)
    for k in np.ndindex(*dims):
        key = (w[k[0]], e[k[1]]) + ((k[2] * 5.0, 0.0 if k[2] == 0 else [1.0, 2.0, 4.0][k[3]]) if isp else ())
        mapping[k] = idx[key]
    for tau in [0.1, 0.2]:
        ref = p[(p.model == name) & (p.tau == tau)].reference.iloc[0]
        tar = (d.agsr.to_numpy() <= tau + 1e-12) & (d.lcoe_cny_per_kwh.to_numpy() <= ref * 1.005 + 1e-12)
        t = tar[mapping]
        q = t.mean()
        ss = s[(s.model == name) & (s.tau == tau)]
        for seed, g in ss.groupby('seed'):
            rng = np.random.default_rng(int(seed))
            seq = np.array([rng.integers(np.array(dims)) for _ in range(600)])
            keys = mapping[tuple(seq.T)]
            hits = tar[keys]
            for row in g.itertuples():
                b = row.n_evaluations
                got = hits[:b].any()
                original = row.feasible and row.best_score <= row.reference * 1.005 + 1e-12
                replay.append(dict(model=name, tau=tau, seed=seed, budget=b, hit_match=got == original, unique_match=len(np.unique(keys[:b])) == row.n_unique_evaluations))
        seed = 2026122901 + int(tau * 100) + 100 * isp
        rng = np.random.default_rng(seed)
        B = [20, 100, 200, 420, 600]
        cnt = np.zeros(5, int)
        n = 10000
        for j in range(0, n, 200):
            draws = rng.integers(0, t.size, size=(200, 600))
            h = t.ravel()[draws]
            cnt += np.maximum.accumulate(h, axis=1)[:, np.array(B) - 1].sum(axis=0)
        for b, c in zip(B, cnt):
            prob = float(1 - (1 - q) ** b)
            g = ss[ss.n_evaluations == b]
            old = int((g.feasible & (g.best_score <= g.reference * 1.005 + 1e-12)).sum())
            rows.append(dict(model=name, tau=tau, budget=b, proposal_mass=q, predicted=prob, archived_hits=old, archived_n=len(g), new_hits=c, new_n=n, new_rate=c / n, seed=seed, binomial_p_two_sided=binomtest(int(c), n, prob).pvalue))
out = Path(__file__).resolve().parent
r = pd.DataFrame(replay)
assert len(r) == 600 and r[['hit_match', 'unique_match']].all().all()
r.to_csv(out / 'random_replay_checks.csv', index=False)
pd.DataFrame(rows).to_csv(out / 'random_sampling_results.csv', index=False)
print('Replay: 600/600 checkpoints. New sequences: 40,000.')
