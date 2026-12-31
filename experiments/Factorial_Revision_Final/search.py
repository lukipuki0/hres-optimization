# Run the five finite-grid search strategies using a common request budget.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import numpy as np, pandas as pd, json, time
R = Path(__file__).resolve().parent
O = R / 'results'
N = 30
P = 20
B = 600
A = np.arange(N)
J = A[:, None]
K = np.arange(P)
CP = {20, 100, 200, 420, 600}
ALGS = ['RS', 'GWO', 'GA', 'PSO', 'DE']

def run(f, g, tau, b, alg, seed):
    nw = f.shape[0]
    ne = f.shape[1] // (31 if b else 1)
    up = np.array([nw - 1, ne - 1] + ([10, 2] if b else []))
    dim = len(up)
    rng = np.random.default_rng(seed)
    r = f.ravel()
    gg = g.ravel()
    F = gg <= tau + 1e-12
    ref = r[F].min() if F.any() else np.nan
    target = F & (r <= ref * 1.005 + 1e-12)
    merit = np.where(F, r, r.max() + 1 + np.maximum(gg - tau, 0) / tau)

    def decode(x):
        z = np.rint(np.clip(x, 0, up)).astype(int)
        i = z[..., 0] * ne + z[..., 1]
        return i * 31 + np.where(z[..., 2] == 0, 0, 1 + (z[..., 2] - 1) * 3 + z[..., 3]) if b else i
    lat = np.stack(np.meshgrid(*[np.arange(u + 1) for u in up], indexing='ij'), -1).reshape(-1, dim)
    keys = decode(lat)
    assert len(np.unique(keys)) == len(r)
    prob = target[keys].mean()
    x = rng.uniform(0, up, (N, P, dim))
    v = np.zeros_like(x)
    pbest = x.copy()
    ps = np.full((N, P), np.inf)
    leaders = np.zeros((N, 3, dim))
    ls = np.full((N, 3), np.inf)
    seen = np.zeros((N, len(r)), bool)
    unique = np.zeros(N, int)
    first = np.full(N, -1, int)
    firstu = first.copy()
    best = np.full(N, -1, int)
    bs = np.full(N, np.inf)
    rows = []
    oldx = x.copy()
    oldscore = ps.copy()
    for gen in range(30):
        if alg == 'RS':
            x = rng.integers(0, up + 1, size=(N, P, dim))
        x = np.clip(x, 0, up)
        idx = decode(x)
        s = merit[idx]
        for i in range(P):
            ix = idx[:, i]
            new = ~seen[A, ix]
            unique += new
            seen[A, ix] = True
            hit = target[ix] & (first < 0)
            first[hit] = gen * P + i + 1
            firstu[hit] = unique[hit]
            improve = s[:, i] < bs
            best[improve] = ix[improve]
            bs[improve] = s[:, i][improve]
        if (gen + 1) * P in CP:
            for i in range(N):
                rows.append(dict(algorithm=alg, replicate=i, seed=seed, budget=(gen + 1) * P, unique=unique[i], duplicates=(gen + 1) * P - unique[i], success=first[i] > 0, first_hit=first[i], first_hit_unique=firstu[i], reach100=unique[i] >= 100, hit_by100unique=0 < firstu[i] <= 100, final_feasible=F[best[i]], objective=r[best[i]], gap=r[best[i]] - ref if F[best[i]] else np.nan, theory=1 - (1 - prob) ** ((gen + 1) * P), target_proposal_mass=prob))
        if alg == 'PSO':
            improved = s < ps
            pbest = np.where(improved[..., None], x, pbest)
            ps = np.minimum(ps, s)
            gb = pbest[A, np.argmin(ps, axis=1)]
            v = 0.7298 * v + 1.49618 * rng.random(x.shape) * (pbest - x) + 1.49618 * rng.random(x.shape) * (gb[:, None, :] - x)
            x = x + v
        elif alg == 'DE':
            if gen > 0:
                accept = s <= oldscore
                x = np.where(accept[..., None], x, oldx)
                s = np.where(accept, s, oldscore)
            oldx = x.copy()
            oldscore = s.copy()
            rank = rng.random((N, P, P))
            rank[:, K, K] = np.inf
            don = np.argsort(rank, axis=2)[:, :, :3]
            a, c, d = [x[J, don[:, :, k]] for k in range(3)]
            mut = a + 0.5 * (c - d)
            mask = rng.random(x.shape) < 0.9
            mask[J, K[None, :], rng.integers(dim, size=(N, P))] = True
            x = np.where(mask, mut, x)
        elif alg == 'GWO':
            allx = np.concatenate([leaders, x], axis=1)
            alls = np.concatenate([ls, s], axis=1)
            order = np.argsort(alls, axis=1, kind='stable')[:, :3]
            leaders = allx[J, order]
            ls = alls[J, order]
            a = 2 * (1 - gen / 29)
            shape = (N, 3, P, dim)
            x = (leaders[:, :, None, :] - (2 * a * rng.random(shape) - a) * np.abs(2 * rng.random(shape) * leaders[:, :, None, :] - x[:, None, :, :])).mean(1)
        elif alg == 'GA':
            elite = x[J, np.argsort(s, axis=1, kind='stable')[:, :2]]
            pars = []
            for _ in range(2):
                cand = np.argsort(rng.random((N, P - 2, P)), axis=2)[:, :, :3]
                win = np.take_along_axis(cand, np.argmin(s[A[:, None, None], cand], axis=2)[..., None], axis=2)[..., 0]
                pars.append(x[J, win])
            a, c = pars
            low = np.minimum(a, c)
            high = np.maximum(a, c)
            span = high - low
            child = np.where(rng.random((N, P - 2, 1)) < 0.9, low - 0.5 * span + rng.random(a.shape) * 2 * span, a)
            child += np.where(rng.random(child.shape) < 0.1, rng.normal(0, 0.1 * up, child.shape), 0)
            x = np.concatenate([elite, child], axis=1)
    return pd.DataFrame(rows)

def main():
    assert json.loads((O / 'structural_manifest.json').read_text())['status'] == 'PASS'
    out = []
    for yr in list(range(2001, 2008)) + list(range(2009, 2016)):
        t = time.monotonic()
        for b in [0, 1]:
            for d in [0, 1]:
                z = np.load(O / f'grid_{yr}_{b}{d}.npz')
                for dom in [0, 1]:
                    cols = z['e'] >= 50 if dom else np.ones(len(z['e']), bool)
                    f = z['f'][::2][:, cols]
                    g = z['g'][::2][:, cols]
                    for tau in [0.1, 0.2]:
                        for a, alg in enumerate(ALGS):
                            q = run(f, g, tau, b, alg, 202612290 + a)
                            q['year'] = yr
                            q['tau'] = tau
                            q['domain'] = dom
                            q['battery'] = b
                            q['dispatch'] = d
                            out.append(q)
        print(yr, 'PASS', round(time.monotonic() - t, 1), 's', flush=True)
    p = pd.concat(out, ignore_index=True)
    assert len(p) == 14 * 8 * 2 * 5 * 30 * 5
    assert (p.unique + p.duplicates == p.budget).all()
    assert (p.unique <= p.budget).all()
    assert (p.success == (p.first_hit > 0)).all()
    p.to_csv(O / 'search_checkpoints.csv.gz', index=False, compression='gzip')
    keys = ['year', 'tau', 'domain', 'battery', 'dispatch', 'algorithm', 'budget']
    q = p.groupby(keys).agg(success=('success', 'mean'), median_gap=('gap', 'median'), feasible=('final_feasible', 'mean'), median_unique=('unique', 'median'), median_duplicates=('duplicates', 'median'), reach100=('reach100', 'mean'), hit_by100unique=('hit_by100unique', 'mean'), theory=('theory', 'first')).reset_index()
    q.to_csv(O / 'search_summary.csv', index=False)
    (O / 'search_manifest.json').write_text(json.dumps(dict(status='PASS', runs=len(p[p.budget == 600]), requests=int(p[p.budget == 600].budget.sum()), n_checkpoints=len(p)), indent=2))
if __name__ == '__main__':
    main()
