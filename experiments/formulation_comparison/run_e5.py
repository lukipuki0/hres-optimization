# Reconstruct the published sizing formulation and compare both finite grids.
# Public release: formatting only; numerical operations and settings unchanged.

import os, json, contextlib, io, hashlib, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy.spatial import cKDTree
from types import SimpleNamespace
ROOT = Path(__file__).resolve().parent
P = ROOT / 'source' / 'Manuscript_A_A4_holdout_package'
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
os.chdir(P)
nb = json.loads((P / 'H2_HRES_trabajo(1).ipynb').read_text())
ns = {}
for i in [2, 4, 6, 8, 10, 13, 16, 18, 20, 28, 30, 33, 37, 43, 59, 60]:
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(''.join(nb['cells'][i]['source']), f'cell{i}', 'exec'), ns)
sys.path.insert(0, str(P))
import holdout_structural_profile as st
cfg = ns['I1'].config
hourly = ns['hourly']
cache = ns['as_profile_cache'](hourly, cfg)
TAUS = [0.1, 0.15, 0.2, 0.25, 0.3]
BUDGETS = [20, 100, 200, 420, 600]
cases = []
for w, e, b, pub in [(190, 95, 30, 0.2692), (120, 80, 25, 0.2886), (60, 85, 27.5, 0.3617)]:
    r = ns['simulate_base'](cache, w, 200 - w, e, cfg)
    d = r.to_dict()
    d.update(published_lcoe=pub, published_battery_mw=b, lcoe_error_pct=(r.lcoe_cny_per_kwh / pub - 1) * 100)
    cases.append(d)
pd.DataFrame(cases).to_csv(OUT / 'published_cases.csv', index=False)
print('cases', pd.DataFrame(cases)[['wind_mw', 'electrolyzer_mw', 'battery_mw', 'agsr', 'lcoe_cny_per_kwh', 'lcoe_error_pct', 'feasible']].to_string(index=False), flush=True)
Wfine = np.arange(0, 201, 5.0)
E = np.arange(5, 101, 5.0)
rows = []
for w in Wfine:
    for e in E:
        rows.append(ns['simulate_base'](cache, w, 200 - w, e, cfg).to_dict())
li = pd.DataFrame(rows)
li.to_csv(OUT / 'li_grid_5MW.csv', index=False)
W = np.arange(0, 201, 10.0)
cats = ns['mixed_catalog_arrays'](cfg)
units, ec, bc, hc = cats
L, A, _ = ns['simulate_mixed_grid'](hourly, cfg, W, cats)
print('P0 grid shape', L.shape, flush=True)
rng = np.random.default_rng(20261217)
checks = []
for iw, j in zip(rng.integers(len(W), size=30), rng.integers(len(ec), size=30)):
    r = ns['simulate_mixed'](cache, W[iw], int(units[j]), float(bc[j]), float(hc[j]), cfg)
    checks.append(dict(wind_mw=W[iw], electrolyzer_mw=ec[j], battery_mw=bc[j], duration_h=hc[j], lcoe_error=abs(r.lcoe_cny_per_kwh - L[iw, j]), agsr_error=abs(r.agsr - A[iw, j])))
pd.DataFrame(checks).to_csv(OUT / 'p0_scalar_checks.csv', index=False)
assert max((d['lcoe_error'] for d in checks)) < 1e-10 and max((d['agsr_error'] for d in checks)) < 1e-10
p0 = pd.DataFrame(dict(wind_mw=np.repeat(W, len(ec)), pv_mw=np.repeat(200 - W, len(ec)), electrolyzer_mw=np.tile(ec, len(W)), battery_mw=np.tile(bc, len(W)), battery_duration_h=np.tile(hc, len(W)), battery_mwh=np.tile(bc * hc, len(W)), lcoe_cny_per_kwh=L.ravel(), agsr=A.ravel()))
p0.to_csv(OUT / 'p0_grid_10MW.csv', index=False)

def li_walk(arr, seed, kind):
    rng = np.random.default_rng(seed)
    nw, ne = arr.shape
    jw = max(1, int(round(0.05 * (nw - 1))))
    out = []
    cross = 0
    total = 0
    for _ in range(100):
        i = int(rng.integers(nw))
        j = int(rng.integers(ne))
        prev = arr[i, j]
        vals = []
        for _ in range(500):
            vals.append(float(arr[i, j]))
            dim = int(rng.integers(2))
            if dim == 0:
                i = max(0, min(nw - 1, i + (-jw if rng.random() < 0.5 else jw)))
            else:
                opts = [k for k in (j - 1, j + 1) if 0 <= k < ne]
                if opts:
                    j = opts[int(rng.integers(len(opts)))]
            cur = arr[i, j]
            cross += int(cur != prev)
            total += 1
            prev = cur
        if kind == 'ac' and np.std(vals[:-1]) > 1e-15 and (np.std(vals[1:]) > 1e-15):
            out.append(np.corrcoef(vals[:-1], vals[1:])[0, 1])
    return cross / total if kind == 'cross' else float(np.mean(out))

def li_nf(F):
    nw, ne = F.shape
    jw = max(1, int(round(0.05 * (nw - 1))))
    vals = []
    for i, j in zip(*np.where(F)):
        n = [(a, b) for a, b in [(i - jw, j), (i + jw, j), (i, j - 1), (i, j + 1)] if 0 <= a < nw and 0 <= b < ne]
        if n:
            vals.append(np.mean([F[a, b] for a, b in n]))
    return np.mean(vals) if vals else np.nan

def describe(label, df, is_p0=False):
    ww = np.sort(df.wind_mw.unique())
    ne = len(df) // len(ww)
    l = df.lcoe_cny_per_kwh.to_numpy().reshape(len(ww), ne)
    a = df.agsr.to_numpy().reshape(l.shape)
    X = df[['wind_mw', 'electrolyzer_mw'] + (['battery_mw', 'battery_mwh'] if is_p0 else [])].to_numpy()
    X = (X - X.min(0)) / np.maximum(X.max(0) - X.min(0), 1e-12)
    ac = np.array([st.ac1_one(l, cfg, cats, s) if is_p0 else li_walk(l, s, 'ac') for s in st.AC1_SEEDS])
    raw = spearmanr(l.ravel(), a.ravel()).statistic
    out = []
    for tau in TAUS:
        F = a <= tau + 1e-12
        f = F.ravel()
        v = np.maximum(a.ravel() - tau, 0) / tau
        if f.any():
            idx = np.where(f)[0][np.argmin(l.ravel()[f])]
            best = df.iloc[idx]
            optimum = float(best.lcoe_cny_per_kwh)
            near = ((l.ravel() <= optimum * 1.005 + 1e-12) & f).sum()
            near1 = ((l.ravel() <= optimum * 1.01 + 1e-12) & f).sum()
        else:
            best = None
            optimum = np.nan
            near = near1 = 0
        if f.any() and (~f).any():
            dist = cKDTree(X[f]).query(X[~f], k=1)[0]
            vdc = spearmanr(v[~f], dist).statistic
            med = np.median(dist)
            q90 = np.quantile(dist, 0.9)
        else:
            vdc = med = q90 = np.nan
        out.append(dict(model=label, tau=tau, n=len(df), n_feasible=int(f.sum()), FR=f.mean(), NF=st.nf_struct(F, ww, cfg, cats) if is_p0 and f.any() else li_nf(F) if not is_p0 else np.nan, RFBC=st.rfbc(F, cfg, cats) if is_p0 else li_walk(F, st.RFBC_SEED, 'cross'), AC1=ac.mean(), AC1_sd=ac.std(ddof=1), FVC=spearmanr(l.ravel(), v).statistic if np.std(v) > 0 else np.nan, raw_f_agsr=raw, VDC=vdc, nearest_feas_median=med, nearest_feas_q90=q90, reference=optimum, best_wind=best.wind_mw if best is not None else np.nan, best_E=best.electrolyzer_mw if best is not None else np.nan, best_B=best.battery_mw if best is not None else np.nan, best_duration=best.battery_duration_h if best is not None else np.nan, near_05_count=near, near_1_count=near1))
    return out
native = li[li.wind_mw % 10 == 0].reset_index(drop=True)
common = native[native.electrolyzer_mw >= 50].reset_index(drop=True)
profiles = []
for label, df, ip in [('Li-R', native, False), ('Li-R-E>=50', common, False), ('Li-R-5MW', li, False), ('P0-grid', p0, True)]:
    profiles += describe(label, df, ip)
    print('profile', label, flush=True)
pr = pd.DataFrame(profiles)
pr.to_csv(OUT / 'profiles.csv', index=False)
print(pr[['model', 'tau', 'n', 'n_feasible', 'NF', 'FVC', 'reference', 'best_wind', 'best_E']].to_string(index=False), flush=True)

class GridSpace:

    def __init__(self, df, is_p0):
        self.is_p0 = is_p0
        self.w = np.sort(df.wind_mw.unique())
        self.e = np.sort(df.electrolyzer_mw.unique())
        self.lower = np.array([0, 0, 0, 0] if is_p0 else [0, 0], float)
        self.upper = np.array([len(self.w) - 1, len(self.e) - 1, 10, 2] if is_p0 else [len(self.w) - 1, len(self.e) - 1], float)
        self.n_dimensions = len(self.lower)
        self.index = {tuple(map(float, k)): j for j, k in enumerate(df[['wind_mw', 'electrolyzer_mw'] + (['battery_mw', 'battery_duration_h'] if is_p0 else [])].itertuples(index=False, name=None))}

    def sample(self, rng, size):
        return rng.uniform(self.lower, self.upper, size=(size, self.n_dimensions))

    def clip(self, x):
        return np.clip(x, self.lower, self.upper)

    def key(self, x):
        z = np.rint(self.clip(x)).astype(int)
        k = [self.w[z[0]], self.e[z[1]]]
        if self.is_p0:
            k.extend([z[2] * 5.0, 0.0 if z[2] == 0 else (1.0, 2.0, 4.0)[z[3]]])
        return self.index[tuple(k)]

class Oracle:

    def __init__(self, df, tau, is_p0):
        self.config = cfg
        self.space = GridSpace(df, is_p0)
        self.rs = []
        self.reset_counter()
        for d in df.itertuples(index=False):
            v = max(0.0, (d.agsr - tau) / tau)
            feasible = d.agsr <= tau + 1e-12
            r = SimpleNamespace(wind_mw=d.wind_mw, pv_mw=d.pv_mw, electrolyzer_mw=d.electrolyzer_mw, n_electrolyzer_units=int(d.electrolyzer_mw / 5), battery_mw=d.battery_mw, battery_mwh=d.battery_mwh, battery_duration_h=d.battery_duration_h, feasible=feasible, agsr=d.agsr, electrolyzer_cf=np.nan, lcoe_cny_per_kwh=d.lcoe_cny_per_kwh, lcoh_cny_per_kg=np.nan, total_normalized_violation=v)
            self.rs.append(ns['Evaluation'](None, r))

    def reset_counter(self):
        self.n_requests = 0
        self.n_simulations = 0
        self.n_duplicates = 0
        self.seen = set()

    @property
    def n_evaluations(self):
        return self.n_requests

    def evaluate(self, x):
        k = self.space.key(x)
        self.n_requests += 1
        if k in self.seen:
            self.n_duplicates += 1
        else:
            self.seen.add(k)
            self.n_simulations += 1
        return self.rs[k]

class GridRandom(ns['Optimizer']):
    name = 'random'

    def _search(self):
        for i in range(self.budget):
            self._evaluate(self.rng.integers(self.space.upper.astype(int) + 1))
            if (i + 1) % self.config.population == 0:
                self._record((i + 1) // self.config.population)

class GridEnumeration(ns['Optimizer']):
    name = 'enumeration'

    def _search(self):
        order = self.rng.permutation(len(self.space.index))
        n = len(order)
        for i in range(self.budget):
            j = int(order[min(i, n - 1)])
            o = self.objective
            o.n_requests += 1
            if j in o.seen:
                o.n_duplicates += 1
            else:
                o.seen.add(j)
                o.n_simulations += 1
            ev = o.rs[j]
            if ns['better'](ev, self.best):
                self.best = ev
            if (i + 1) % self.config.population == 0:
                self._record((i + 1) // self.config.population)
solvers = []
hist = []
for label, df, ip in [('Li-R', native, False), ('P0-grid', p0, True)]:
    for tau in [0.1, 0.2]:
        o = Oracle(df, tau, ip)
        ref = pr.loc[(pr.model == label) & (pr.tau == tau), 'reference'].iloc[0]
        for cls in [ns['GreyWolfOptimizer'], ns['GeneticAlgorithm'], GridRandom, GridEnumeration]:
            for rep in range(42, 72):
                seed = ns['stream_seed'](cls.name, rep)
                res = cls(o, seed=seed).optimize()
                for h in res.history.to_dict('records'):
                    h.update(model=label, tau=tau, algorithm=cls.name, replicate=rep, seed=seed, reference=ref, regret=h['best_score'] - ref if h['feasible'] and np.isfinite(ref) else np.nan)
                    hist.append(h)
                    if h['n_evaluations'] in BUDGETS:
                        solvers.append(h)
            print('solver', label, tau, cls.name, flush=True)
s = pd.DataFrame(solvers)
pd.DataFrame(hist).to_csv(OUT / 'solver_histories.csv', index=False)
s.to_csv(OUT / 'solver_checkpoints.csv', index=False)
s['near05'] = s.feasible & (s.best_score <= s.reference * 1.005 + 1e-12)
s['exact'] = s.feasible & (s.regret.abs() <= 1e-12)
agg = s.groupby(['model', 'tau', 'algorithm', 'n_evaluations']).agg(n=('replicate', 'size'), feasible=('feasible', 'sum'), median_regret=('regret', 'median'), median_lcoe=('best_score', 'median'), near05=('near05', 'sum'), exact=('exact', 'sum'), median_unique=('n_unique_evaluations', 'median')).reset_index()
agg.to_csv(OUT / 'solver_summary.csv', index=False)
print(agg[agg.n_evaluations == 600].to_string(index=False), flush=True)
assert len(s[s.n_evaluations == 600]) == 480
assert (s.loc[s.feasible, 'regret'] >= -1e-12).all()
assert (s.n_evaluations == s.n_unique_evaluations + s.n_duplicates).all()
for tau in [0.1, 0.2]:
    g = s[(s.model == 'Li-R') & (s.tau == tau) & (s.algorithm == 'enumeration') & (s.n_evaluations == 420)]
    if np.isfinite(g.reference.iloc[0]):
        assert np.allclose(g.regret, 0, atol=1e-12)
meta = {x: hashlib.sha256((P / x).read_bytes()).hexdigest() for x in ['H2_HRES_trabajo(1).ipynb', 'src/hourly_2008.csv', 'holdout_structural_profile.py']}
(OUT / 'input_sha256.json').write_text(json.dumps(meta, indent=2))
print('DONE', flush=True)
