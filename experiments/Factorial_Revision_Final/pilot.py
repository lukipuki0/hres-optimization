# Load the original physical evaluator and construct the linked and expanded battery catalogues.
# Public release: formatting only; numerical operations and settings unchanged.

"""Post-hoc factorial pilot; original notebook unchanged."""
import argparse, contextlib, io, json, os, tempfile, zipfile, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from itertools import combinations
TAUS = (0.1, 0.2)
W = np.arange(0, 201, 10.0)

def load(root):
    os.chdir(root)
    ns = {}
    nb = json.loads((root / 'H2_HRES_trabajo(1).ipynb').read_text())
    for i in [2, 4, 6, 8, 10, 13, 16, 18, 20, 28, 59, 60]:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(''.join(nb['cells'][i]['source']), f'cell{i}', 'exec'), ns)
    src = ''.join(nb['cells'][60]['source'])
    s = src[src.index('def simulate_mixed_grid('):src.index('\n\nFB_ARRAYS')].replace('def simulate_mixed_grid(frame, config, wind_values, catalogs):', 'def factorial_grid(frame, config, wind_values, catalogs, policy):')
    a = s.index('        direct = gen >= min_load_mw')
    b = s.index('        soc = np.where(discharge', a)
    new = '        if policy == 0:\n            load = np.minimum(gen, electrolyzer_mw)\n            assisted = (load > 0.0) & (load < min_load_mw)\n            available = np.minimum(soc * eta_d, battery_mw)\n            discharge = np.where(assisted, np.minimum(min_load_mw - load, available), 0.0)\n            load = load + discharge\n            failed = assisted & (load < min_load_mw)\n            load = np.where(failed, 0.0, load)\n            discharge = np.where(failed, 0.0, discharge)\n        else:\n' + ''.join(('    ' + line + '\n' for line in s[a:b].splitlines()))
    s = s[:a] + new + s[b:]
    exec(compile(s, 'factorial_vector', 'exec'), ns)
    return (ns, s)

def cat(ns, cfg, b):
    es = np.arange(5, 101, 5.0)
    if b == 0:
        rows = [(e, ns['battery_power_for'](e, cfg), cfg.battery.duration_h) for e in es]
    else:
        rows = [(e, p, h) for e in es for p, h in [(0.0, 0.0)] + [(float(p), float(h)) for p in np.arange(5, 51, 5) for h in cfg.battery.duration_candidates_h]]
    e, p, h = np.asarray(rows).T
    return (e.astype(int) // 5, e, p, h)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bundle', required=True, type=Path)
    ap.add_argument('--e5', required=True, type=Path)
    ap.add_argument('--years', type=int, nargs='+', default=[2008])
    ap.add_argument('--out', type=Path, default=Path(__file__).resolve().parent / 'results')
    args = ap.parse_args()
    bundle = args.bundle.resolve()
    e5 = args.e5.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(bundle) as z:
            z.extractall(tmp)
        root = Path(tmp) / 'Manuscript_A_A4_holdout_package'
        ns, src = load(root)
        cfg = ns['I1'].config
        (out / 'factorial_vector.py').write_text(src)
        with zipfile.ZipFile(e5) as z:
            old_li = pd.read_csv(z.open('results/li_grid_5MW.csv'))
            old_ext = pd.read_csv(z.open('results/p0_grid_10MW.csv'))
        old_li = old_li[old_li.wind_mw % 10 == 0]
        checks = []
        profiles = []
        endpoints = []
        rng = np.random.default_rng(20261229)
        for yr in args.years:
            frame = ns['hourly'] if yr == 2008 else pd.read_csv(root / 'holdout_weather_frozen_A4' / f'hourly_{yr}_UTC_primary8760.csv', parse_dates=['timestamp'])
            assert len(frame) == 8760 and frame[['ws50m', 'ghi_kwh_m2', 't2m_c']].notna().all().all()
            cache = ns['as_profile_cache'](frame, cfg)
            tables = {}
            for b in [0, 1]:
                cats = cat(ns, cfg, b)
                units, e, p, h = cats
                for d in [0, 1]:
                    L, A, _ = ns['factorial_grid'](frame, cfg, W, cats, d)
                    assert np.isfinite(L).all() and np.isfinite(A).all()
                    table = pd.DataFrame(dict(wind_mw=np.repeat(W, len(e)), electrolyzer_mw=np.tile(e, len(W)), battery_mw=np.tile(p, len(W)), battery_duration_h=np.tile(h, len(W)), lcoe=L.ravel(), agsr=A.ravel()))
                    tables[b, d] = table
                    idxs = {(0, 0), (20, len(e) - 1), (10, 0), (10, len(e) - 1)}
                    for j in [0, len(e) - 1, int(np.where(e == 50)[0][0])]:
                        idxs.add((0, j))
                        idxs.add((20, j))
                    idxs.update(zip(rng.integers(len(W), size=20), rng.integers(len(e), size=20)))
                    for i, j in sorted(idxs):
                        r = ns['_simulate'](cache, W[i], 200 - W[i], e[j], int(units[j]), p[j], h[j], cfg, ns['MinLoadPolicy'](d))
                        ef = abs(r.lcoe_cny_per_kwh - L[i, j])
                        eg = abs(r.agsr - A[i, j])
                        other = sum((getattr(r, 'violation_' + k) for k in ['balance', 'capacity', 'electrolyzer', 'operation']))
                        same = all(((r.agsr <= t + 1e-12) == (A[i, j] <= t + 1e-12) for t in TAUS))
                        checks.append(dict(year=yr, battery=b, dispatch=d, wind=W[i], E=e[j], B=p[j], h=h[j], error_f=ef, error_g=eg, other_violation=other, same_feasibility=same))
                        assert ef <= 1e-10 and eg <= 1e-10 and (other <= 1e-10) and same, checks[-1]
                    if yr == 2008 and (b, d) in [(0, 0), (1, 1)]:
                        t = table if b == 0 else table[table.electrolyzer_mw >= 50]
                        old = old_li if b == 0 else old_ext
                        key = ['wind_mw', 'electrolyzer_mw', 'battery_mw', 'battery_duration_h']
                        m = t.merge(old, on=key, validate='one_to_one')
                        assert len(m) == len(t) == len(old)
                        ef = float(abs(m.lcoe - m.lcoe_cny_per_kwh).max())
                        eg = float(abs(m.agsr_x - m.agsr_y).max())
                        assert max(ef, eg) <= 1e-10
                        endpoints.append(dict(endpoint='Li-R' if b == 0 else 'EXT', n=len(m), max_error_f=ef, max_error_g=eg))
                    print('year', yr, 'battery', b, 'dispatch', d, 'designs', len(table), 'scalar gate OK', flush=True)
            for tau in TAUS:
                base = tables[0, 0]
                base_feas = base.agsr <= tau + 1e-12
                cutoff = base.loc[base_feas, 'lcoe'].min() * 1.005 if base_feas.any() else np.nan
                for b, d in tables:
                    for a in [0, 1]:
                        t = tables[b, d]
                        t = t[t.electrolyzer_mw >= 50] if a else t
                        f = t.agsr <= tau + 1e-12
                        v = t.loc[f, 'lcoe']
                        ref = v.min() if len(v) else np.nan
                        target = f & (t.lcoe <= ref * 1.005 + 1e-12)
                        abs_target = f & (t.lcoe <= cutoff + 1e-12)
                        profiles.append(dict(year=yr, tau=tau, domain=a, battery=b, dispatch=d, n=len(t), n_feasible=int(f.sum()), FR=f.mean(), reference=ref, target_count=int(target.sum()), target_mass=target.mean(), conditional_mass=target.sum() / f.sum() if f.any() else np.nan, common_cutoff=cutoff, common_target_mass=abs_target.mean() if np.isfinite(cutoff) else np.nan, FVC=spearmanr(t.lcoe, np.maximum(t.agsr - tau, 0) / tau).statistic))
            pd.DataFrame(profiles).to_csv(out / 'profiles.csv', index=False)
            pd.DataFrame(checks).to_csv(out / 'scalar_checks.csv', index=False)
            pd.DataFrame(endpoints).to_csv(out / 'endpoint_checks.csv', index=False)
        p = pd.DataFrame(profiles)
        effects = []
        for (yr, tau), g in p.groupby(['year', 'tau']):
            for metric in ['FR', 'target_mass', 'common_target_mass', 'reference']:
                for k in [1, 2, 3]:
                    for factors in combinations(['domain', 'battery', 'dispatch'], k):
                        sign = np.prod([2 * g[f].to_numpy() - 1 for f in factors], axis=0)
                        effects.append(dict(year=yr, tau=tau, metric=metric, factor='*'.join(factors), effect=2 * np.mean(sign * g[metric].to_numpy()) if g[metric].notna().all() else np.nan))
        pd.DataFrame(effects).to_csv(out / 'factorial_effects.csv', index=False)
        (out / 'manifest.json').write_text(json.dumps(dict(years=args.years, wind_step=10, taus=TAUS, bundle_sha256=hashlib.sha256(bundle.read_bytes()).hexdigest(), e5_sha256=hashlib.sha256(e5.read_bytes()).hexdigest(), status='pilot gates passed', n_scalar=len(checks), n_endpoint_rows=sum((x['n'] for x in endpoints))), indent=2))
if __name__ == '__main__':
    main()
