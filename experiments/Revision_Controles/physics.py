# Evaluate export screening and wind-height sensitivity.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import sys, json, time
import numpy as np, pandas as pd
from numba import set_num_threads
R = Path(__file__).resolve().parent
O = R / 'results'
F = R.parent / 'Factorial_Revision_Final'
sys.path.insert(0, str(F))
from pilot import load, cat
from structural import evaluate
SRC = F / 'inputs' / 'Manuscript_A_A4_holdout_package'
ns, _ = load(SRC)
cfg = ns['I1'].config
set_num_threads(4)
W = np.arange(0, 201, 5.0)
Y = [*range(2001, 2008), *range(2009, 2016)]
ec = cfg.battery.eta_charge * cfg.converter.bidirectional_efficiency
ed = cfg.battery.eta_discharge * cfg.converter.bidirectional_efficiency
assert cfg.converter.plant_load_ratio == 0 and cfg.constraints.grid_export_limit_mw is None

def generation(frame):
    col = ns['as_profile_cache'](frame, cfg).wind_column
    wind = ns['aggregate_wind_power_mw'](frame[col].to_numpy(float), 1.0, cfg.wind)[None, :] * W[:, None]
    solar = ns['pv_power_mw'](frame.ghi_kwh_m2.to_numpy(float), frame.t2m_c.to_numpy(float), (200 - W)[:, None], cfg.pv, inverter_efficiency=cfg.converter.inverter_efficiency)
    return wind + solar

def bounds(G, e, p, h):
    S = G.sum(1)
    T = G.shape[1]
    L1 = np.empty((len(W), len(e)))
    C = np.empty_like(L1)
    for ep in np.unique(e + p):
        L1[:, e + p == ep] = np.maximum(G - ep, 0).sum(1)[:, None]
    for pp in np.unique(p):
        C[:, p == pp] = np.minimum(G, pp).sum(1)[:, None]
    L2 = S[:, None] - T * e - (1 - ec * ed) * C - ed * p * h
    return np.maximum(0, np.maximum(L1, L2)) / S[:, None]
rows = []
height = []
rng = np.random.default_rng(21923)
for _ in range(300):
    G = rng.uniform(0, 20, 30)
    E = rng.uniform(0, 15)
    P = rng.uniform(0, 10)
    H = rng.uniform(0, 30)
    soc = 0.0
    X = 0.0
    for v in G:
        if rng.random() < 0.5:
            c = rng.uniform(0, min(v, P, (H - soc) / ec))
            d = 0.0
        else:
            d = rng.uniform(0, min(P, ed * soc))
            c = 0.0
        soc += ec * c - d / ed
        load = rng.uniform(0, min(E, v + d - c))
        X += v + d - c - load
    L1 = np.maximum(G - E - P, 0).sum()
    L2 = G.sum() - len(G) * E - (1 - ec * ed) * np.minimum(G, P).sum() - ed * H
    assert X + 1e-10 >= max(0, L1, L2)
for yr in Y:
    frame = pd.read_csv(SRC / 'holdout_weather_frozen_A4' / f'hourly_{yr}_UTC_primary8760.csv', parse_dates=['timestamp'])
    G = generation(frame)
    for b in (0, 1):
        cats = cat(ns, cfg, b)
        _, e, p, h = cats
        L = bounds(G, e, p, h)
        for d in (0, 1):
            z = np.load(F / 'results' / f'grid_{yr}_{b}{d}.npz')
            f = z['f']
            g = z['g']
            err = float((L - g).max())
            assert err <= 1e-10, (yr, b, d, err)
            for t in (0.1, 0.2):
                prune = L > t + 1e-12 + 1e-10
                actual = g <= t + 1e-12
                assert not (prune & actual).any()
                low = e < 50
                rows.append(dict(year=yr, battery=b, dispatch=d, tau=t, n=g.size, actual_infeasible=int((~actual).sum()), pruned=int(prune.sum()), low_n=int(g[:, low].size), low_pruned=int(prune[:, low].sum()), max_bound_minus_actual=err))
            if b != d:
                continue
            sel = e >= 50 if b else np.ones(len(e), bool)
            for H in (50, 80, 100):
                if H == 50:
                    ff = f[:, sel]
                    gg = g[:, sel]
                    ll = z['load'][:, sel]
                else:
                    alt = frame.copy()
                    col = ns['as_profile_cache'](frame, cfg).wind_column
                    alt[col] = alt[col] * (H / 50) ** (1 / 7)
                    fa, ga, a = evaluate(ns, alt, cfg, W, cats, d)
                    ff = fa[:, sel]
                    gg = ga[:, sel]
                    ll = a[:, :, 0][:, sel]
                for t in (0.1, 0.2):
                    feasible = gg <= t + 1e-12
                    ref = ff[feasible].min() if feasible.any() else np.nan
                    target = feasible & (ff <= ref * 1.005 + 1e-12)
                    k = np.unravel_index(np.argmin(np.where(feasible, ff, np.inf)), ff.shape)
                    j = np.flatnonzero(sel)[k[1]]
                    height.append(dict(year=yr, battery=b, dispatch=d, height=H, tau=t, n=ff.size, FR=feasible.mean(), target_count=int(target.sum()), target_mass=target.mean(), reference=ref, ref_E=e[j] if feasible.any() else np.nan, ref_W=W[k[0]] if feasible.any() else np.nan, ref_MWh=p[j] * h[j] if feasible.any() else np.nan, ref_H2_t=ll[k] * cfg.converter.rectifier_efficiency / cfg.electrolyzer.specific_consumption_kwh_per_kg if feasible.any() else np.nan))
    pd.DataFrame(rows).to_csv(O / 'bounds.csv', index=False)
    pd.DataFrame(height).to_csv(O / 'height.csv', index=False)
    print(yr, 'pass', flush=True)
print('PASS', len(rows), len(height), 'synthetic 300', flush=True)
