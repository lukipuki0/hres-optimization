# Evaluate factorial grids using hourly dispatch and calculate structural effects.
# Public release: formatting only; numerical operations and settings unchanged.

import os, json, zipfile, time, hashlib
from pathlib import Path
from itertools import combinations
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from numba import njit, prange, set_num_threads
from pilot import load, cat
R = Path(__file__).resolve().parent
D = Path(os.getenv('FACTORIAL_INPUT', '/mnt/data'))
O = R / 'results'
O.mkdir(exist_ok=True)

@njit(parallel=True, fastmath=False)
def dispatch(G, e, p, h, policy, ec, ed, ml, limit):
    nw, nt = G.shape
    nc = len(e)
    out = np.zeros((nw, nc, 5))
    for ix in prange(nw * nc):
        i = ix // nc
        j = ix % nc
        E = e[j]
        P = p[j]
        H = P * h[j]
        m = ml * E
        soc = 0.0
        le = 0.0
        ge = 0.0
        err = 0.0
        bal = 0.0
        rec = 0.0
        for t in range(nt):
            g = G[i, t]
            prev = soc
            l = 0.0
            d = 0.0
            c = 0.0
            x = 0.0
            u = 0.0
            if policy == 0:
                l = min(g, E)
                if 0 < l < m:
                    d = min(m - l, min(soc * ed, P))
                    l += d
                    if l < m:
                        l = 0.0
                        d = 0.0
            elif g >= m:
                l = min(g, E)
            elif P > 0 and soc > 0:
                avail = min(soc * ed, P)
                if g + avail >= m:
                    d = max(min(avail, E - g), 0.0)
                    l = min(g + d, E)
            if d > 0:
                soc = max(soc - d / ed, 0.0)
            surplus = max(g + d - l, 0.0)
            if surplus > 1e-12 and P > 0 and (H > 0):
                c = min(surplus, P, max((H - soc) / ec, 0.0))
                if c > 0:
                    soc += c * ec
                    surplus -= c
                else:
                    c = 0.0
            if surplus > 1e-12:
                x = surplus if limit < 0 else min(surplus, limit)
                u = surplus - x
            le += l
            ge += x
            bal = max(bal, abs(g + d - l - c - x - u))
            err = max(err, max(0.0, -soc, soc - H, c - P, d - P, l - E, -l, -c, -d, -x, -u, min(c, d), m - l if l > 1e-09 else 0.0, x - limit if limit >= 0 else 0.0))
            rec = max(rec, abs(soc - (prev - d / ed + c * ec)))
        out[i, j, 0] = le
        out[i, j, 1] = ge
        out[i, j, 2] = bal
        out[i, j, 3] = err
        out[i, j, 4] = rec
    return out

def evaluate(ns, frame, cfg, W, cats, d):
    _, e, p, h = cats
    P = cfg.constraints.total_generation_capacity_mw
    pv = P - W
    col = ns['as_profile_cache'](frame, cfg).wind_column
    wind = ns['aggregate_wind_power_mw'](frame[col].to_numpy(float), 1.0, cfg.wind)[None, :] * W[:, None]
    solar = ns['pv_power_mw'](frame.ghi_kwh_m2.to_numpy(float), frame.t2m_c.to_numpy(float), pv[:, None], cfg.pv, inverter_efficiency=cfg.converter.inverter_efficiency)
    G = np.ascontiguousarray((wind + solar) * (1.0 - cfg.converter.plant_load_ratio))
    ren = wind.sum(1) + solar.sum(1)
    ec = cfg.battery.eta_charge * cfg.converter.bidirectional_efficiency
    ed = cfg.battery.eta_discharge * cfg.converter.bidirectional_efficiency
    lim = cfg.constraints.grid_export_limit_mw
    a = dispatch(G, e, p, h, d, ec, ed, cfg.electrolyzer.min_load_ratio, -1.0 if lim is None else lim)
    costs, eco = (cfg.costs, cfg.economics)
    pc = lambda cost: ns['component_npc'](1.0, 0.0, cost, eco)
    npc = 1000 * W[:, None] * pc(costs.wind) + 1000 * pv[:, None] * pc(costs.pv) + 1000 * e * pc(costs.electrolyzer) + 1000 * p * pc(costs.battery) + 1000 * p * h * ns['component_npc'](0.0, 1.0, costs.battery, eco) + ns['hydrogen_storage_npc'](cfg.electrolyzer.hydrogen_storage_kg, costs, eco)
    annual = npc * ns['crf'](eco.real_discount_rate, eco.project_lifetime_years)
    served = a[:, :, 0] + a[:, :, 1] if eco.lcoe_energy_basis != 'electrolyzer_only' else a[:, :, 0]
    f = annual / (served * 1000)
    g = a[:, :, 1] / ren[:, None]
    assert np.isfinite(f).all() and np.isfinite(g).all()
    assert ((a[:, :, 2] + a[:, :, 3]) / P <= 1e-10).all() and (a[:, :, 4] / P <= 1e-10).all()
    return (f, g, a)

def main():
    set_num_threads(4)
    bundle = D / 'Manuscript_A_A4_Campana_bundle.zip'
    e5 = D / 'Manuscript_A_E5_Experimentacion.zip'
    old = D / 'Manuscript_A_A4_Campana_RESULTADOS (1).zip'
    work = R / 'inputs'
    work.mkdir(exist_ok=True)
    with zipfile.ZipFile(bundle) as z:
        z.extractall(work)
    ns, _ = load(work / 'Manuscript_A_A4_holdout_package')
    cfg = ns['I1'].config
    src = work / 'Manuscript_A_A4_holdout_package'
    W = np.arange(0, 201, 5.0)
    rng = np.random.default_rng(20261229)
    profiles = []
    gates = []
    scalar = []
    endpoint = []
    with zipfile.ZipFile(e5) as z:
        li = pd.read_csv(z.open('results/li_grid_5MW.csv'))
        ext = pd.read_csv(z.open('results/p0_grid_10MW.csv'))
    for yr in [2008] + list(range(2001, 2008)) + list(range(2009, 2016)):
        start = time.monotonic()
        frame = ns['hourly'] if yr == 2008 else pd.read_csv(src / 'holdout_weather_frozen_A4' / f'hourly_{yr}_UTC_primary8760.csv', parse_dates=['timestamp'])
        assert len(frame) == 8760
        cache = ns['as_profile_cache'](frame, cfg)
        tables = {}
        for b in [0, 1]:
            cats = cat(ns, cfg, b)
            units, e, p, h = cats
            for d in [0, 1]:
                f, g, a = evaluate(ns, frame, cfg, W, cats, d)
                tables[b, d] = (f, g, a, e, p, h)
                gates.append(dict(year=yr, battery=b, dispatch=d, n=f.size, max_balance=float(a[:, :, 2].max()), max_operation=float(a[:, :, 3].max()), max_soc_recurrence=float(a[:, :, 4].max())))
                for i, j in sorted({(0, 0), (40, len(e) - 1), (20, 0), (20, len(e) - 1)} | set(zip(rng.integers(len(W), size=5), rng.integers(len(e), size=5)))):
                    r = ns['_simulate'](cache, W[i], 200 - W[i], e[j], int(units[j]), p[j], h[j], cfg, ns['MinLoadPolicy'](d))
                    ef = abs(r.lcoe_cny_per_kwh - f[i, j])
                    eg = abs(r.agsr - g[i, j])
                    ev = sum((getattr(r, 'violation_' + k) for k in ['balance', 'capacity', 'electrolyzer', 'operation']))
                    same = all(((r.agsr <= t + 1e-12) == (g[i, j] <= t + 1e-12) for t in [0.1, 0.2]))
                    assert max(ef, eg, ev) <= 1e-10 and same
                    scalar.append(dict(year=yr, battery=b, dispatch=d, wind=W[i], electrolyzer=e[j], battery_mw=p[j], duration=h[j], error_f=ef, error_g=eg, other=ev, same=same))
                if yr == 2008 and (b, d) in [(0, 0), (1, 1)]:
                    fw = f if b == 0 else f[::2, e >= 50]
                    gw = g if b == 0 else g[::2, e >= 50]
                    od = li if b == 0 else ext
                    ef = np.max(abs(fw.ravel() - od.lcoe_cny_per_kwh))
                    eg = np.max(abs(gw.ravel() - od.agsr))
                    assert max(ef, eg) <= 1e-10, (ef, eg)
                    endpoint.append(dict(year=yr, endpoint='Li-R 5MW' if b == 0 else 'EXT 10MW', n=fw.size, max_error_f=ef, max_error_g=eg))
                np.savez_compressed(O / f'grid_{yr}_{b}{d}.npz', f=f, g=g, w=W, e=e, p=p, h=h, load=a[:, :, 0], grid=a[:, :, 1])
        if yr != 2008:
            with zipfile.ZipFile(old) as z:
                ar = pd.read_csv(z.open(f'structural_{yr}.csv'))
            g = tables[1, 1][1][:, tables[1, 1][3] >= 50]
            for row in ar.itertuples():
                rate = (g <= row.tau + 1e-12).mean()
                assert abs(rate - row.FR) < 1e-10, (yr, row.tau, rate, row.FR)
                endpoint.append(dict(year=yr, endpoint=f'EXT 5MW FR tau={row.tau}', n=g.size, max_error_f=np.nan, max_error_g=abs(rate - row.FR)))
        for step in [10, 5]:
            sl = slice(None, None, 2 if step == 10 else 1)
            for tau in [0.1, 0.2]:
                f, g, *_ = tables[0, 0]
                base = f[sl][g[sl] <= tau + 1e-12]
                cutoff = base.min() * 1.005 if len(base) else np.nan
                for (b, d), (f, g, a, e, p, h) in tables.items():
                    for domain in [0, 1]:
                        cols = e >= 50 if domain else np.ones(len(e), bool)
                        ff = f[sl][:, cols]
                        gg = g[sl][:, cols]
                        F = gg <= tau + 1e-12
                        ref = ff[F].min() if F.any() else np.nan
                        T = F & (ff <= ref * 1.005 + 1e-12)
                        absT = F & (ff <= cutoff + 1e-12)
                        k = np.unravel_index(np.argmin(np.where(F, ff, np.inf)), ff.shape)
                        wr = W[sl][k[0]]
                        j = np.flatnonzero(cols)[k[1]]
                        ii = k[0] * (2 if step == 10 else 1)
                        profiles.append(dict(year=yr, wind_step=step, tau=tau, domain=domain, battery=b, dispatch=d, n=ff.size, n_feasible=F.sum(), FR=F.mean(), reference=ref, target_count=T.sum(), target_mass=T.mean(), conditional_mass=T.sum() / F.sum() if F.any() else np.nan, common_cutoff=cutoff, common_target_mass=absT.mean() if np.isfinite(cutoff) else np.nan, FVC=spearmanr(ff.ravel(), np.maximum(gg.ravel() - tau, 0) / tau).statistic, ref_wind=wr if F.any() else np.nan, ref_E=e[j] if F.any() else np.nan, ref_B=p[j] if F.any() else np.nan, ref_MWh=p[j] * h[j] if F.any() else np.nan, ref_export_GWh=a[ii, j, 1] / 1000 if F.any() else np.nan, ref_H2_t=a[ii, j, 0] * cfg.converter.rectifier_efficiency / cfg.electrolyzer.specific_consumption_kwh_per_kg if F.any() else np.nan))
        for name, rows in [('profiles', profiles), ('operational_gates', gates), ('scalar_checks', scalar), ('endpoint_checks', endpoint)]:
            pd.DataFrame(rows).to_csv(O / f'{name}.csv', index=False)
        print(yr, 'PASS', round(time.monotonic() - start, 1), 's', flush=True)
    p = pd.DataFrame(profiles)
    effects = []
    for (yr, step, tau), q in p.groupby(['year', 'wind_step', 'tau']):
        for m in ['FR', 'target_mass', 'common_target_mass', 'reference', 'ref_wind', 'ref_E', 'ref_MWh', 'ref_export_GWh', 'ref_H2_t']:
            for k in [1, 2, 3]:
                for factors in combinations(['domain', 'battery', 'dispatch'], k):
                    signs = np.prod([2 * q[f].to_numpy() - 1 for f in factors], axis=0)
                    effects.append(dict(year=yr, wind_step=step, tau=tau, metric=m, factor='*'.join(factors), effect=2 * np.mean(signs * q[m].to_numpy()) if q[m].notna().all() else np.nan))
    pd.DataFrame(effects).to_csv(O / 'effects.csv', index=False)
    (O / 'structural_manifest.json').write_text(json.dumps(dict(status='PASS', n_profiles=len(profiles), n_design_policy_evaluations=sum((x['n'] for x in gates)), n_scalar=len(scalar), inputs={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [bundle, e5, old]}), indent=2))
if __name__ == '__main__':
    main()
