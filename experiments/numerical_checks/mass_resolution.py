# Assess sensitivity of the continuous-wind target mass quadrature.
# Public release: formatting only; numerical operations and settings unchanged.

from audit_r2 import *

def mass(y):
    ns = load()
    cfg = next((z.config for z in ns['INSTANCIAS'] if z.code == 'I1'))
    cats = ns['mixed_catalog_arrays'](cfg)
    units, E, B, h = cats
    data = pd.read_csv(PKG / 'holdout_weather_frozen_A4' / f'hourly_{y}_UTC_primary8760.csv')
    ex = pd.read_csv(ROOT / 'results' / 'interannual' / f'exact_{y}.csv')
    stars = dict(zip(ex.tau, ex.lcoe_star))
    old = pd.read_csv(ROOT / 'results' / 'interannual' / f'target_mass_{y}.csv')
    base = 1 / (len(np.unique(units)) * len(np.unique(B)) * len(cfg.battery.duration_candidates_h))
    wcat = np.full(len(units), base)
    wcat[B == 0] *= len(cfg.battery.duration_candidates_h)
    assert np.isclose(wcat.sum(), 1)
    W = np.linspace(0, 200, 321)
    p = {t: [] for t in stars}
    for start in range(0, len(W), 41):
        l, a, _ = ns['simulate_mixed_grid'](data, cfg, W[start:start + 41], cats)
        for t, star in stars.items():
            p[t].extend(((a <= t + 1e-12) & (l <= star * 1.01)).astype(float) @ wcat)
    rows = []
    for t, pw in p.items():
        u = np.trapz(pw, W) / 200
        o = old[old.tau == t].iloc[0]
        u161 = np.trapz(np.array(pw)[::2], W[::2]) / 200
        rows.append(dict(year=y, tau=t, NW=321, U321=u, p321=1 - (1 - u) ** 600, U161_recomputed=u161, U161_archived=o.U_random, p161=o.predicted_success_B600))
    print('mass done', y, flush=True)
    return rows
if __name__ == '__main__':
    out = OUT / 'R2_mass_resolution.csv'
    out.unlink(missing_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for v in pool.map(mass, YEARS):
            pd.DataFrame(v).to_csv(out, mode='a', header=not out.exists(), index=False)
