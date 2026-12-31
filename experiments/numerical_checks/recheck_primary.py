# Recompute the primary structural endpoints.
# Public release: formatting only; numerical operations and settings unchanged.

from audit_r2 import *
from scipy.stats import spearmanr

def check(y):
    ns = load()
    sys.path.insert(0, str(PKG))
    import holdout_structural_profile as sp
    cfg = next((z.config for z in ns['INSTANCIAS'] if z.code == 'I1'))
    cats = ns['mixed_catalog_arrays'](cfg)
    data = pd.read_csv(PKG / 'holdout_weather_frozen_A4' / f'hourly_{y}_UTC_primary8760.csv')
    W = np.linspace(0, 200, 41)
    L, A, _ = ns['simulate_mixed_grid'](data, cfg, W, cats)
    old = pd.read_csv(ROOT / 'results' / 'interannual' / f'structural_{y}.csv')
    rows = []
    for tau in TAUS:
        F = A <= tau + 1e-12
        nf = sp.nf_struct(F, W, cfg, cats)
        fvc = spearmanr(L.ravel(), np.maximum(A.ravel() - tau, 0) / tau).statistic
        o = old[old.tau == tau].iloc[0]
        rows.append(dict(year=y, tau=tau, NF=nf, NF_archived=o.NF_struct_5pct, FVC=fvc, FVC_archived=o.FVC_all))
    return rows
if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = [r for a in pool.map(check, YEARS) for r in a]
    a = pd.DataFrame(rows)
    a.to_csv(OUT / 'R2_primary_structural_reproduction.csv', index=False)
    print('n', len(a), 'NF', abs(a.NF - a.NF_archived).max(), 'FVC', abs(a.FVC - a.FVC_archived).max())
