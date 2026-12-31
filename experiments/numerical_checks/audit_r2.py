# Check scalar/vector agreement and campaign accounting.
# Public release: formatting only; numerical operations and settings unchanged.

import json, os, contextlib, io, pathlib, sys, zlib, hashlib, time
import numpy as np, pandas as pd
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
ROOT = pathlib.Path(__file__).resolve().parents[2]
PKG = ROOT / 'source' / 'Manuscript_A_A4_holdout_package'
OUT = ROOT / 'work' / 'numerical_checks'
OUT.mkdir(parents=True, exist_ok=True)
YEARS = [*range(2001, 2008), *range(2009, 2016)]
TAUS = [0.1, 0.15, 0.2, 0.25, 0.3]

def load():
    os.chdir(PKG)
    nb = json.loads((PKG / 'H2_HRES_trabajo(1).ipynb').read_text())
    ns = {}
    for i in [2, 4, 6, 8, 10, 13, 16, 18, 20, 28, 59, 60]:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(''.join(nb['cells'][i]['source']), f'cell{i}', 'exec'), ns)
    return ns

def one(y):
    ns = load()
    sys.path.insert(0, str(PKG))
    import holdout_structural_profile as sp
    cfg = next((z.config for z in ns['INSTANCIAS'] if z.code == 'I1'))
    cats = ns['mixed_catalog_arrays'](cfg)
    data = pd.read_csv(PKG / 'holdout_weather_frozen_A4' / f'hourly_{y}_UTC_primary8760.csv')
    W = np.linspace(0, 200, 41)
    L, A, _ = ns['simulate_mixed_grid'](data, cfg, W, cats)
    units, E, B, h = cats
    st = pd.read_csv(ROOT / 'results' / 'interannual' / f'structural_{y}.csv')
    ex = pd.read_csv(ROOT / 'results' / 'interannual' / f'exact_{y}.csv')
    stars = dict(zip(ex.tau, ex.lcoe_star))
    samples = []
    secondary = []
    rng = np.random.default_rng(20261216 + y)
    rand = list(zip(rng.integers(0, 41, 12), rng.integers(0, len(units), 12)))
    edges = [(i, j) for i in [0, 40] for j in [0, len(units) - 1]]
    for tau in [0.1, 0.2]:
        c = replace(cfg, constraints=replace(cfg.constraints, agsr_max=tau))
        ids = rand + edges + [np.unravel_index(k, A.shape) for k in np.argsort(abs(A - tau).ravel())[:4]]
        for i, j in dict.fromkeys(ids):
            r = ns['simulate_mixed'](data, float(W[i]), int(units[j]), float(B[j]), float(h[j]), c)
            samples.append(dict(year=y, tau=tau, i=i, j=j, L_scalar=r.lcoe_cny_per_kwh, L_vector=L[i, j], A_scalar=r.agsr, A_vector=A[i, j], scalar_feasible=r.feasible, strict_mask=A[i, j] <= tau + 1e-12, original_mask=A[i, j] <= tau * (1 + 1e-10)))
    ac = [sp.ac1_one(L, cfg, cats, s) for s in sp.AC1_SEEDS]
    for tau in TAUS:
        F = A <= tau + 1e-12
        G = A <= tau * (1 + 1e-10)
        row = st.loc[np.isclose(st.tau, tau)].iloc[0]
        d = dict(year=y, tau=tau, FR_count=F.mean(), FR_archived=row.FR, FR_trap=np.trapz(F.mean(axis=1), W) / 200, mask_differences=int((F != G).sum()), AC1_mean=np.mean(ac), AC1_seed_SD=np.std(ac, ddof=1), AC1_archived=row.AC1_obj_unified)
        for cutoff in [0.255, 0.27, 0.285, 0.3, 0.315, 0.33, 0.34]:
            d[f'M_{cutoff:.3f}'] = (F & (L <= cutoff)).mean()
        if tau in stars:
            for eps in [0.02, 0.05, 0.1]:
                n = (F & (L <= stars[tau] * (1 + eps))).sum()
                d[f'U_{eps:.2f}'] = n / F.size
                d[f'Q_{eps:.2f}'] = n / F.sum()
        secondary.append(d)
    print('year done', y, flush=True)
    return (samples, secondary)

def archive_audit():
    D = pd.concat([pd.read_csv(ROOT / 'results' / 'interannual' / f'solvers_{y}.csv').assign(year=y) for y in YEARS], ignore_index=True)
    expected = [int(np.random.SeedSequence([r.replicate, zlib.crc32(r.algorithm.encode('ascii'))]).generate_state(1)[0]) for r in D.itertuples()]
    assert np.array_equal(expected, D.rng_seed)
    assert (D.n_evaluations == 600).all() and (D.n_unique_evaluations + D.n_duplicates == 600).all()
    assert not D.duplicated(['year', 'tau', 'algorithm', 'replicate']).any()
    assert D.feasible.all()
    assert len(D) == 2520
    d = D.groupby(['year', 'tau', 'algorithm']).agg(requests=('n_evaluations', 'median'), unique=('n_unique_evaluations', 'median'), duplicates=('n_duplicates', 'median'), time=('elapsed_s', 'median'), min_unique=('n_unique_evaluations', 'min'), max_unique=('n_unique_evaluations', 'max')).reset_index()
    d.to_csv(OUT / 'R2_budget_by_year.csv', index=False)
    print(d.groupby(['algorithm', 'tau'])[['unique', 'duplicates', 'time']].median())
    print('seeds unique', D.rng_seed.nunique())
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    res = ROOT / 'results' / 'interannual'
    m = json.loads((PKG / 'Manuscript_A_freeze_manifest_v3.json').read_text())
    binding = json.loads((res / 'execution_binding.json').read_text())
    found = {k: ('MATCH' if sha(PKG / k) == v['sha256'] else 'MISMATCH') if (PKG / k).exists() else 'MISSING' for k, v in m['files'].items()}
    assert 'MISMATCH' not in found.values()
    done = list(res.glob('*.done.json'))
    assert len(done) == 56
    for x in done:
        v = json.loads(x.read_text())
        stem = x.name.removesuffix('.done.json')
        assert v['output'] == sha(res / (stem + '.csv')) and v['metadata'] == sha(res / (stem + '.metadata.json')) and (v['binding'] == sha(res / 'execution_binding.json'))
    scripts = {'exact': 'holdout_exact_reference.py', 'solvers': 'holdout_solver_campaign.py', 'structural': 'holdout_structural_profile.py', 'target_mass': 'holdout_random_target_mass.py'}
    assert all((sha(PKG / v) == binding['scripts'][k] for k, v in scripts.items()))
    (OUT / 'R2_lineage.json').write_text(json.dumps({'manifest_files': found, 'checkpoint_count': len(done), 'seed_matches': len(D), 'unique_seed_values': int(D.rng_seed.nunique()), 'run_count': len(D), 'input_hashes': {'manifest': sha(PKG / 'Manuscript_A_freeze_manifest_v3.json'), 'result_zip': sha(ROOT / 'experiments' / 'Factorial_Revision_Final' / 'source_archives' / 'Manuscript_A_A4_Campana_RESULTADOS (1).zip')}, 'environment': binding['environment']}, indent=2))
if __name__ == '__main__':
    archive_audit()
    t = time.time()
    for name in ['R2_scalar_vector_checks', 'R2_secondary_descriptors']:
        (OUT / (name + '.csv')).unlink(missing_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for y, v in zip(YEARS, pool.map(one, YEARS)):
            for i, name in enumerate(['R2_scalar_vector_checks', 'R2_secondary_descriptors']):
                p = OUT / (name + '.csv')
                pd.DataFrame(v[i]).to_csv(p, mode='a', header=not p.exists(), index=False)
    print('elapsed', time.time() - t)
