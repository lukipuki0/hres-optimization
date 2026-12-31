# Re-evaluate the archived reference and terminal designs for physical outcomes.
# Public release: formatting only; numerical operations and settings unchanged.

"""Post-confirmatory descriptive energy audit. Run with extracted campaign package and results paths."""
import argparse, json, os, contextlib, io, pathlib, hashlib
from dataclasses import replace
import numpy as np
import pandas as pd
p = argparse.ArgumentParser()
p.add_argument('--package', type=pathlib.Path, required=True)
p.add_argument('--results', type=pathlib.Path, required=True)
p.add_argument('--out', type=pathlib.Path, required=True)
args = p.parse_args()
pkg = args.package.resolve()
res = args.results.resolve()
out = args.out.resolve()
out.mkdir(parents=True, exist_ok=True)
os.chdir(pkg)
nbpath = pkg / 'H2_HRES_trabajo(1).ipynb'
nb = json.loads(nbpath.read_text())
ns = {}
for i in [2, 4, 6, 8, 10, 13, 16, 18, 20, 28, 59, 60]:
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(''.join(nb['cells'][i]['source']), f'cell{i}', 'exec'), ns)
cfg = next((z.config for z in ns['INSTANCIAS'] if z.code == 'I1'))
years = [*range(2001, 2008), *range(2009, 2016)]
rows = []
hashes = {}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
hashes[str(nbpath.relative_to(pkg))] = sha(nbpath)
for y in years:
    weather = pkg / 'holdout_weather_frozen_A4' / f'hourly_{y}_UTC_primary8760.csv'
    data = pd.read_csv(weather)
    hashes[f'weather/{weather.name}'] = sha(weather)
    for kind in ['exact', 'solvers']:
        path = res / f'{kind}_{y}.csv'
        hashes[f'results/{path.name}'] = sha(path)
        a = pd.read_csv(path)
        assert len(a) == (2 if kind == 'exact' else 180)
        assert set(a.tau) == {0.1, 0.2}
        if kind == 'solvers':
            assert (a.groupby(['tau', 'algorithm']).size() == 30).all() and (not a.duplicated(['tau', 'algorithm', 'replicate']).any())
        for r in a.itertuples():
            c = replace(cfg, constraints=replace(cfg.constraints, agsr_max=r.tau))
            units = r.n_electrolyzer_units if kind == 'exact' else int(round(r.electrolyzer_mw / cfg.electrolyzer.unit_mw))
            rr = ns['simulate_mixed'](data, r.wind_mw, units, r.battery_mw, r.battery_duration_h, c)
            z = rr.to_dict()
            z.update(year=y, tau=r.tau, algorithm='reference' if kind == 'exact' else r.algorithm, replicate=None if kind == 'exact' else r.replicate, archived_lcoe=r.lcoe_star if kind == 'exact' else r.lcoe_best, archived_agsr=r.agsr_star if kind == 'exact' else r.agsr_best)
            z['lcoe_error'] = z['lcoe_cny_per_kwh'] - z['archived_lcoe']
            z['agsr_error'] = z['agsr'] - z['archived_agsr']
            rows.append(z)
    print(y, len(rows), flush=True)
d = pd.DataFrame(rows)
assert len(d) == 2548
assert d.feasible.all()
assert d.lcoe_error.abs().max() < 1e-08 and d.agsr_error.abs().max() < 1e-08
metrics = ['wind_mw', 'pv_mw', 'electrolyzer_mw', 'battery_mw', 'battery_mwh', 'battery_duration_h', 'total_renewable_mwh', 'total_grid_sales_mwh', 'total_electrolyzer_load_mwh', 'total_curtailment_mwh', 'electrolyzer_cf', 'total_h2_kg', 'annualized_cost_cny', 'lcoe_cny_per_kwh', 'lcoh_cny_per_kg', 'agsr']
d.to_csv(out / 'energy_all_solutions.csv', index=False)
a = d.groupby(['year', 'algorithm', 'tau'])[metrics].median().reset_index()
a.to_csv(out / 'energy_year_cell_medians.csv', index=False)
lo = a[a.tau == 0.1].set_index(['year', 'algorithm'])[metrics]
hi = a[a.tau == 0.2].set_index(['year', 'algorithm'])[metrics]
delta = lo - hi
delta.to_csv(out / 'energy_paired_year_deltas.csv')
summary = []
for alg, g in delta.groupby(level='algorithm'):
    for m in metrics:
        x = g[m]
        l = lo.xs(alg, level='algorithm')[m]
        h = hi.xs(alg, level='algorithm')[m]
        summary.append(dict(algorithm=alg, metric=m, base_median=h.median(), strict_median=l.median(), paired_delta_median=x.median(), delta_q25=x.quantile(0.25), delta_q75=x.quantile(0.75), n_positive=int((x > 1e-09).sum()), n_negative=int((x < -1e-09).sum()), n_equal=int((x.abs() <= 1e-09).sum())))
pd.DataFrame(summary).to_csv(out / 'energy_summary.csv', index=False)
b = a[a.algorithm != 'reference'].merge(a[a.algorithm == 'reference'][['year', 'tau'] + metrics], on=['year', 'tau'], suffixes=('', '_ref'))
for m in metrics:
    b[m + '_minus_ref'] = b[m] - b[m + '_ref']
b[['year', 'tau', 'algorithm'] + [m + '_minus_ref' for m in metrics]].to_csv(out / 'energy_solver_reference_deltas.csv', index=False)
(out / 'integrity.json').write_text(json.dumps({'n_rows': len(d), 'all_feasible': bool(d.feasible.all()), 'max_abs_lcoe_error': float(d.lcoe_error.abs().max()), 'max_abs_agsr_error': float(d.agsr_error.abs().max()), 'source_sha256': hashes, 'scope': 'post-confirmatory descriptive; no new solver runs or changed objective'}, indent=2))
