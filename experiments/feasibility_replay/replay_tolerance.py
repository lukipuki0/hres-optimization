# Repeat the original search with the common grid-export tolerance.
# Public release: formatting only; numerical operations and settings unchanged.

"""Post-confirmatory replay using the archived model, with a common AGSR tolerance.
Extract the original campaign bundle and archived results before running.
No overwrite of the frozen source or original results.
"""
import argparse, contextlib, io, json, os
from pathlib import Path
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd

def one(task):
    root, old_dir, out, year, tau, alg, rep = task
    root = Path(root)
    os.chdir(root)
    nb = json.loads((root / 'H2_HRES_trabajo(1).ipynb').read_text())
    ns = {}
    for i in [2, 4, 6, 8, 10, 13, 16, 18, 20, 28, 30, 33, 35, 37, 39, 41, 43, 45, 47, 49, 51, 53]:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(''.join(nb['cells'][i]['source']), f'cell{i}', 'exec'), ns)
    hourly = pd.read_csv(root / 'holdout_weather_frozen_A4' / f'hourly_{year}_UTC_primary8760.csv', parse_dates=['timestamp'])
    assert len(hourly) == 8760
    cfg = replace(ns['I1'].config, constraints=replace(ns['I1'].config.constraints, agsr_max=tau))
    orig = ns['simulate_mixed']
    calls = changed = invalid = 0
    margin = float('inf')
    max_other = 0.0

    def checked(*args, **kwargs):
        nonlocal calls, changed, invalid, margin, max_other
        r = orig(*args, **kwargs)
        calls += 1
        if not np.isfinite(r.agsr):
            invalid += 1
            return r
        other = sum((r.violation_balance, r.violation_capacity, r.violation_electrolyzer, r.violation_operation))
        new = r.agsr <= tau + 1e-12 and other <= 1e-10
        margin = min(margin, abs(r.agsr - tau))
        max_other = max(max_other, other)
        changed += int(new != r.feasible)
        return replace(r, feasible=new, infeasibility_reason='' if new else 'constraint violation under revised feasibility test')
    ns['simulate_mixed'] = checked
    seed = ns['stream_seed'](alg, rep)
    res = ns['get_optimizer'](alg)(ns['ObjectiveFunction'](hourly, cfg), seed=seed).optimize()
    r = res.best.result
    old = pd.read_csv(Path(old_dir) / f'solvers_{year}.csv')
    q = old[(old.tau == tau) & (old.algorithm == alg) & (old.replicate == rep)].iloc[0]
    same = bool(r.feasible == q.feasible and res.n_evaluations == q.n_evaluations and (res.n_unique_evaluations == q.n_unique_evaluations) and (res.n_duplicates == q.n_duplicates) and (seed == q.rng_seed) and np.allclose([r.lcoe_cny_per_kwh, r.agsr, r.wind_mw, r.electrolyzer_mw, r.battery_mw, r.battery_duration_h], [q.lcoe_best, q.agsr_best, q.wind_mw, q.electrolyzer_mw, q.battery_mw, q.battery_duration_h], rtol=0, atol=1e-10))
    d = dict(year=year, tau=tau, algorithm=alg, replicate=rep, rng_seed=seed, requests=res.n_evaluations, unique_checks=calls, changed=changed, invalid=invalid, min_abs_agsr_margin=margin, max_other_violation=max_other, terminal_matches=same, feasible=bool(r.feasible), lcoe_best=r.lcoe_cny_per_kwh, agsr_best=r.agsr, wind_mw=r.wind_mw, electrolyzer_mw=r.electrolyzer_mw, battery_mw=r.battery_mw, battery_duration_h=r.battery_duration_h, n_duplicates=res.n_duplicates)
    (Path(out) / f'{year}_{tau}_{alg}_{rep}.json').write_text(json.dumps(d, indent=2) + '\n')
    return d
if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--bundle-root', required=True)
    p.add_argument('--old', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--full', action='store_true')
    p.add_argument('--workers', type=int, default=3)
    a = p.parse_args()
    Path(a.out).mkdir(parents=True, exist_ok=True)
    years = [2001, 2002, 2003, 2004, 2005, 2006, 2007, 2009, 2010, 2011, 2012, 2013, 2014, 2015] if a.full else [2001]
    tasks = [(str(Path(a.bundle_root).resolve()), str(Path(a.old).resolve()), str(Path(a.out).resolve()), y, t, g, r) for y in years for t in [0.1, 0.2] for g in ['gwo', 'ga', 'random'] for r in (range(42, 72) if a.full else [42])]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for d in pool.map(one, tasks):
            print(json.dumps(d), flush=True)
