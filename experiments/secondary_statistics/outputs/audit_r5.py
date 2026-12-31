# Compare near-reference designs with the energy system references.
# Public release: formatting only; numerical operations and settings unchanged.

from pathlib import Path
import pandas as pd, numpy as np
import argparse
p = argparse.ArgumentParser()
p.add_argument('--energy', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
d = pd.read_csv(a.energy)
ref = d[d.algorithm == 'reference'].set_index(['year', 'tau'])
z = d[d.algorithm != 'reference'].copy().join(ref[['lcoe_cny_per_kwh', 'battery_mwh', 'total_h2_kg', 'wind_mw', 'electrolyzer_mw']], on=['year', 'tau'], rsuffix='_ref')
z['rel_regret'] = (z.lcoe_cny_per_kwh - z.lcoe_cny_per_kwh_ref) / z.lcoe_cny_per_kwh_ref
for c in ['battery_mwh', 'total_h2_kg', 'wind_mw', 'electrolyzer_mw']:
    z[c + '_diff'] = z[c] - z[c + '_ref']
r = []
for (alg, t), g in z.groupby(['algorithm', 'tau']):
    h = g[g.rel_regret <= 0.01 + 1e-15]
    row = {'algorithm': alg, 'tau': t, 'n': len(g), 'within_1pct': len(h), 'years_with_hits': h.year.nunique()}
    for c in ['battery_mwh', 'total_h2_kg', 'wind_mw', 'electrolyzer_mw']:
        row[c + '_median_year_abs_diff'] = h.groupby('year')[c + '_diff'].apply(lambda x: x.abs().median()).median()
    row['battery_abs_diff_ge10_count'] = int((h.battery_mwh_diff.abs() >= 10).sum())
    r.append(row)
pd.DataFrame(r).to_csv(a.out / 'energy_near_reference.csv', index=False)
print(pd.DataFrame(r).to_string(index=False))
cols = ['wind_mw', 'pv_mw', 'electrolyzer_mw', 'battery_mwh', 'total_grid_sales_mwh', 'total_h2_kg', 'electrolyzer_cf', 'lcoe_cny_per_kwh']
r = []
for c in cols:
    v = ref[c].unstack('tau')
    delta = v[0.1] - v[0.2]
    r.append({'metric': c, 'median': delta.median(), 'q25': delta.quantile(0.25), 'q75': delta.quantile(0.75), 'positive': int((delta > 0).sum()), 'negative': int((delta < 0).sum()), 'ties': int((delta == 0).sum())})
pd.DataFrame(r).to_csv(a.out / 'energy_reference_effects.csv', index=False)
print(pd.DataFrame(r).to_string(index=False))
