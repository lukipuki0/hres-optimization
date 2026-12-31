# Recheck the development-year results.
# Public release: formatting only; numerical operations and settings unchanged.

from audit_r2 import *
import importlib
sys.path.insert(0, str(PKG))
import holdout_structural_profile as sp
sp.ROOT = PKG
sp.NB = PKG / 'H2_HRES_trabajo(1).ipynb'
d = sp.profile(PKG / 'hourly_2008.csv')
d.to_csv(OUT / 'R2_development_2008_reproduction.csv', index=False)
print(d.to_string(index=False))
ns = load()
cfg = next((z.config for z in ns['INSTANCIAS'] if z.code == 'I1'))
print('meta', cfg.metaheuristic)
print('seed range', ns['SEMILLAS'])
print('config', cfg.constraints, cfg.battery, cfg.electrolyzer)
