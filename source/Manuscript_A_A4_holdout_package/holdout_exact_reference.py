#!/usr/bin/env python3
"""Dual-threshold exact reference on the frozen discretized P0 domain.

For one 8,760-h year, evaluate the same W x effective-catalog grid once and derive
reference optima for tau=.10 and tau=.20 from the common LCOE/AGSR responses.
This preserves the original 0.01-MW discretized reference domain while avoiding
duplicated annual simulations across thresholds.

The script can be validated on the development year at a coarse W step without
any hold-out authorization. Confirmatory use is fail-closed through
holdout_analysis_guard.py.
"""
from __future__ import annotations
import argparse, contextlib, io, json, os, time
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path('/mnt/data'); NB=ROOT/'H2_HRES_trabajo(1).ipynb'
TAUS=(0.10,0.20)


def load_ns():
 os.chdir(ROOT); nb=json.loads(NB.read_text()); ns={}
 for i in [2,4,6,8,10,13,16,18,20,28,59,60]:
  with contextlib.redirect_stdout(io.StringIO()):
   exec(compile(''.join(nb['cells'][i].get('source',[])),f'cell{i}','exec'),ns)
 return ns


def read_primary(path:Path):
 df=pd.read_csv(path,parse_dates=['timestamp'])
 if len(df)==8784:
  m=(df.timestamp.dt.month==2)&(df.timestamp.dt.day==29)
  if int(m.sum())!=24: raise RuntimeError('8784-row input lacks exactly 24 Feb-29 rows')
  df=df.loc[~m].reset_index(drop=True)
 if len(df)!=8760: raise RuntimeError(f'expected 8760 primary rows, got {len(df)}')
 for c in ('ws50m','ghi_kwh_m2','t2m_c'):
  if c not in df: raise RuntimeError(f'missing {c}')
  if df[c].isna().any(): raise RuntimeError(f'missing values in {c}')
 return df


def dual_enumeration(ns,hourly,step:float,block_size:int=150):
 i1=next(z for z in ns['INSTANCIAS'] if z.code=='I1'); cfg=i1.config
 cats=ns['mixed_catalog_arrays'](cfg); units,E,B,h=cats
 total=float(cfg.constraints.total_generation_capacity_mw)
 W=np.linspace(0.0,total,int(round(total/step))+1)
 state={tau:{'best':np.inf,'iw':None,'j':None,'agsr':np.nan,'n_feasible':0} for tau in TAUS}
 t0=time.perf_counter()
 for start in range(0,len(W),block_size):
  stop=min(start+block_size,len(W))
  L,A,_=ns['simulate_mixed_grid'](hourly,cfg,W[start:stop],cats)
  for tau in TAUS:
   F=A<=tau+1e-12; state[tau]['n_feasible']+=int(F.sum())
   M=np.where(F,L,np.inf); k=int(np.argmin(M)); val=float(M.flat[k])
   if val<state[tau]['best']:
    r,j=np.unravel_index(k,M.shape); state[tau].update(best=val,iw=start+r,j=int(j),agsr=float(A[r,j]))
 rows=[]
 for tau in TAUS:
  s=state[tau]; j=s['j']; iw=s['iw']
  if j is None: raise RuntimeError(f'no feasible design for tau={tau}')
  rows.append({
   'tau':tau,'wind_step_mw':step,'n_wind':len(W),'n_catalogs':len(units),'n_designs':len(W)*len(units),
   'n_feasible':s['n_feasible'],'feasible_fraction':s['n_feasible']/(len(W)*len(units)),
   'lcoe_star':s['best'],'agsr_star':s['agsr'],'wind_mw':float(W[iw]),'pv_mw':total-float(W[iw]),
   'n_electrolyzer_units':int(units[j]),'electrolyzer_mw':float(E[j]),'battery_mw':float(B[j]),
   'battery_duration_h':float(h[j]),'battery_mwh':float(B[j]*h[j]),'catalog_index':j,'wind_index':iw,
  })
 return pd.DataFrame(rows),time.perf_counter()-t0


def coarse_crosscheck(ns,hourly,step,dual):
 i1=next(z for z in ns['INSTANCIAS'] if z.code=='I1'); out=[]
 for tau in TAUS:
  cfg=replace(i1.config,constraints=replace(i1.config.constraints,agsr_max=tau))
  single=ns['brute_force_mixed'](hourly,cfg,step,block_size=150,n_control=0,log=lambda *a,**k:None)
  finite=np.isfinite(single['best_lcoe_per_catalog'])
  j=int(np.argmin(single['best_lcoe_per_catalog'])); iw=int(single['best_row_per_catalog'][j])
  cats=ns['mixed_catalog_arrays'](cfg); units,E,B,h=cats
  r=dual.loc[np.isclose(dual.tau,tau)].iloc[0]
  out.append({
   'tau':tau,
   'lcoe_diff':float(r.lcoe_star-single['best_lcoe_per_catalog'][j]),
   'wind_diff':float(r.wind_mw-single['wind_values'][iw]),
   'n_feasible_diff':int(r.n_feasible-single['n_feasible']),
   'catalog_same':bool(int(r.catalog_index)==j),
  })
 df=pd.DataFrame(out)
 passed=bool((df.lcoe_diff.abs()<=1e-14).all() and (df.wind_diff.abs()<=1e-14).all() and (df.n_feasible_diff==0).all() and df.catalog_same.all())
 return df,passed


def main():
 ap=argparse.ArgumentParser(); ap.add_argument('input_csv',type=Path); ap.add_argument('--year',type=int,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--wind-step',type=float,default=.01); ap.add_argument('--development-coarse-check',action='store_true'); ap.add_argument('--confirmatory',action='store_true'); ap.add_argument('--authorization',type=Path,default=ROOT/'holdout_source_authorization.json'); ap.add_argument('--manifest',type=Path,default=ROOT/'Manuscript_A_freeze_manifest_v3.json'); ap.add_argument('--weather-provenance',type=Path,default=ROOT/'holdout_weather_frozen/holdout_weather_provenance.json'); args=ap.parse_args()
 guard=None
 if args.confirmatory:
  from holdout_analysis_guard import verify_confirmatory_input
  guard=verify_confirmatory_input(year=args.year,input_csv=args.input_csv,authorization=args.authorization,manifest=args.manifest,weather_provenance=args.weather_provenance)
 elif args.year!=2008:
  raise SystemExit('non-2008 analysis requires --confirmatory and provenance authorization')
 ns=load_ns(); hourly=read_primary(args.input_csv); df,elapsed=dual_enumeration(ns,hourly,args.wind_step)
 args.out.parent.mkdir(parents=True,exist_ok=True); df.to_csv(args.out,index=False)
 meta={'year':args.year,'wind_step_mw':args.wind_step,'elapsed_s':elapsed,'guard':guard,'dual_threshold_single_pass':True}
 if args.development_coarse_check:
  if args.year!=2008: raise SystemExit('--development-coarse-check is only permitted for 2008')
  chk,passed=coarse_crosscheck(ns,hourly,args.wind_step,df); meta['coarse_crosscheck']=chk.to_dict(orient='records'); meta['coarse_crosscheck_pass']=passed
  chk.to_csv(args.out.with_name(args.out.stem+'_crosscheck.csv'),index=False)
  if not passed:
   args.out.with_suffix('.metadata.json').write_text(json.dumps(meta,indent=2,default=str)+'\n'); print(df); print(chk); return 2
 args.out.with_suffix('.metadata.json').write_text(json.dumps(meta,indent=2,default=str)+'\n')
 print(df.to_string(index=False));
 if args.development_coarse_check: print('\nCross-check\n',chk.to_string(index=False), '\nPASS=',passed)
 return 0

if __name__=='__main__': raise SystemExit(main())
