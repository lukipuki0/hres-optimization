#!/usr/bin/env python3
"""Frozen focused solver campaign for Manuscript A confirmatory years.

Confirmatory design is fixed to:
- algorithms: GWO, GA, RANDOM
- tau: .10 and .20
- replicate IDs: 42..71
- B=600 requests through the unchanged P0 notebook implementation
- common replicate IDs across tau

A development smoke mode is permitted only for year 2008 and may use a strict
prefix of replicate IDs; confirmatory mode has no options to change algorithms,
thresholds, seeds, or budget.
"""
from __future__ import annotations
import argparse, contextlib, io, json, os, time
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path('/mnt/data'); NB=ROOT/'H2_HRES_trabajo(1).ipynb'
ALGORITHMS=('gwo','ga','random'); TAUS=(0.10,0.20); REPS=tuple(range(42,72)); BUDGET=600


def load_ns():
 os.chdir(ROOT); nb=json.loads(NB.read_text()); ns={}
 cells=[2,4,6,8,10,13,16,18,20,28,30,33,35,37,39,41,43,45,47,49,51,53]
 for i in cells:
  with contextlib.redirect_stdout(io.StringIO()):
   exec(compile(''.join(nb['cells'][i].get('source',[])),f'cell{i}','exec'),ns)
 return ns


def read_primary(path:Path):
 df=pd.read_csv(path,parse_dates=['timestamp'])
 if len(df)==8784:
  m=(df.timestamp.dt.month==2)&(df.timestamp.dt.day==29)
  if int(m.sum())!=24: raise RuntimeError('8784-row input lacks exactly 24 Feb-29 rows')
  df=df.loc[~m].reset_index(drop=True)
 if len(df)!=8760: raise RuntimeError(f'expected 8760 rows, got {len(df)}')
 for c in ('ws50m','ghi_kwh_m2','t2m_c'):
  if c not in df or df[c].isna().any(): raise RuntimeError(f'invalid required weather column {c}')
 return df


def run_campaign(ns,hourly,reps):
 i1=next(z for z in ns['INSTANCIAS'] if z.code=='I1'); rows=[]
 for tau in TAUS:
  cfg=replace(i1.config,constraints=replace(i1.config.constraints,agsr_max=tau))
  if cfg.metaheuristic.evaluation_budget!=BUDGET: raise RuntimeError('P0 budget changed')
  for alg in ALGORITHMS:
   cls=ns['get_optimizer'](alg)
   for rep in reps:
    seed=ns['stream_seed'](alg,rep); obj=ns['ObjectiveFunction'](hourly,cfg)
    t0=time.perf_counter(); res=cls(obj,seed=seed).optimize(); dt=time.perf_counter()-t0
    rr=res.best.result
    if res.n_evaluations!=BUDGET: raise RuntimeError(f'{alg}/{tau}/{rep}: budget mismatch')
    rows.append({
     'tau':tau,'algorithm':alg,'replicate':rep,'rng_seed':seed,
     'lcoe_best':float(rr.lcoe_cny_per_kwh),'agsr_best':float(rr.agsr),'feasible':bool(rr.feasible),
     'wind_mw':float(rr.wind_mw),'electrolyzer_mw':float(rr.electrolyzer_mw),'battery_mw':float(rr.battery_mw),'battery_duration_h':float(rr.battery_duration_h),
     'n_evaluations':int(res.n_evaluations),'n_unique_evaluations':int(res.n_unique_evaluations),'n_duplicates':int(res.n_duplicates),'elapsed_s':float(dt),
    })
 return pd.DataFrame(rows)


def main():
 ap=argparse.ArgumentParser(); ap.add_argument('input_csv',type=Path); ap.add_argument('--year',type=int,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--confirmatory',action='store_true'); ap.add_argument('--development-smoke-reps',type=int,default=0); ap.add_argument('--authorization',type=Path,default=ROOT/'holdout_source_authorization.json'); ap.add_argument('--manifest',type=Path,default=ROOT/'Manuscript_A_freeze_manifest_v3.json'); ap.add_argument('--weather-provenance',type=Path,default=ROOT/'holdout_weather_frozen/holdout_weather_provenance.json'); args=ap.parse_args()
 guard=None
 if args.confirmatory:
  if args.development_smoke_reps: raise SystemExit('smoke subset is prohibited in confirmatory mode')
  from holdout_analysis_guard import verify_confirmatory_input
  guard=verify_confirmatory_input(year=args.year,input_csv=args.input_csv,authorization=args.authorization,manifest=args.manifest,weather_provenance=args.weather_provenance)
  reps=REPS
 else:
  if args.year!=2008: raise SystemExit('non-2008 solver campaign requires --confirmatory')
  if not (1<=args.development_smoke_reps<=len(REPS)): raise SystemExit('development mode requires --development-smoke-reps in 1..30')
  reps=REPS[:args.development_smoke_reps]
 ns=load_ns(); hourly=read_primary(args.input_csv); df=run_campaign(ns,hourly,reps)
 args.out.parent.mkdir(parents=True,exist_ok=True); df.to_csv(args.out,index=False)
 meta={'year':args.year,'confirmatory':args.confirmatory,'algorithms':ALGORITHMS,'taus':TAUS,'replicate_ids':list(reps),'budget':BUDGET,'guard':guard,'all_budget_exact':bool((df.n_evaluations==BUDGET).all()),'all_best_feasible':bool(df.feasible.all())}
 args.out.with_suffix('.metadata.json').write_text(json.dumps(meta,indent=2,default=str)+'\n')
 print(df.groupby(['tau','algorithm']).agg(n=('replicate','size'),median_lcoe=('lcoe_best','median'),feasible=('feasible','sum'),median_unique=('n_unique_evaluations','median'),median_duplicates=('n_duplicates','median')).to_string())
 print(json.dumps(meta,indent=2,default=str))
 return 0

if __name__=='__main__': raise SystemExit(main())
