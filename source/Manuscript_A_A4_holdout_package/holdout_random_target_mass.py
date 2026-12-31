#!/usr/bin/env python3
"""Frozen U_1% operational target-mass calculation for RANDOM.

Uses the actual P0 RandomSearch proposal measure:
- W uniform continuous on [0,Ctot] (numerically integrated on 161 W points);
- electrolyzer unit count uniform over integer levels;
- battery power uniform over the raw power grid;
- duration index uniform even when B=0, so canonical B=0 receives nDur times
  the probability mass of each positive-power duration combination.

Outputs U_1% and p_success(B=600)=1-(1-U)^600 for tau=.10/.20.
"""
from __future__ import annotations
import argparse, contextlib, io, json, os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path('/mnt/data'); NB=ROOT/'H2_HRES_trabajo(1).ipynb'; NW=161; BUDGET=600; EPS=.01; TAUS=(.10,.20)


def load_ns():
 os.chdir(ROOT); nb=json.loads(NB.read_text()); ns={}
 for i in [2,4,6,8,10,13,16,18,20,28,59,60]:
  with contextlib.redirect_stdout(io.StringIO()): exec(compile(''.join(nb['cells'][i].get('source',[])),f'cell{i}','exec'),ns)
 return ns


def read_primary(path):
 df=pd.read_csv(path,parse_dates=['timestamp'])
 if len(df)==8784:
  m=(df.timestamp.dt.month==2)&(df.timestamp.dt.day==29)
  if int(m.sum())!=24: raise RuntimeError('invalid leap-year input')
  df=df.loc[~m].reset_index(drop=True)
 if len(df)!=8760: raise RuntimeError('primary horizon must be 8760 h')
 return df


def main():
 ap=argparse.ArgumentParser(); ap.add_argument('input_csv',type=Path); ap.add_argument('--year',type=int,required=True); ap.add_argument('--exact-csv',type=Path,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--confirmatory',action='store_true'); ap.add_argument('--authorization',type=Path,default=ROOT/'holdout_source_authorization.json'); ap.add_argument('--manifest',type=Path,default=ROOT/'Manuscript_A_freeze_manifest_v3.json'); ap.add_argument('--weather-provenance',type=Path,default=ROOT/'holdout_weather_frozen/holdout_weather_provenance.json'); args=ap.parse_args()
 guard=None
 if args.confirmatory:
  from holdout_analysis_guard import verify_confirmatory_input
  guard=verify_confirmatory_input(year=args.year,input_csv=args.input_csv,authorization=args.authorization,manifest=args.manifest,weather_provenance=args.weather_provenance)
 elif args.year!=2008: raise SystemExit('non-2008 target-mass analysis requires --confirmatory')
 exact=pd.read_csv(args.exact_csv); stars={float(r.tau):float(r.lcoe_star) for _,r in exact.iterrows() if any(np.isclose(r.tau,t) for t in TAUS)}
 if set(round(k,2) for k in stars)!={.10,.20}: raise RuntimeError('exact reference must contain tau .10 and .20')
 ns=load_ns(); hourly=read_primary(args.input_csv); i1=next(z for z in ns['INSTANCIAS'] if z.code=='I1'); cfg=i1.config
 W=np.linspace(0,cfg.constraints.total_generation_capacity_mw,NW); cats=ns['mixed_catalog_arrays'](cfg); L,A,_=ns['simulate_mixed_grid'](hourly,cfg,W,cats)
 units,E,B,h=cats; nU=cfg.electrolyzer.max_units-cfg.electrolyzer.min_units+1; powers=np.arange(cfg.battery.power_min_mw,cfg.battery.power_max_mw+1e-9,cfg.battery.power_step_mw); nP=len(powers); nD=len(cfg.battery.duration_candidates_h)
 base=1.0/(nU*nP*nD); wcat=np.full(len(units),base); wcat[B==0]=base*nD
 if not np.isclose(wcat.sum(),1.0): raise RuntimeError(f'catalog proposal weights do not sum to one: {wcat.sum()}')
 rows=[]
 for tau in TAUS:
  near=(A<=tau+1e-12)&(L<=stars[tau]*(1+EPS)); pW=near.astype(float)@wcat; U=float(np.trapezoid(pW,W)/(W[-1]-W[0])); pred=float(1-(1-U)**BUDGET)
  rows.append({'tau':tau,'epsilon':EPS,'n_wind':NW,'U_random':U,'predicted_success_B600':pred,'lcoe_star':stars[tau]})
 out=pd.DataFrame(rows); args.out.parent.mkdir(parents=True,exist_ok=True); out.to_csv(args.out,index=False); args.out.with_suffix('.metadata.json').write_text(json.dumps({'year':args.year,'confirmatory':args.confirmatory,'guard':guard,'NW':NW,'epsilon':EPS,'budget':BUDGET,'proposal_measure':'actual P0 RANDOM raw-domain proposal + canonical decoder'},indent=2,default=str)+'\n'); print(out.to_string(index=False)); return 0

if __name__=='__main__': raise SystemExit(main())
