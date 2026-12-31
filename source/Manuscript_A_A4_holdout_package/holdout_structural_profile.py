#!/usr/bin/env python3
"""Compute the frozen structural profile for one already-authorized 8,760-h year.

This implementation is deliberately separated from weather retrieval. It executes
the frozen notebook definitions, replaces only the hourly weather frame, and
computes the predeclared 200-MW tau dose response at m=41.

It may be run on the frozen 2008 CSV without any hold-out authorization for
calibration. Running it on a confirmatory year should occur only on weather files
created by holdout_fetch_guarded.py; the caller is responsible for preserving the
weather provenance manifest.
"""
from __future__ import annotations
import argparse, json, os, hashlib, io, contextlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.spatial import cKDTree

ROOT=Path('/mnt/data')
NB=ROOT/'H2_HRES_trabajo(1).ipynb'
TAUS=(0.10,0.15,0.20,0.25,0.30)
NW=41
DELTA=0.05
RFBC_SEED=20261215
RFBC_N_WALKS=100
RFBC_N_STEPS=500
AC1_SEEDS=(20261215,20261216,20261217)
AC1_N_WALKS=100
AC1_N_STEPS=500


def sha256_file(p:Path)->str:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(1024*1024),b''): h.update(c)
 return h.hexdigest()


def load_model_namespace():
 os.chdir(ROOT)
 nb=json.loads(NB.read_text())
 ns={}
 for i in [2,4,6,8,10,13,16,18,20,28,59,60]:
  with contextlib.redirect_stdout(io.StringIO()):
   exec(compile(''.join(nb['cells'][i].get('source',[])),f'cell{i}','exec'),ns)
 return ns


def read_hourly(path:Path):
 df=pd.read_csv(path,parse_dates=['timestamp'])
 required=['timestamp','ws50m','ghi_kwh_m2','t2m_c']
 missing=[c for c in required if c not in df.columns]
 if missing: raise RuntimeError(f'missing columns: {missing}')
 if len(df)==8784:
  leap=(df['timestamp'].dt.month==2)&(df['timestamp'].dt.day==29)
  if int(leap.sum())!=24: raise RuntimeError('8784-row input does not contain exactly 24 Feb-29 hours')
  df=df.loc[~leap].reset_index(drop=True)
 if len(df)!=8760: raise RuntimeError(f'expected 8760 primary rows, found {len(df)}')
 if df[required[1:]].isna().any().any(): raise RuntimeError('missing weather values are not permitted')
 if not df['timestamp'].is_monotonic_increasing or df['timestamp'].duplicated().any():
  raise RuntimeError('timestamps must be strictly ordered and unique')
 return df


def catalog_keys(cfg,cats):
 units,E,B,h=cats
 keys=[(int(units[j]),float(B[j]),float(h[j])) for j in range(len(units))]
 return keys,{k:j for j,k in enumerate(keys)}


def nf_struct(F,W,cfg,cats,delta=DELTA):
 keys,key2j=catalog_keys(cfg,cats)
 durs=list(map(float,cfg.battery.duration_candidates_h)); pstep=float(cfg.battery.power_step_mw)
 wstep=delta*cfg.constraints.total_generation_capacity_mw
 wmap={round(float(v),10):i for i,v in enumerate(W)}
 vals=[]
 for iw,j in zip(*np.where(F)):
  neigh=[]
  for sgn in (-1,1):
   target=round(float(W[iw]+sgn*wstep),10)
   if target in wmap: neigh.append((wmap[target],j))
  u,b,d=keys[j]
  for du in (-1,1):
   jj=key2j.get((u+du,b,d))
   if jj is not None: neigh.append((iw,jj))
  if abs(b)<1e-12:
   nb=pstep
   if nb<=cfg.battery.power_max_mw+1e-9:
    for dd in durs:
     jj=key2j.get((u,float(nb),float(dd)))
     if jj is not None: neigh.append((iw,jj))
  else:
   nb=b-pstep
   if nb>=cfg.battery.power_min_mw-1e-9:
    jj=key2j.get((u,0.0,0.0)) if abs(nb)<1e-12 else key2j.get((u,float(nb),d))
    if jj is not None: neigh.append((iw,jj))
   nb=b+pstep
   if nb<=cfg.battery.power_max_mw+1e-9:
    jj=key2j.get((u,float(nb),d))
    if jj is not None: neigh.append((iw,jj))
   k=durs.index(float(d))
   for kk in (k-1,k+1):
    if 0<=kk<len(durs):
     jj=key2j.get((u,b,durs[kk]))
     if jj is not None: neigh.append((iw,jj))
  neigh=list(dict.fromkeys(neigh))
  if neigh: vals.append(float(np.mean([F[a,bj] for a,bj in neigh])))
 return float(np.mean(vals))


def catalog_moves(cfg,cats):
 units,E,B,h=cats; keys=[(int(units[i]),float(B[i]),float(h[i])) for i in range(len(units))]; idx={k:i for i,k in enumerate(keys)}
 durations=list(cfg.battery.duration_candidates_h); out=[]
 for u,b,d in keys:
  by=[[],[],[]]
  for du in (-1,1):
   k=(u+du,b,d)
   if k in idx: by[0].append(idx[k])
  step=cfg.battery.power_step_mw
  for db in (-step,step):
   nb=b+db
   if nb<cfg.battery.power_min_mw-1e-9 or nb>cfg.battery.power_max_mw+1e-9: continue
   nd=0.0 if abs(nb)<1e-12 else (d if d>0 else durations[0]); k=(u,float(nb),float(nd))
   if k in idx: by[1].append(idx[k])
  if b>0:
   j=durations.index(d)
   for jd in (j-1,j+1):
    if 0<=jd<len(durations):
     k=(u,b,float(durations[jd]))
     if k in idx: by[2].append(idx[k])
  out.append(by)
 return out


def rfbc(F,cfg,cats,seed=RFBC_SEED):
 nw,nc=F.shape; cm=catalog_moves(cfg,cats); jw=max(1,int(round(DELTA*(nw-1))))
 rng=np.random.default_rng(seed); crossings=0; transitions=0
 for _ in range(RFBC_N_WALKS):
  iw=int(rng.integers(nw)); j=int(rng.integers(nc)); prev=bool(F[iw,j])
  for _ in range(RFBC_N_STEPS):
   dim=int(rng.integers(0,4)); ni,nj=iw,j
   if dim==0:
    ni=int(np.clip(iw+(-jw if rng.random()<.5 else jw),0,nw-1))
   else:
    ch=cm[j][dim-1]
    if ch: nj=int(ch[int(rng.integers(len(ch)))])
   cur=bool(F[ni,nj]); crossings+=int(cur!=prev); transitions+=1; iw,j,prev=ni,nj,cur
 return float(crossings/transitions)


def ac1_one(L,cfg,cats,seed):
 nw,nc=L.shape; cm=catalog_moves(cfg,cats); jw=max(1,int(round(DELTA*(nw-1))))
 rng=np.random.default_rng(seed); ac=[]
 for _ in range(AC1_N_WALKS):
  iw=int(rng.integers(nw)); j=int(rng.integers(nc)); vals=[]
  for _ in range(AC1_N_STEPS):
   vals.append(float(L[iw,j])); dim=int(rng.integers(0,4)); ni,nj=iw,j
   if dim==0: ni=int(np.clip(iw+(-jw if rng.random()<.5 else jw),0,nw-1))
   else:
    ch=cm[j][dim-1]
    if ch: nj=int(ch[int(rng.integers(len(ch)))])
   iw,j=ni,nj
  v=np.asarray(vals)
  if np.std(v[:-1])>1e-15 and np.std(v[1:])>1e-15:
   ac.append(float(np.corrcoef(v[:-1],v[1:])[0,1]))
 return float(np.mean(ac))


def profile(input_csv:Path):
 ns=load_model_namespace(); hourly=read_hourly(input_csv)
 i1=next(z for z in ns['INSTANCIAS'] if z.code=='I1'); cfg=i1.config
 W=np.linspace(0,cfg.constraints.total_generation_capacity_mw,NW); cats=ns['mixed_catalog_arrays'](cfg)
 L,A,_=ns['simulate_mixed_grid'](hourly,cfg,W,cats)
 ac1=float(np.mean([ac1_one(L,cfg,cats,s) for s in AC1_SEEDS]))
 l=L.reshape(-1); ag=A.reshape(-1)
 units,E,B,h=cats; BE=B*h; nc=len(E)
 X=np.column_stack([np.repeat(W,nc),np.tile(E,len(W)),np.tile(B,len(W)),np.tile(BE,len(W))]).astype(float)
 lo=X.min(0); span=np.maximum(X.max(0)-lo,1e-12); X=(X-lo)/span
 raw=float(spearmanr(l,ag).statistic)
 rows=[]
 for tau in TAUS:
  F=ag.reshape(A.shape)<=tau+1e-12; feas=F.reshape(-1); inf=~feas; viol=np.maximum(ag-tau,0)/tau
  if inf.any() and feas.any():
   tree=cKDTree(X[feas]); d,_=tree.query(X[inf],k=1,workers=-1)
   vdc=float(spearmanr(viol[inf],d).statistic); med=float(np.median(d)); q90=float(np.quantile(d,.9))
  else:
   vdc=med=q90=float('nan')
  rows.append(dict(tau=tau,FR=float(feas.mean()),RFBC_frozen=rfbc(F,cfg,cats),NF_struct_5pct=nf_struct(F,W,cfg,cats),VDC=vdc,FVC_all=float(spearmanr(l,viol).statistic),nearest_feas_median=med,nearest_feas_q90=q90,AC1_obj_unified=ac1,raw_spearman_f_AGSR=raw))
 return pd.DataFrame(rows)


def development_compare(df,reference:Path):
 ref=pd.read_csv(reference)
 cols=['FR','RFBC_frozen','NF_struct_5pct','VDC','FVC_all','nearest_feas_median','nearest_feas_q90','AC1_obj_unified','raw_spearman_f_AGSR']
 m=ref.merge(df,on='tau',suffixes=('_ref','_new'))
 rep={}
 for c in cols:
  d=np.abs(m[c+'_ref']-m[c+'_new']); rep[c+'_max_abs_diff']=float(d.max())
 # deterministic metrics should reproduce to numerical precision; Monte-Carlo random walks are also seeded.
 tolerances={c:1e-12 for c in cols}
 # The consolidated dose-response CSV stores raw_spearman_f_AGSR rounded to 6 decimals;
 # all other compared columns retain full precision.
 tolerances['raw_spearman_f_AGSR']=5e-7
 rep['tolerances']=tolerances
 rep['pass']=all(rep[c+'_max_abs_diff']<=tolerances[c] for c in cols)
 return rep


def main():
 ap=argparse.ArgumentParser(); ap.add_argument('input_csv',type=Path); ap.add_argument('--year',type=int,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--development-check',action='store_true'); ap.add_argument('--confirmatory',action='store_true'); ap.add_argument('--authorization',type=Path,default=ROOT/'holdout_source_authorization.json'); ap.add_argument('--manifest',type=Path,default=ROOT/'Manuscript_A_freeze_manifest_v3.json'); ap.add_argument('--weather-provenance',type=Path,default=ROOT/'holdout_weather_frozen/holdout_weather_provenance.json'); args=ap.parse_args()
 guard=None
 if args.confirmatory:
  if args.development_check: raise SystemExit('--development-check is prohibited in confirmatory mode')
  from holdout_analysis_guard import verify_confirmatory_input
  guard=verify_confirmatory_input(year=args.year,input_csv=args.input_csv,authorization=args.authorization,manifest=args.manifest,weather_provenance=args.weather_provenance)
 elif args.year!=2008:
  raise SystemExit('non-2008 structural analysis requires --confirmatory and provenance authorization')
 df=profile(args.input_csv); args.out.parent.mkdir(parents=True,exist_ok=True); df.to_csv(args.out,index=False)
 meta={'year':args.year,'confirmatory':args.confirmatory,'guard':guard,'input_csv':str(args.input_csv),'input_sha256':sha256_file(args.input_csv),'notebook_sha256':sha256_file(NB),'output_sha256':sha256_file(args.out),'parameters':{'NW':NW,'delta':DELTA,'rfbc_seed':RFBC_SEED,'rfbc_walks':RFBC_N_WALKS,'rfbc_steps':RFBC_N_STEPS,'ac1_seeds':AC1_SEEDS,'ac1_walks':AC1_N_WALKS,'ac1_steps':AC1_N_STEPS,'taus':TAUS}}
 if args.development_check:
  if args.year!=2008: raise SystemExit('--development-check is only permitted for 2008')
  rep=development_compare(df,ROOT/'P0_AGSR_200MW_structural_dose_response_FINAL.csv'); meta['development_reproduction']=rep
  if not rep['pass']:
   (args.out.with_suffix('.metadata.json')).write_text(json.dumps(meta,indent=2,default=str)+'\n'); print(df.to_string(index=False)); print(json.dumps(rep,indent=2)); return 2
 (args.out.with_suffix('.metadata.json')).write_text(json.dumps(meta,indent=2,default=str)+'\n')
 print(df.to_string(index=False)); print(json.dumps(meta.get('development_reproduction',{}),indent=2)); return 0

if __name__=='__main__': raise SystemExit(main())
