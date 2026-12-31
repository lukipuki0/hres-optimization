#!/usr/bin/env python3
"""A4 year-level confirmatory analysis for Manuscript A.

Primary evidence is the fixed 14-year replication pattern, not an iid p-value.
Exact Wilcoxon/sign tests are secondary sensitivity analyses.
A segment-preserving moving-block bootstrap is provided as dependence-aware
uncertainty sensitivity for the median year-level effect.
"""
from __future__ import annotations
import argparse, itertools, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, binomtest

YEARS=tuple(list(range(2001,2008))+list(range(2009,2016)))
PRE=tuple(range(2001,2008)); POST=tuple(range(2009,2016))
ALGS=('gwo','ga','random'); TAUS=(0.10,0.20); NREP=30
BOOT_SEED=20261215; NBOOT=10000


def exact_wilcoxon_signflip(values):
    x=np.asarray(values,dtype=float); x=x[np.abs(x)>1e-15]; n=len(x)
    if n==0: return {'n_nonzero':0,'W_plus':0.0,'p_two_sided':1.0}
    ranks=rankdata(np.abs(x),method='average'); obs=float(ranks[x>0].sum()); total=float(ranks.sum()); center=total/2; dev=abs(obs-center)
    if n>22: raise ValueError('exact sign-flip enumeration intentionally limited')
    vals=np.empty(2**n,dtype=float)
    for j,signs in enumerate(itertools.product((0,1),repeat=n)):
        vals[j]=sum(r for r,s in zip(ranks,signs) if s)
    p=float(np.mean(np.abs(vals-center)>=dev-1e-15))
    return {'n_nonzero':n,'W_plus':obs,'p_two_sided':p}


def sign_test(values):
    x=np.asarray(values,dtype=float); pos=int((x>1e-15).sum()); neg=int((x<-1e-15).sum()); n=pos+neg
    p=1.0 if n==0 else float(binomtest(pos,n,0.5,alternative='two-sided').pvalue)
    return {'positive':pos,'negative':neg,'ties':len(x)-n,'p_two_sided':p}


def holm(ps):
    items=sorted(ps.items(),key=lambda kv:kv[1]); m=len(items); adj={}; running=0.0
    for i,(name,p) in enumerate(items):
        val=min(1.0,(m-i)*p); running=max(running,val); adj[name]=running
    return adj


def wilson(k,n,z=1.959963984540054):
    if n==0: return (math.nan,math.nan)
    ph=k/n; den=1+z*z/n; ctr=(ph+z*z/(2*n))/den; half=z*math.sqrt(ph*(1-ph)/n+z*z/(4*n*n))/den
    return max(0,ctr-half),min(1,ctr+half)


def moving_block_segment(x, block_len, rng):
    x=np.asarray(x,float); n=len(x)
    blocks=[x[i:i+block_len] for i in range(0,n-block_len+1)]
    out=[]
    while len(out)<n:
        b=blocks[int(rng.integers(0,len(blocks)))]; out.extend(b.tolist())
    return np.asarray(out[:n])


def segmented_block_bootstrap_ci(values_by_year, block_len=2, nboot=NBOOT, seed=BOOT_SEED):
    s=pd.Series(values_by_year,dtype=float)
    pre=np.asarray([s.loc[y] for y in PRE],float); post=np.asarray([s.loc[y] for y in POST],float)
    rng=np.random.default_rng(seed+100*block_len); stats=np.empty(nboot)
    for b in range(nboot):
        z=np.concatenate([moving_block_segment(pre,block_len,rng), moving_block_segment(post,block_len,rng)])
        stats[b]=np.median(z)
    lo,hi=np.quantile(stats,[.025,.975])
    return {'block_len':block_len,'n_boot':nboot,'median_boot_mean':float(np.mean(stats)),
            'ci95_low':float(lo),'ci95_high':float(hi)}


def load_year(root:Path,year:int):
    s=pd.read_csv(root/f'structural_{year}.csv'); e=pd.read_csv(root/f'exact_{year}.csv'); r=pd.read_csv(root/f'solvers_{year}.csv')
    if set(np.round(s.tau,2))!={.10,.15,.20,.25,.30}: raise RuntimeError(f'{year}: structural tau grid mismatch')
    if set(np.round(e.tau,2))!={.10,.20}: raise RuntimeError(f'{year}: exact reference tau mismatch')
    if not np.allclose(e.wind_step_mw,.01): raise RuntimeError(f'{year}: reference is not 0.01-MW discretized ground truth')
    if set(r.algorithm)!=set(ALGS) or set(np.round(r.tau,2))!=set(TAUS): raise RuntimeError(f'{year}: solver design mismatch')
    counts=r.groupby(['tau','algorithm']).size()
    if not (counts==NREP).all() or len(counts)!=6: raise RuntimeError(f'{year}: expected 30 runs each')
    if not (r.n_evaluations==600).all(): raise RuntimeError(f'{year}: non-600 solver budget')
    if not r.feasible.all(): raise RuntimeError(f'{year}: infeasible final best detected')
    return s,e,r


def summarize_effect(name, vals, predicted_sign):
    vals=np.asarray(vals,float)
    pred_count=int((vals<0).sum()) if predicted_sign=='negative' else int((vals>0).sum())
    out={'hypothesis':name,'prediction':predicted_sign,'n_years':len(vals),'median_effect':float(np.median(vals)),
         'q25':float(np.quantile(vals,.25)),'q75':float(np.quantile(vals,.75)),'predicted_direction_count':pred_count,
         'opposite_count':int(len(vals)-pred_count-int((np.abs(vals)<=1e-15).sum())),'ties':int((np.abs(vals)<=1e-15).sum())}
    out.update({f'iid_wilcoxon_{k}':v for k,v in exact_wilcoxon_signflip(vals).items()})
    out.update({f'iid_sign_{k}':v for k,v in sign_test(vals).items()})
    for L in (2,3):
        b=segmented_block_bootstrap_ci(dict(zip(YEARS,vals)),L)
        out.update({f'block{L}_{k}':v for k,v in b.items() if k not in {'block_len'}})
    return out


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--root',type=Path,required=True); ap.add_argument('--out-prefix',type=Path,required=True); args=ap.parse_args()
    year_rows=[]; success_rows=[]
    for y in YEARS:
        s,e,r=load_year(args.root,y); s10=s[np.isclose(s.tau,.10)].iloc[0]; s20=s[np.isclose(s.tau,.20)].iloc[0]
        row={'year':y,'period':'pre' if y<2008 else 'post','distance_from_2008':abs(y-2008),
             'delta_NF_10minus20':float(s10.NF_struct_5pct-s20.NF_struct_5pct),
             'delta_FVC_10minus20':float(s10.FVC_all-s20.FVC_all)}
        stars={float(x.tau):float(x.lcoe_star) for _,x in e.iterrows()}
        for alg in ALGS:
            med={}
            for tau in TAUS:
                z=r[(r.algorithm==alg)&np.isclose(r.tau,tau)].copy(); regrets=z.lcoe_best-stars[tau]; med[tau]=float(np.median(regrets))
                for eps in (.005,.01):
                    succ=int((regrets/stars[tau]<=eps+1e-15).sum()); lo,hi=wilson(succ,len(regrets))
                    success_rows.append({'year':y,'algorithm':alg,'tau':tau,'epsilon':eps,'successes':succ,'n':len(regrets),'success_rate':succ/len(regrets),'wilson95_low':lo,'wilson95_high':hi})
            row[f'{alg}_median_regret_tau10']=med[.10]; row[f'{alg}_median_regret_tau20']=med[.20]; row[f'{alg}_delta_regret_10minus20']=med[.10]-med[.20]
        year_rows.append(row)
    years=pd.DataFrame(year_rows); succ=pd.DataFrame(success_rows)

    definitions=[('structural','S1_NF','delta_NF_10minus20','negative'),('structural','S2_FVC','delta_FVC_10minus20','negative'),
                 ('solver','A_GWO','gwo_delta_regret_10minus20','negative'),('solver','A_GA','ga_delta_regret_10minus20','positive'),
                 ('solver','A_RANDOM','random_delta_regret_10minus20','positive')]
    summaries=[]
    for family,name,col,pred in definitions:
        out=summarize_effect(name,years[col].to_numpy(),pred); out['family']=family
        out['pre_median']=float(years.loc[years.period=='pre',col].median()); out['post_median']=float(years.loc[years.period=='post',col].median())
        summaries.append(out)
    tests=pd.DataFrame(summaries)
    # Holm only for iid sensitivity p-values; never labelled primary.
    for family in ('structural','solver'):
        idx=tests.family==family
        ps={row.hypothesis:row.iid_wilcoxon_p_two_sided for _,row in tests.loc[idx].iterrows()}
        adj=holm(ps)
        for hyp,padj in adj.items(): tests.loc[tests.hypothesis==hyp,'iid_wilcoxon_p_holm_sensitivity']=padj

    pair_rows=[]
    for d in range(1,8):
        a,b=2008-d,2008+d
        ra=years[years.year==a].iloc[0]; rb=years[years.year==b].iloc[0]
        pr={'distance':d,'year_before':a,'year_after':b}
        for _,name,col,_ in definitions: pr[f'{name}_pair_mean']=(float(ra[col])+float(rb[col]))/2
        pair_rows.append(pr)
    pairs=pd.DataFrame(pair_rows)

    args.out_prefix.parent.mkdir(parents=True,exist_ok=True)
    years.to_csv(str(args.out_prefix)+'_year_effects.csv',index=False); succ.to_csv(str(args.out_prefix)+'_secondary_success.csv',index=False)
    tests.to_csv(str(args.out_prefix)+'_effect_summaries.csv',index=False); pairs.to_csv(str(args.out_prefix)+'_symmetric_pairs.csv',index=False)
    summary={'schema':'Manuscript_A_confirmatory_analysis_v2_A4','unit_of_generalization':'year','n_years':14,'years':YEARS,
             'primary_evidence':'year-level effects + median/IQR + direction count; iid tests sensitivity only',
             'block_bootstrap':'segment-preserving moving-block, lengths 2 and 3, 10000 replicates',
             'primary_solver_endpoint':'median absolute regret','no_run_level_pooling':True}
    Path(str(args.out_prefix)+'_summary.json').write_text(json.dumps(summary,indent=2,default=str)+'\n')
    print(years.to_string(index=False)); print('\nEffect summaries\n',tests.to_string(index=False)); return 0

if __name__=='__main__': raise SystemExit(main())
