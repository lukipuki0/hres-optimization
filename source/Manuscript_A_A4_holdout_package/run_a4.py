"""Execution only. Resume at completed year/stage. No outcome-based exclusions."""
import argparse, sys, os, json, hashlib, subprocess, shutil, time, platform
from pathlib import Path
import pandas as pd
import numpy as np
from holdout_analysis_guard import verify_confirmatory_input,sha,YEARS,require
P=Path(__file__).resolve().parent
A=P/'audit'; W=P/'holdout_weather_frozen_A4'; M=P/'Manuscript_A_freeze_manifest_v3.json'; AUTH=A/'holdout_source_authorization_v2.json'; PROV=W/'holdout_weather_provenance.json'
SCRIPTS={'structural':'holdout_structural_profile.py','exact':'holdout_exact_reference.py','solvers':'holdout_solver_campaign.py','target_mass':'holdout_random_target_mass.py'}
def verify_all():
    m=json.loads(M.read_text()); require(sha(M)==sha(A/M.name),'manifest copies')
    for name in ['H2_HRES_trabajo(1).ipynb','hourly_2008.csv', 'holdout_confirmatory_analysis_v2.py','holdout_exact_reference.py','holdout_structural_profile.py','holdout_solver_campaign.py','holdout_fetch_guarded_v2.py','holdout_source_authorize_v2.py','nasa_power_holdout_gate_v2.py']:
        require(sha(P/name)==m['files'][name]['sha256'],'frozen file '+name)
    require(sha(P/'src/hourly_2008.csv')==sha(P/'hourly_2008.csv'),'development source')
    return [verify_confirmatory_input(year=y,input_csv=W/f'hourly_{y}_UTC_primary8760.csv',authorization=AUTH,manifest=M,weather_provenance=PROV) for y in YEARS]
def write_json(path,x):
    tmp=path.with_suffix(path.suffix+'.tmp'); tmp.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n'); tmp.replace(path)
def validate_output(stage,out):
    d=pd.read_csv(out); meta=json.loads(out.with_suffix('.metadata.json').read_text())
    expected={.1,.15,.2,.25,.3} if stage=='structural' else {.1,.2}; require(set(d.tau)==expected,'output tau grid')
    if stage=='solvers':
        require(len(d)==180 and set(d.algorithm)=={'gwo','ga','random'} and (d.n_evaluations==600).all(),'solver rows/budget')
        require(all(sorted(g.replicate.tolist())==list(range(42,72)) for _,g in d.groupby(['tau','algorithm'])),'solver seeds')
        require(len(d.groupby(['tau','algorithm']))==6,'solver cells')
        require((d.n_unique_evaluations+d.n_duplicates==d.n_evaluations).all(),'evaluation accounting')
    else:
        require(len(d)==len(expected),'output rows')
    if stage=='exact': require((d.wind_step_mw==.01).all() and (d.n_wind==20001).all() and (d.n_catalogs==341).all(),'exact domain')
    return meta

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--preflight-only',action='store_true'); args=ap.parse_args(); dest=args.out.resolve(); dest.mkdir(parents=True,exist_ok=True)
    checks=verify_all(); import scipy
    env={'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__}
    binding={'manifest':sha(M),'auth':sha(AUTH),'provenance':sha(PROV),'guard':sha(P/'holdout_analysis_guard.py'),'runner':sha(__file__),'scripts':{s:sha(P/f) for s,f in SCRIPTS.items()},'environment':env}
    bound=dest/'execution_binding.json'
    if bound.exists(): require(json.loads(bound.read_text())==binding,'resume identity/environment mismatch; preserve previous files and use same environment')
    else: write_json(bound,binding)
    write_json(dest/'preflight.json',{'status':'PASS','years':checks,'optimization_executed':False})
    print('PREFLIGHT PASS: all 14 authorized years; no optimization yet',flush=True)
    if args.preflight_only: return
    # Frozen scripts require this specific directory; copy only validated originals.
    legacy=Path('/mnt/data'); legacy.mkdir(parents=True,exist_ok=True); (legacy/'src').mkdir(exist_ok=True)
    for rel in ['H2_HRES_trabajo(1).ipynb','src/hourly_2008.csv']:
        if (P/rel).resolve()!=(legacy/rel).resolve(): shutil.copy2(P/rel,legacy/rel)
        require(sha(legacy/rel)==sha(P/rel),'legacy copy '+rel)
    local=P/'local_stage'; local.mkdir(exist_ok=True)
    for year in YEARS:
        guard=checks[YEARS.index(year)]
        for stage,script in SCRIPTS.items():
            stem=f'{stage}_{year}'; final=dest/(stem+'.csv'); meta=final.with_suffix('.metadata.json'); done=dest/(stem+'.done.json')
            if done.exists():
                d=json.loads(done.read_text()); require(d['output']==sha(final) and d['metadata']==sha(meta) and d['binding']==sha(bound),'checkpoint mismatch '+stem); require(validate_output(stage,final)['guard']==guard,'checkpoint guard '+stem); print('SKIP verified',stem,flush=True); continue
            out=local/(stem+'.csv'); out.unlink(missing_ok=True); out.with_suffix('.metadata.json').unlink(missing_ok=True)
            cmd=[sys.executable,'-u',str(P/script),str(W/f'hourly_{year}_UTC_primary8760.csv'),'--year',str(year),'--out',str(out),'--confirmatory','--authorization',str(AUTH),'--manifest',str(M),'--weather-provenance',str(PROV)]
            if stage=='exact': cmd+=['--wind-step','0.01']
            if stage=='target_mass': cmd+=['--exact-csv',str(dest/f'exact_{year}.csv')]
            print('START',stem,flush=True); t=time.time()
            with (dest/(stem+'.log')).open('a', buffering=1) as log:
                log.write('\nSTART '+str(time.time())+'\n'); proc=subprocess.Popen(cmd,cwd=P,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1)
                for line in proc.stdout: log.write(line); print(line,end='',flush=True)
                rc=proc.wait(); log.write('RETURN '+str(rc)+'\n')
            require(rc==0,'stage failed '+stem+'; log retained; do not skip')
            require(validate_output(stage,out)['guard']==guard,'output guard '+stem)
            for s,f in [(out,final),(out.with_suffix('.metadata.json'),meta)]:
                temp=f.with_suffix(f.suffix+'.tmp'); shutil.copy2(s,temp); temp.replace(f)
            write_json(done,{'output':sha(final),'metadata':sha(meta),'binding':sha(bound),'elapsed_s':time.time()-t})
            print('CHECKPOINT',stem,flush=True)
    write_json(dest/'campaign_status.json',{'status':'RAW_CAMPAIGN_COMPLETE','years':list(YEARS),'solver_runs':2520,'stages':56,'confirmatory_statistics_executed':False})
    print('RAW CAMPAIGN COMPLETE: archive and return results; no statistical inference executed.',flush=True)
if __name__=='__main__': main()
