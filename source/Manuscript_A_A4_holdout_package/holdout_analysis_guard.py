"""A4 execution addendum: reconstructed guard, not part of original freeze.
No optimization outcomes are read to authorize a year. Route A only for this bundle.
"""
from pathlib import Path
import hashlib, json, calendar
import pandas as pd
import numpy as np
YEARS = tuple(range(2001,2008))+tuple(range(2009,2016))
MANIFEST_HASH = 'b6d176ffdbc115f2bc46ccfe37328f7f8a766b3339bcc9dc60d7475a079bd160'
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def require(ok, msg):
    if not ok: raise RuntimeError('A4 guard: '+msg)
def load(p): return json.loads(Path(p).read_text())
def verify_confirmatory_input(*,year,input_csv,authorization,manifest,weather_provenance):
    manifest, authorization, weather_provenance, input_csv = map(Path,(manifest,authorization,weather_provenance,input_csv))
    m,a,p=map(load,(manifest,authorization,weather_provenance))
    require(sha(manifest)==MANIFEST_HASH==a['manifest_sha256']==p['freeze_manifest_sha256'],'manifest chain')
    require(m['schema']=='Manuscript_A_freeze_manifest_v3_A4' and m['status']=='PRE_HOLDOUT_FROZEN_A4','manifest state')
    require(m['development_year']==2008 and tuple(m['holdout_years'])==YEARS and tuple(a['authorized_years'])==YEARS,'year cohort')
    require(year in YEARS,'unauthorized year')
    require(a['schema']=='Manuscript_A_holdout_source_authorization_v2_A4' and a['route']=='A_PASS' and a['authorization_independent_of_optimization_outcome'] is True and a['no_manual_override'] is True,'authorization flags')
    require(p['schema']=='Manuscript_A_holdout_weather_provenance_v2_A4' and p['authorization_route']=='A_PASS' and sha(authorization)==p['authorization_sha256'],'provenance chain')
    gate=authorization.parent/'gate_A_report_decimal_corrected.json'; g=load(gate)
    require(sha(gate)==a['source_report_sha256'] and g['gate_A_pass'] is True and g['current_raw_json_sha256']==a['source_2008_raw_payload_sha256'] and g['manifest_sha256']==MANIFEST_HASH and g['frozen_csv_sha256']==m['files']['hourly_2008.csv']['sha256'],'Gate A evidence')
    require(g['timestamps_exact'] is True and g['source_metadata_verified'] is True and g['optimization_outcomes_inspected'] is False,'gate integrity')
    require(all(v['mismatches_after_symmetric_rounding']==0 for v in g['variables'].values()),'decimal mismatch')
    require(tuple(r['year'] for r in p['years'])==YEARS,'provenance cohort')
    r=next(r for r in p['years'] if r['year']==year)
    w=weather_provenance.parent
    require(input_csv.resolve()==(w/f'hourly_{year}_UTC_primary8760.csv').resolve(),'only the primary authorized CSV is permitted')
    for path,key in [(input_csv,'primary_csv_sha256'),(w/f'hourly_{year}_UTC_full.csv','full_csv_sha256'),(w/f'NASA_POWER_{year}_UTC_raw.json','raw_json_sha256'),(w/f'NASA_POWER_{year}_request_metadata.json','metadata_sha256')]:
        require(sha(path)==r[key],f'checksum: {path.name}')
    require(r['n_primary']==8760 and r['n_raw']==8760+24*calendar.isleap(year),'row manifest')
    df=pd.read_csv(input_csv,parse_dates=['timestamp']); expected=pd.date_range(f'{year}-01-01',f'{year}-12-31 23:00',freq='h'); expected=expected[~((expected.month==2)&(expected.day==29))]
    require(len(df)==8760 and list(df.columns)==['timestamp','ws50m','ghi_kwh_m2','t2m_c'] and pd.DatetimeIndex(df.timestamp).equals(expected),'primary calendar/schema')
    vals=df.iloc[:,1:].to_numpy(dtype=float); require(np.isfinite(vals).all() and (vals!=-999).all(),'invalid values')
    return {'year':year,'route':'A_PASS','manifest_sha256':MANIFEST_HASH,'authorization_sha256':sha(authorization),'weather_provenance_sha256':sha(weather_provenance),'input_sha256':sha(input_csv),'guard_sha256':sha(__file__)}
