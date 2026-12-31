#!/usr/bin/env python3
"""A4 guarded retrieval for the 14-year symmetric confirmatory cohort.

Years: 2001-2007 and 2009-2015. No subset option exists.
Weather retrieval requires a v2 A4 source authorization bound to manifest v3.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
import pandas as pd

ROOT = Path('/mnt/data')
sys.path.insert(0, str(ROOT))
from nasa_power_holdout_gate_v2 import fetch_year  # noqa: E402

HOLDOUT_YEARS = list(range(2001, 2008)) + list(range(2009, 2016))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def verify_authorization(auth_path: Path, manifest_path: Path) -> tuple[dict, dict]:
    if not auth_path.exists():
        raise RuntimeError('authorization file missing; HOLD-OUT RETRIEVAL REFUSED')
    if not manifest_path.exists():
        raise RuntimeError('freeze manifest missing; HOLD-OUT RETRIEVAL REFUSED')
    auth = load_json(auth_path); manifest = load_json(manifest_path)
    if manifest.get('status') != 'PRE_HOLDOUT_FROZEN_A4':
        raise RuntimeError('manifest is not PRE_HOLDOUT_FROZEN_A4')
    if manifest.get('holdout_years') != HOLDOUT_YEARS or auth.get('authorized_years') != HOLDOUT_YEARS:
        raise RuntimeError('A4 year set mismatch')
    if auth.get('route') not in {'A_PASS', 'B_SOURCE_COMPATIBLE'}:
        raise RuntimeError('authorization route invalid')
    if auth.get('authorization_independent_of_optimization_outcome') is not True:
        raise RuntimeError('authorization lacks A4 anti-selection assertion')
    if auth.get('manifest_sha256') != sha256_file(manifest_path):
        raise RuntimeError('freeze manifest changed after authorization; retrieval refused')
    gate_hash_expected = manifest.get('files', {}).get('nasa_power_holdout_gate_v2.py', {}).get('sha256')
    gate_path = ROOT / 'nasa_power_holdout_gate_v2.py'
    if not gate_hash_expected or sha256_file(gate_path) != gate_hash_expected:
        raise RuntimeError('Gate-A fetch implementation differs from frozen manifest')
    return auth, manifest


def primary_8760(frame: pd.DataFrame, year: int) -> pd.DataFrame:
    frame = frame.copy(); ts = frame['timestamp']
    leap_mask = (ts.dt.month == 2) & (ts.dt.day == 29)
    n_feb29 = int(leap_mask.sum())
    expected = 24 if pd.Timestamp(year=year, month=12, day=31).is_leap_year else 0
    if n_feb29 != expected:
        raise RuntimeError(f'{year}: expected {expected} Feb-29 hours, found {n_feb29}')
    if expected:
        frame = frame.loc[~leap_mask].reset_index(drop=True)
    if len(frame) != 8760:
        raise RuntimeError(f'{year}: primary horizon must contain 8760 rows, found {len(frame)}')
    return frame


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--authorization', type=Path, default=ROOT/'holdout_source_authorization_v2.json')
    ap.add_argument('--manifest', type=Path, default=ROOT/'Manuscript_A_freeze_manifest_v3.json')
    ap.add_argument('--out', type=Path, default=ROOT/'holdout_weather_frozen_A4')
    args = ap.parse_args()
    auth, manifest = verify_authorization(args.authorization, args.manifest)
    args.out.mkdir(parents=True, exist_ok=True)

    records=[]
    for year in HOLDOUT_YEARS:
        df, meta, payload, raw_bytes = fetch_year(year)
        raw_path=args.out/f'NASA_POWER_{year}_UTC_raw.json'; raw_path.write_bytes(raw_bytes)
        full=df.rename(columns={'ws50m_raw':'ws50m','ghi_kwh_m2_raw':'ghi_kwh_m2','t2m_c_raw':'t2m_c'})[
            ['timestamp','ws50m','ghi_kwh_m2','t2m_c']]
        if full[['ws50m','ghi_kwh_m2','t2m_c']].isna().any().any():
            raise RuntimeError(f'{year}: missing weather value; no imputation permitted')
        full_path=args.out/f'hourly_{year}_UTC_full.csv'; full.to_csv(full_path,index=False)
        primary=primary_8760(full,year)
        primary_path=args.out/f'hourly_{year}_UTC_primary8760.csv'; primary.to_csv(primary_path,index=False)
        meta_path=args.out/f'NASA_POWER_{year}_request_metadata.json'; meta_path.write_text(json.dumps(meta,indent=2,default=str,sort_keys=True)+'\n')
        records.append({'year':year,'n_raw':len(full),'n_primary':len(primary),'raw_json_sha256':sha256_file(raw_path),
                        'full_csv_sha256':sha256_file(full_path),'primary_csv_sha256':sha256_file(primary_path),
                        'metadata_sha256':sha256_file(meta_path)})

    provenance={'schema':'Manuscript_A_holdout_weather_provenance_v2_A4','authorization_route':auth['route'],
                'classification':auth['classification'],'authorization_sha256':sha256_file(args.authorization),
                'freeze_manifest_sha256':sha256_file(args.manifest),'years':records,
                'primary_preprocessing':'remove exactly Feb 29 for leap years; no interpolation; measured WS50M; UTC'}
    p=args.out/'holdout_weather_provenance.json'; p.write_text(json.dumps(provenance,indent=2,sort_keys=True)+'\n')
    print(json.dumps(provenance,indent=2,sort_keys=True)); return 0

if __name__=='__main__': raise SystemExit(main())
