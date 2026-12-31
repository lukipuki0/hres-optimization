#!/usr/bin/env python3
"""NASA POWER source-equivalence gate for Manuscript A.

PRE-DATA script. Default action retrieves ONLY the 2008 development year and
compares it with the frozen hourly_2008.csv. It intentionally does not retrieve
hold-out years. Hold-out retrieval must be enabled in a separate post-gate run.

Frozen request:
- point: 41.70 N, 110.43 E
- temporal: hourly
- community: RE
- parameters: WS50M,T2M,ALLSKY_SFC_SW_DWN
- time-standard: UTC (explicit; POWER hourly defaults to LST otherwise)

The original artifact did not record the POWER release/API version, so failure
of numerical equivalence is a source-version finding, not grounds for changing
comparison tolerances after inspection.
"""
from __future__ import annotations
import argparse, json, math, sys, hashlib
from pathlib import Path
import pandas as pd
import requests

BASE = "https://power.larc.nasa.gov/api/temporal/hourly/point"
LAT, LON = 41.70, 110.43
PARAMS = "WS50M,T2M,ALLSKY_SFC_SW_DWN"
FROZEN = Path("/mnt/data/hourly_2008.csv")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def _sha256_file(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def fetch_year(year: int) -> tuple[pd.DataFrame, dict, dict, bytes]:
    params = {
        "parameters": PARAMS,
        "community": "RE",
        "longitude": LON,
        "latitude": LAT,
        "start": f"{year}0101",
        "end": f"{year}1231",
        "format": "JSON",
        "time-standard": "UTC",
    }
    r = requests.get(BASE, params=params, timeout=120)
    r.raise_for_status()
    raw_bytes = r.content
    payload = r.json()
    p = payload["properties"]["parameter"]
    keys = sorted(set(p["WS50M"]) & set(p["T2M"]) & set(p["ALLSKY_SFC_SW_DWN"]))
    # Require explicit unit metadata before converting solar irradiance.
    param_meta = payload.get("parameters") or {}
    solar_meta = param_meta.get("ALLSKY_SFC_SW_DWN", {}) if isinstance(param_meta, dict) else {}
    solar_unit = str(solar_meta.get("units", solar_meta.get("unit", ""))).lower().replace(" ", "")
    if not solar_unit:
        raise RuntimeError("POWER response lacks explicit ALLSKY_SFC_SW_DWN unit metadata; abort rather than assume units")
    if ("w/m" in solar_unit) or ("wh/m" in solar_unit):
        solar_to_kwh_m2 = 1.0/1000.0
    elif ("kwh/m" in solar_unit) or ("kw-hr/m" in solar_unit) or ("kwhr/m" in solar_unit):
        solar_to_kwh_m2 = 1.0
    else:
        raise RuntimeError(f"Unrecognized hourly solar unit {solar_unit!r}; abort rather than assume conversion")

    rows = []
    for k in keys:
        ws = p["WS50M"][k]
        t = p["T2M"][k]
        ghi_raw = p["ALLSKY_SFC_SW_DWN"][k]
        if any(v is None or float(v) <= -998 for v in (ws,t,ghi_raw)):
            rows.append((pd.to_datetime(k, format="%Y%m%d%H"), math.nan, math.nan, math.nan))
        else:
            rows.append((pd.to_datetime(k, format="%Y%m%d%H"), float(ws), float(ghi_raw)*solar_to_kwh_m2, float(t)))
    df = pd.DataFrame(rows, columns=["timestamp","ws50m_raw","ghi_kwh_m2_raw","t2m_c_raw"])
    header = payload.get("header") or {}
    # The request explicitly asks for UTC. If the response also declares a time standard,
    # require agreement rather than silently accepting a different convention.
    declared_ts = None
    if isinstance(header, dict):
        for key in ("time_standard", "time-standard", "time standard", "time"):
            if key in header:
                declared_ts = str(header[key]).upper()
                break
    if declared_ts is not None and "UTC" not in declared_ts:
        raise RuntimeError(f"POWER response declares non-UTC time standard: {declared_ts!r}")

    meta = {
        "request_url": r.url,
        "status_code": r.status_code,
        "parameters_meta": payload.get("parameters"),
        "header": header,
        "messages": payload.get("messages"),
        "declared_time_standard": declared_ts,
        "raw_payload_sha256": _sha256_bytes(raw_bytes),
    }
    return df, meta, payload, raw_bytes


def compare_2008(cur: pd.DataFrame, frozen_path: Path):
    old = pd.read_csv(frozen_path, parse_dates=["timestamp"])
    report = {}
    report["n_current"] = len(cur); report["n_frozen"] = len(old)
    report["timestamps_exact"] = cur["timestamp"].equals(old["timestamp"])
    merged = old.merge(cur, on="timestamp", how="outer", indicator=True)
    report["timestamp_merge_counts"] = merged["_merge"].value_counts().to_dict()
    both = merged[merged["_merge"] == "both"].copy()
    # Predeclared rounding-compatible comparison based on precision of frozen artifact.
    both["ws_cur"] = both["ws50m_raw"].round(2)
    both["t_cur"] = both["t2m_c_raw"].round(2)
    both["ghi_cur"] = both["ghi_kwh_m2_raw"].round(5)
    report["ws_exact_after_round2_share"] = float((both.ws_cur == both.ws50m).mean())
    report["t_exact_after_round2_share"] = float((both.t_cur == both.t2m_c).mean())
    report["ghi_exact_after_round5_share"] = float((both.ghi_cur == both.ghi_kwh_m2).mean())
    for name,a,b in [
        ("ws50m",both.ws_cur,both.ws50m),
        ("t2m_c",both.t_cur,both.t2m_c),
        ("ghi_kwh_m2",both.ghi_cur,both.ghi_kwh_m2),
    ]:
        d=(a-b).abs()
        report[name+"_max_abs_after_round"] = float(d.max())
        report[name+"_mean_abs_after_round"] = float(d.mean())
        report[name+"_n_mismatch"] = int((d>0).sum())
    report["gate_A_pass"] = bool(
        report["n_current"] == report["n_frozen"] == 8784
        and report["timestamps_exact"]
        and report["ws50m_n_mismatch"] == 0
        and report["t2m_c_n_mismatch"] == 0
        and report["ghi_kwh_m2_n_mismatch"] == 0
    )
    return report


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--frozen", type=Path, default=FROZEN)
    ap.add_argument("--out", type=Path, default=Path("/mnt/data/nasa_gate_2008"))
    args=ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cur,meta,payload,raw_bytes=fetch_year(2008)
    raw_path=args.out/"current_power_2008_UTC_raw.json"
    raw_path.write_bytes(raw_bytes)
    cur.to_csv(args.out/"current_power_2008_UTC.csv", index=False)
    meta["frozen_csv_sha256"] = _sha256_file(args.frozen)
    meta["saved_raw_json_sha256"] = _sha256_file(raw_path)
    (args.out/"request_metadata.json").write_text(json.dumps(meta,indent=2,default=str))
    rep=compare_2008(cur,args.frozen)
    rep["frozen_csv_sha256"] = meta["frozen_csv_sha256"]
    rep["current_raw_json_sha256"] = meta["saved_raw_json_sha256"]
    (args.out/"gate_A_report.json").write_text(json.dumps(rep,indent=2))
    print(json.dumps(rep,indent=2))
    if not rep["gate_A_pass"]:
        print("\nGATE A FAILED: DO NOT RETRIEVE/INSPECT HOLD-OUT YEARS. Execute pre-frozen Bridge Gate B first.", file=sys.stderr)
        return 2
    print("\nGATE A PASSED. Hold-out retrieval may proceed under the separately frozen protocol.")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
