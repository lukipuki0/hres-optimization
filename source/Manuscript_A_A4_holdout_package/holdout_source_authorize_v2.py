#!/usr/bin/env python3
"""Create source authorization for Manuscript A A4 confirmatory weather retrieval.

A4 removes optimization-outcome-conditioned authorization.
Allowed routes:
  A_PASS               current 2008 numerically matches frozen 2008 under Gate A
  B_SOURCE_COMPATIBLE  Gate A fails numerically, but current source retains the
                       same physical variables/coordinates/UTC/unit semantics.

This script never evaluates landscape or solver outcomes.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path

HOLDOUT_YEARS = list(range(2001, 2008)) + list(range(2009, 2016))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', type=Path, default=Path('/mnt/data/Manuscript_A_freeze_manifest_v3.json'))
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--gate-a-report', type=Path)
    g.add_argument('--source-b-report', type=Path,
                   help='A4 Route-B source/data-integrity report; must not contain an optimization pass/fail gate')
    ap.add_argument('--out', type=Path, default=Path('/mnt/data/holdout_source_authorization_v2.json'))
    args = ap.parse_args()

    if not args.manifest.exists():
        raise SystemExit(f'freeze manifest not found: {args.manifest}')
    manifest = load_json(args.manifest)
    if manifest.get('status') != 'PRE_HOLDOUT_FROZEN_A4':
        raise SystemExit('manifest status is not PRE_HOLDOUT_FROZEN_A4')
    if manifest.get('holdout_years') != HOLDOUT_YEARS:
        raise SystemExit('manifest hold-out year set differs from A4 year set')

    if args.gate_a_report:
        report = load_json(args.gate_a_report)
        if report.get('gate_A_pass') is not True:
            raise SystemExit('Gate A report does not pass; A_PASS authorization refused')
        route = 'A_PASS'
        classification = 'same reconstructed NASA POWER weather pipeline — interannual confirmation'
        source_payload_hash = report.get('current_raw_json_sha256')
        source_report = args.gate_a_report
    else:
        report = load_json(args.source_b_report)
        required_true = [
            'same_physical_variables', 'same_coordinates', 'utc_semantics_verified',
            'units_documented', 'required_hourly_fields_available',
            'no_undocumented_transform_required', 'holdout_outcomes_inspected_before_authorization'
        ]
        for key in required_true[:-1]:
            if report.get(key) is not True:
                raise SystemExit(f'Route B source criterion failed: {key}')
        if report.get('holdout_outcomes_inspected_before_authorization') is not False:
            raise SystemExit('Route B refused: hold-out outcomes were inspected before authorization')
        # Explicit anti-selection assertion: this route may not require a mechanism/solver result.
        if report.get('optimization_outcome_used_for_authorization') is not False:
            raise SystemExit('Route B refused: optimization outcome was used for source authorization')
        route = 'B_SOURCE_COMPATIBLE'
        classification = 'current NASA POWER source-version + interannual replication'
        source_payload_hash = report.get('current_2008_raw_json_sha256')
        source_report = args.source_b_report

    auth = {
        'schema': 'Manuscript_A_holdout_source_authorization_v2_A4',
        'route': route,
        'classification': classification,
        'authorized_years': HOLDOUT_YEARS,
        'manifest_path': str(args.manifest),
        'manifest_sha256': sha256_file(args.manifest),
        'source_report_path': str(source_report),
        'source_report_sha256': sha256_file(source_report),
        'source_2008_raw_payload_sha256': source_payload_hash,
        'authorization_independent_of_optimization_outcome': True,
        'no_manual_override': True,
    }
    args.out.write_text(json.dumps(auth, indent=2, sort_keys=True) + '\n')
    print(json.dumps(auth, indent=2, sort_keys=True))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
