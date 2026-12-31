"""Run one stage of the frozen interannual study using local repository paths.

The original scripts remain byte-identical. Only their working-directory and
notebook path globals are supplied by this entry point.
"""
import argparse
import importlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / 'source' / 'Manuscript_A_A4_holdout_package'
YEARS = [*range(2001, 2008), *range(2009, 2016)]
STAGES = {
    'landscape': 'holdout_structural_profile',
    'reference': 'holdout_exact_reference',
    'search': 'holdout_solver_campaign',
    'random-mass': 'holdout_random_target_mass',
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=STAGES)
    parser.add_argument('year', type=int, choices=YEARS)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    weather = MODEL / 'holdout_weather_frozen_A4'
    sys.path.insert(0, str(MODEL))
    module = importlib.import_module(STAGES[args.stage])
    module.ROOT = MODEL
    module.NB = MODEL / 'H2_HRES_trabajo(1).ipynb'
    sys.argv = [module.__file__, str(weather / f'hourly_{args.year}_UTC_primary8760.csv'),
                '--year', str(args.year), '--out', str(out), '--confirmatory',
                '--authorization', str(MODEL / 'audit' / 'holdout_source_authorization_v2.json'),
                '--manifest', str(MODEL / 'Manuscript_A_freeze_manifest_v3.json'),
                '--weather-provenance', str(weather / 'holdout_weather_provenance.json')]
    if args.stage == 'random-mass':
        sys.argv.extend(['--exact-csv', str(ROOT / 'results' / 'interannual' / f'exact_{args.year}.csv')])
    return module.main()


if __name__ == '__main__':
    raise SystemExit(main())
