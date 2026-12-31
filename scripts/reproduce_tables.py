"""Recalculate the core factorial tables from archived grids and checkpoints.

This is a short, deterministic analysis entry point. It does not rerun dispatch
or search. Outputs are placed in a separate directory to protect archived data.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENTS = ROOT / 'experiments'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT / 'work' / 'tables')
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    factorial = EXPERIMENTS / 'Factorial_Revision_Final'
    controls = EXPERIMENTS / 'Revision_Controles'
    jobs = [
        ('target_sensitivity', 'recalculate.py', [factorial, controls]),
        ('operating_policy', 'recalculate_policy.py', [factorial / 'results', controls / 'results' / 'bounds.csv']),
    ]
    for directory, script, inputs in jobs:
        destination = out / directory
        destination.mkdir(exist_ok=True)
        local_script = destination / script
        shutil.copy2(EXPERIMENTS / directory / script, local_script)
        subprocess.run([sys.executable, str(local_script), *map(str, inputs)], check=True)
    print(f'Recalculated tables: {out}')


if __name__ == '__main__':
    main()
