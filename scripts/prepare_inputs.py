"""Prepare local input archives required by the existing experiment scripts."""
from pathlib import Path
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FACTORIAL = ROOT / 'experiments' / 'Factorial_Revision_Final'
MODEL = 'Manuscript_A_A4_holdout_package'
ARCHIVES = FACTORIAL / 'source_archives'


def archive_tree(folder, destination, prefix=''):
    """Archive the public input files without modifying their contents."""
    with zipfile.ZipFile(destination, 'w', zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(folder.rglob('*')):
            if path.is_file() and '__pycache__' not in path.parts:
                archive.write(path, str(Path(prefix) / path.relative_to(folder)))


def main():
    ARCHIVES.mkdir(parents=True, exist_ok=True)
    archive_tree(ROOT / 'source' / MODEL, ARCHIVES / 'Manuscript_A_A4_Campana_bundle.zip', MODEL)
    archive_tree(ROOT / 'experiments' / 'formulation_comparison' / 'results',
                 ARCHIVES / 'Manuscript_A_E5_Experimentacion.zip', 'results')
    archive_tree(ROOT / 'results' / 'interannual',
                 ARCHIVES / 'Manuscript_A_A4_Campana_RESULTADOS (1).zip')
    # The physics controls load the original model from this legacy location.
    shutil.copytree(ROOT / 'source' / MODEL, FACTORIAL / 'inputs' / MODEL,
                    dirs_exist_ok=True)
    print(f'Local input archives prepared in {ARCHIVES.relative_to(ROOT)}')


if __name__ == '__main__':
    main()
