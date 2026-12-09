"""Stage an isolated P0-B40 workspace and build the eight material callbacks."""
import argparse
import platform
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
CASES = [f'{material}_C{n:03d}' for material in ('TBBA','PIB') for n in (1,2,5,100)]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--compiler', default='clang')
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64':
        parser.error('Only the macOS ARM64 external library build has been checked.')
    run = args.run_dir.resolve()
    run.mkdir(parents=True, exist_ok=False)
    for relative in ('models/material','models/preload','models/pilot','models/cycle','models/alerts',
                     'data/preload','data/pilot','data/cycle','data/alerts','logs','reports',
                     'postprocess/first_preload/data/cycle','postprocess/first_preload/logs'):
        (run / relative).mkdir(parents=True)
    shutil.copytree(ROOT/'inputs',run/'inputs')
    shutil.copytree(ROOT/'reference/inputs',run/'postprocess/first_preload/inputs')
    for case in CASES:
        source = ROOT/'native'/case/'phase_material.c'
        destination = run/f'models/material/lib{case.lower()}_phase_radial_hzz0.dylib'
        subprocess.run([args.compiler,'-std=c11','-O2','-dynamiclib','-fPIC',
                        '-o',str(destination),str(source),'-lm'],check=True)
    print(run)

if __name__ == '__main__':
    main()
