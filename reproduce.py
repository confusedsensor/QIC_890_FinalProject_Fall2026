"""Regenerate the QIC 890 analysis from the included digitized data."""
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
STEPS=(
    'checks/check_sideband_ratio.py',
    'scripts/fig5.py',
    'scripts/fig6.py',
    'checks/check_radial_visibility.py',
    'scripts/phoenix.py',
    'checks/check_phoenix.py',
    'scripts/rabi.py',
)


def main():
    if not __debug__:
        raise SystemExit('Run Python without -O to keep validation checks active.')
    for directory in ('data/processed','figures'):
        (ROOT/directory).mkdir(parents=True,exist_ok=True)
    # Small matrices run more efficiently without multithreaded BLAS overhead.
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for script in STEPS:
        print(f'\nRunning {script}',flush=True)
        subprocess.run([sys.executable,str(ROOT/script)],cwd=ROOT,env=env,check=True)
    print('Completed. Tables are in data/processed and plots in figures.')


if __name__=='__main__':
    main()
