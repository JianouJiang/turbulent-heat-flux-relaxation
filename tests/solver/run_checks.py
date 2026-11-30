"""Run the five small-grid CPU suites on the packaged solver and save their measurements."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT / 'output' / 'verification',
                        help='directory for the measured values and tolerances')
    out = parser.parse_args().out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, CUDA_VISIBLE_DEVICES='')
    env.setdefault('OMP_NUM_THREADS', '1')
    suites = [
        ('dns_channel_response', 'dns_channel_response', []),
        ('multiscalar', 'multiscalar', []),
        ('pressure_split', 'pressure_split', []),
        ('controlled_step_double', 'controlled_step', ['--precision', 'double', '--device', 'cpu']),
        ('controlled_step_single', 'controlled_step', ['--precision', 'single', '--device', 'cpu']),
    ]
    for name, script, args in suites:
        subprocess.run([sys.executable, str(HERE / f'test_{script}.py'), *args, '--out', str(out / f'{name}.json')],
                       check=True, env=env, cwd=ROOT)


if __name__ == '__main__':
    main()
