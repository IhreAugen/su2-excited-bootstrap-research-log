"""Build the continuous-time sampler and run reproducible named chains.

Uses at most two low-priority processes. Raw data stay in the specified
output directory. No previous completed chain is replaced.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import gzip
import os
import subprocess
import time
from shape import build

HERE = Path(__file__).resolve().parent
RUNS = {
    # geometry, seed, r, grid, anchor spacing, discarded sweeps, saved sweeps, Haar start
    'initial': ('pair', 371, 1, 32, 0.5, 400, 20000, 1),
    'pilot': ('flat-3', 372, 1, 32, 0.5, 200, 100, 0),
    'pair0': ('pair', 10112, 0, 64, 0.5, 2000, 120000, 1),
    'pair1': ('pair', 10113, 1, 64, 0.5, 2000, 160000, 0),
    'pair2': ('pair', 10114, 1, 128, 0.25, 2000, 160000, 1),
    'pair3': ('pair', 10115, 1, 64, 0.5, 2000, 160000, 1),
    'control': ('flat-3', 10116, 0, 32, 0.5, 1000, 12000, 1)
}
for j in range(4):
    for k, name in enumerate(['flat', 'flux']):
        RUNS[name+str(j)] = (name+'-3', 20126+2*j+k, 1, 32, 0.5, 2000, 24000, j%2)


def run_one(root, name, spec=None, observables='', flags=()):
    spec = RUNS[name] if spec is None else spec
    dest = root/(name+'.csv.gz')
    if dest.exists():
        print('kept', dest, flush=True)
        return
    partial = dest.with_suffix('.part')
    start = time.monotonic()
    with (root/(name+'.log')).open('x') as log, partial.open('xb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw, mode='wb', mtime=0, compresslevel=3) as out:
            cmd = ['nice', '-n', '10', str(root/'path_mc'), *map(str, spec[1:]),*map(str, flags)]
            p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log)
            p.stdin.write((build(spec[0])+observables).encode())
            p.stdin.close()
            for idx, line in enumerate(p.stdout):
                out.write(line)
            p.stdout.close()
            if p.wait() or idx != spec[-2]:
                raise RuntimeError(f'failed {name}, inspect partial file and log')
    partial.rename(dest)
    print('saved', name, spec[-2], 'sweeps', round(time.monotonic()-start, 2), 'seconds', flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('output', type=Path)
    ap.add_argument('jobs', nargs='*')
    ap.add_argument('--workers', type=int, choices=[1,2], default=2)
    ap.add_argument('--compiler', default='clang++')
    args = ap.parse_args()
    root = args.output.resolve()
    root.mkdir(exist_ok=True, parents=True)
    names = args.jobs or list(RUNS)
    if len(set(names)) != len(names) or any(name not in RUNS for name in names):
        raise ValueError('unknown or duplicate chain')
    subprocess.run([args.compiler,'-std=c++17','-Wall','-Wextra','-O3',str(HERE/'path_mc.cpp'),
                    '-o',str(root/'path_mc')],check=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda label: run_one(root, label), names))


if __name__ == '__main__':
    main()
