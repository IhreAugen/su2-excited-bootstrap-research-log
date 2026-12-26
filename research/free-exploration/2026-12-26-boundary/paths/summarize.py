"""Reduce raw chain files to auditable batch moments. No fit or reference values.

The first column of the augmented matrix is always 1. Keep the upper
triangle of the within-batch second moment of (1, observables); thus
normalization, means, covariances and block resampling are reproducible.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import numpy as np
from run_paths import RUNS
from shape import check

CHANNELS = 'P2 P3 P4 tip1 tip2 tip4 bulk1 bulk2 bulk4'.split()
PAIR = 'same xx yy xy lag'.split()
LABELS = [f'{key}_{layer}' for layer in range(3) for key in CHANNELS]
BATCH = 1000


def calculate(src, dest, names):
    archive = {}
    records = ['name,bytes,sha256,sweeps,batch,birth,death,refresh,rotation']
    for name in names:
        path = src / (name+'.csv.gz')
        spec = RUNS[name]
        pair = spec[0]=='pair'
        keys = ['sweep','NoverTP','mag']+(PAIR if pair else LABELS)
        with gzip.open(path,'rt') as f:
            check(f.readline().strip().split(',') == keys, 'columns')
            data = np.loadtxt(f, delimiter=',')
        n, d = data.shape
        check(n == spec[-2] and np.array_equal(data[:,0], np.arange(1,n+1)), 'size/sweep')
        check(np.all(np.isfinite(data)) and np.min(data[:,1])>=0, 'finite/count')
        check(np.max(np.abs(data[:,[2,3,7]] if pair else data[:,2:]))<=1.000001, 'bounded')
        if pair:
            check(np.max(abs(data[:,2]-data[:,3]))<=1e-10, 'pair readout')
            check(np.all(data[:,6]**2 <= data[:,4]*data[:,5] + 1e-6), 'pair Cauchy')
        if not spec[2]:
            check(np.all(data[:,1] == 0), 'zero-coupling insertions')
        data[:,0] = 1
        batch = min(n, BATCH)
        check(n % batch == 0, 'batch size')
        grouped = data.reshape(-1,batch,d)
        m = grouped.transpose(0,2,1) @ grouped / batch
        i, j = np.triu_indices(d)
        archive[name] = m[:,i,j]
        log = (src / (name+'.log')).read_text().splitlines()
        last = log[-1].split()
        check(int(last[1])==spec[-2]+spec[-3] and 'seed '+str(spec[1]) in log[0], 'log')
        records.append(','.join(map(str, [name, path.stat().st_size, hashlib.sha256(path.read_bytes()).hexdigest(),
                                           n, batch, *last[6::2]])))
    dest.mkdir(exist_ok=True, parents=True)
    with (dest/'batches.npz').open('xb') as f:
        np.savez_compressed(f, **archive)
    with (dest/'chains.csv').open('x') as f:
        f.write('\n'.join(records)+'\n')


def unpack(archive, name):
    d = 3+len(PAIR if RUNS[name][0]=='pair' else LABELS)
    i, j = np.triu_indices(d)
    u = archive[name]
    m = np.empty((len(u),d,d))
    m[:,i,j] = m[:,j,i] = u
    check(np.all(m[:,0,0]==1) and np.isfinite(m).all(), 'moments')
    check(np.linalg.eigvalsh(m).min() > -1e-10, 'nonpositive batch Gram')
    return m


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('jobs', nargs='*')
    args = parser.parse_args()
    calculate(args.source,args.dest,args.jobs or list(RUNS))
