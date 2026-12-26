"""Batch jackknife diagnostics. Training chains are never used in the held-out estimates."""
from pathlib import Path
import argparse
import numpy as np
from scipy.linalg import eigh
from run_paths import RUNS
from summarize import unpack, CHANNELS, check


def report(data, statistic, names, prefix=''):
    total = data.sum(0)
    n = len(data)
    check(n>=4, 'not enough batches')
    full = np.atleast_1d(statistic(total/n))
    by_del = np.array([np.atleast_1d(statistic((total-m)/(n-1))) for m in data])
    error = (n-1)*by_del.std(axis=0,ddof=1)/np.sqrt(n)
    check(len(names)==len(full), 'labels')
    print(prefix, *[f'{k}={v:.6f}({e:.6f})' for k,v,e in zip(names,full,error)])


def merge2(data):
    check(len(data)%2==0, 'odd batch count')
    return (data[::2]+data[1::2])/2


def pair_stats(m, r):
    _, count, mag, same, xx, yy, xy, lag = m[0]
    return [same, xy/np.sqrt(xx*yy), lag, count-r*(1+mag)]


def covariance(m):
    return m[3:,3:]-np.outer(m[0,3:],m[0,3:])


def blocks(m,a,b):
    d = len(CHANNELS)
    left = slice(a*d,(a+1)*d)
    right = slice(b*d,(b+1)*d)
    c = covariance(m)
    return c[left,left], c[left,right], c[right,right]


def normalized(m,a,b):
    u,w,v = blocks(m,a,b)
    return np.diag(w)/np.sqrt(np.outer(np.diag(u), np.diag(v)).diagonal())


def direction(m,a,b):
    """Leading sample canonical correlation; correlation evaluated on OTHER batches."""
    u,w,v = blocks(m,a,b)
    # Symmetric whitening avoids noncanonical scales.
    def whiten(k):
        values, vectors = np.linalg.eigh(k)
        check(values[0]>1e-10, 'ill-conditioned')
        return (vectors/np.sqrt(values))@vectors.T
    x, y = whiten(u), whiten(v)
    l, s, rt = np.linalg.svd(x@w@y)
    h, k = x@l[:,0], y@rt[0]
    if h[np.argmax(abs(h))]<0:
        h,k = -h,-k
    # Independent generalized eigenvalue check, no whitening.
    eigen = eigh(w@np.linalg.solve(v,w.T),u,eigvals_only=True)[-1]
    check(abs(s[0]**2-eigen)<1e-9, 'CCA')
    return s[0], h, k


def test(m,a,b,h,k):
    u,w,v = blocks(m,a,b)
    return (h@w@k)/np.sqrt((h@u@h)*(k@v@k))


def box_stats(m,r):
    _,count,mag = m[0,:3]
    return [mag, count-r*(1+mag), *m[0,3:6]]


def box(archive,key):
    print('\n'+key)
    chain = [unpack(archive,key+str(j)) for j in range(4)]
    train = np.concatenate(chain[:2]).mean(0)
    held = np.concatenate(chain[2:])
    all_chains = np.concatenate(chain)
    labels = ['mag','N-r(1+mag)','A.P2','A.P3','A.P4']
    for i, part in enumerate(chain):
        report(part,lambda m: box_stats(m,1),labels, f'chain{i}')
    report(all_chains,lambda m: box_stats(m,1),labels, 'all')
    for a,b,tag in [(0,1,'AY'),(2,1,'CY'),(0,2,'AC')]:
        print(tag)
        report(all_chains,lambda m: normalized(m,a,b),CHANNELS,'all fixed')
        score, h, k = direction(train,a,b)
        print('  train', f'{score:.6f}',
              'left', ','.join(f'{v:.5f}' for v in h),
              'right', ','.join(f'{v:.5f}' for v in k))
        report(held,lambda m: test(m,a,b,h,k), ['held'], '  batch1000')
        report(merge2(held),lambda m: test(m,a,b,h,k), ['held'], '  batch2000')
        for i, part in enumerate(chain[2:]):
            report(part,lambda m: test(m,a,b,h,k), ['held'], f'  chain{i+2}')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('archive', type=Path,nargs='?',default=Path(__file__).with_name('batches.npz'))
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as ar:
        print('mean(batch jackknife SE), 1000 sweeps per batch unless stated')
        for name in ['pair0','pair1','pair2','pair3']:
            d = unpack(ar,name)
            r = RUNS[name][2]
            report(d,lambda m: pair_stats(m,r),['same','grid','lag','N-r(1+mag)'],name)
        ref = unpack(ar,'control')
        report(ref,lambda m: box_stats(m,0),['mag','N-r(1+mag)','A.P2','A.P3','A.P4'], 'control')
        report(ref,lambda m: m[0,6:12],CHANNELS[3:],'control A')
        report(ref,lambda m: normalized(m,0,2),CHANNELS,'control AC')
        for key in ['flat','flux']:
            box(ar,key)


if __name__=='__main__':
    main()
