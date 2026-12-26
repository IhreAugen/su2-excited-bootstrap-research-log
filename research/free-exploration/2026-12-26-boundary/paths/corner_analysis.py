"""Analyze corner probes by independent chain and time geometry.

Batch statistics include per-corner means and all same-corner products of
one probe on two planes. Keep the imaginary triplet in its rotationally
invariant contraction. Do not pool observations at different sweeps as iid.
"""
from pathlib import Path
from itertools import product
import argparse
import gzip
import hashlib
import numpy as np
from run_corners import SPECS
from shape import check

WORDS = ('equal','kernel','y','z')
B = 1000


def reduce_one(src, name):
    spec, mode = SPECS[name]
    n = spec[-2]
    keys = ['sweep','NoverTP']+[f'{a}_{b}_{word}_{c}'
            for a,b,word,c in product(range(3),range(4),WORDS,'wxyz')]
    path = src/(name+'.csv.gz')
    batches = []
    with gzip.open(path,'rt') as f:
        check(f.readline().strip().split(',')==keys, 'header')
        for start in range(0,n,B):
            y = np.loadtxt(f,max_rows=B,delimiter=',')
            check(np.array_equal(y[:,0],np.arange(1+start,1+start+B)),'sweeps')
            check(np.all(np.isfinite(y)) and np.min(y[:,1])>=0,'finite')
            if not spec[2]:
                check(np.max(y[:,1])==0,'free insertion rate')
            z = y[:,2:].reshape(B,3,4,4,4)
            check(np.max(np.sum(z*z,axis=4))<=1.000001,'unit quaternion bound')
            mean = z.mean(axis=0)
            # a = plane, c = corner, p = probe, j = quaternion coordinate.
            products = np.einsum('iacpj,ibcpj->abcpj',z,z)/B
            col = np.r_[y[:,1].mean(),mean.ravel(),products.ravel()]
            batches.append(col)
        check(f.readline()=='','extra data')
    log = (src/(name+'.log')).read_text().splitlines()
    last = log[-1].split()
    check(int(last[1])==n+spec[-3] and 'seed '+str(spec[1]) in log[0], 'log')
    index = [name,spec[0],mode,spec[1],spec[2],spec[3],spec[4],n,path.stat().st_size,
             hashlib.sha256(path.read_bytes()).hexdigest(),*last[6::2]]
    return np.array(batches),','.join(map(str,index))


def reduce_all(src,dest,names):
    data = {}
    rows = ['name,box,ends,seed,r,grid,spacing,sweeps,bytes,sha256,birth,death,refresh,rotation']
    for name in names:
        arr,s = reduce_one(src,name)
        rows.append(s)
        data[name]=arr
    dest.mkdir(exist_ok=True,parents=True)
    with (dest/'corner_batches.npz').open('xb') as f:
        np.savez_compressed(f,**data)
    with (dest/'corner_chains.csv').open('x') as f:
        f.write('\n'.join(rows)+'\n')


def statistics(row):
    means = row[1:193].reshape(3,4,4,4)
    raw = row[193:].reshape(3,3,4,4,4)
    # Center separately at each corner/plane/component, then pool both
    # endpoints (A-Y and C-Y) using their empirical second moments.
    c = raw-means[:,None]*means[None,:]
    pieces = []
    for k in range(4):
        for sl in (slice(0,1),slice(1,4)):
            M = c[:,:,:,k,sl].sum(axis=(2,3))
            check(np.linalg.eigvalsh(M)[0]>1e-12,'covariance signs')
            ay = (M[0,1]+M[2,1])/np.sqrt(2*(M[0,0]+M[2,2])*M[1,1])
            ac = M[0,2]/np.sqrt(M[0,0]*M[2,2])
            var = M[1,1]/(4*(sl.stop-sl.start))
            pieces += [ay,ac,var]
    return np.r_[row[0],means[:,:,2:,0].mean(),np.array(pieces)]


def estimate(d):
    n = len(d)
    total = d.sum(0)
    val = statistics(total/n)
    se = (n-1)*np.std([statistics((total-r)/(n-1)) for r in d],axis=0,ddof=1)/np.sqrt(n)
    return val,se


def analytic_free(mode, grid, step):
    # E of a fixed-start, one-edge weighted mean of Re q, and its variances.
    t = step*np.arange(grid)
    e = np.exp(-0.75*t)
    w = e*(1-e**2)
    w /= w.sum()
    m = np.minimum.outer(t,t)
    z = np.exp(-0.75*abs(t[:,None]-t))
    if mode==1:
        return np.array([0.,w@z@w/4,w@z@w/4])
    u = (1+3*np.exp(-2*m))/4-np.exp(-1.5*m)
    v = (1-np.exp(-2*m))/4
    return np.array([w@e,w@(z*u)@w,w@(z*v)@w])


def analyze(archive):
    with np.load(archive,allow_pickle=False) as ar:
        groups = list(dict.fromkeys(k.split('_')[0] for k in ar.files))
        print('batch jackknife SE, 1000 sweeps. Adjacent pools A-Y and C-Y, separated pairs A-C.')
        for g in groups:
            names = [k for k in ar.files if k.startswith(g+'_')]
            spec,mode = SPECS[names[0]]
            d = np.concatenate([ar[k] for k in names])
            check(len(d)%2==0,'paired batches')
            v,s = estimate(d)
            _,s2 = estimate((d[::2]+d[1::2])/2)
            print('\n'+g,'r',spec[2],spec[0],'ends',mode,'T',spec[3]*spec[4],len(d)*B,'sweeps')
            print('  N/(TP) %.6f(%.6f)  end-word Re %.6f(%.6f)'%(v[0],s[0],v[1],s[1]))
            for j,(word,comp) in enumerate(product(WORDS,('Re','Im'))):
                i = 2+3*j
                print('  %-6s %s adjacent %.6f(%.6f) separated %.6f(%.6f) SE2000 %.6f %.6f var %.7f(%.7f)'
                      %(word,comp,v[i],s[i],v[i+1],s[i+1],s2[i],s2[i+1],v[i+2],s[i+2]))
            if spec[2]==0:
                ref = analytic_free(mode,spec[3],spec[4])
                print('  free analytic end-word Re mean, Re variance, Im variance',*[f'{u:.7f}' for u in ref])
            for name in names:
                x = statistics(ar[name].mean(0))
                print('  '+name+' kernel Im adjacent %.6f separated %.6f'%(x[11],x[12]))


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('jobs',nargs='*')
    a = ap.parse_args()
    if a.raw:
        reduce_all(a.raw,a.out,a.jobs or list(SPECS))
    analyze(a.out/'corner_batches.npz')
