"""Batch matrices and diagnostics for a two-direction one-time variational test."""
import argparse
import gzip
import hashlib
from pathlib import Path
import numpy as np
from sample_run import JOBS,job
from shape import check

BATCH=500
NSTATIC=20
HERE=Path(__file__).resolve().parent
ROWS=np.array([0,0,1]);COLS=np.array([0,1,1])


def lags(n):
    return [0]+[1<<j for j in range(n.bit_length()-1)]


def form(data):
    # Per row: value and Laplacian of two functions, three symmetric entries
    # of gradient/half-Hessian Grams, past/future scores and lagged moments.
    value=data[:,0:4:2]
    lap=data[:,1:4:2]
    grad=data[:,4:10:2]
    hess=data[:,5:10:2]
    L=data[:,10:12]
    A=data[:,12:13]
    U=data[:,13:15]
    Hw=data[:,15:18]
    mixed=data[:,18:20]
    products=data[:,20:].reshape(len(data),-1,5)
    # E grad G.grad f = E (mixed action Hessian + conditional score covariance)
    # or after integrating Y by parts, -E G (Laplace f + (L+U).grad f).
    B=mixed[:,None,:]+products[:,0:1,:2]-products[:,:,:2]
    check2=(-(lap+L)*A)[:,None,:]-products[:,:,:2]
    d0=hess+grad+Hw+.5*((lap+L)[:,ROWS]*U[:,COLS]+(lap+L)[:,COLS]*U[:,ROWS])
    d=d0[:,None,:]+products[:,:,2:]
    return np.column_stack([value,value**2,grad,hess,A,U,L,
                            (check2-B)[:,0,:],value*A,value[:,0]*value[:,1],B.reshape(len(data),-1),d.reshape(len(data),-1)])


def compress(src,out,keys):
    archive={}
    index=['name,seed,outer,bytes,sha256,acceptance']
    for name in keys:
        path=src/(name+'.csv.gz')
        _,cmd=job(name)
        n=cmd[6]
        with gzip.open(path,'rt') as h:
            data=np.loadtxt(h,delimiter=',')
        check(data.shape==(n,1+20+5*len(lags(cmd[8]))) and np.all(np.isfinite(data)),'score table')
        check(np.array_equal(data[:,0],np.arange(1,n+1)),'row order')
        check(np.max(abs(6*data[:,1]+data[:,2]))<1.e-8,'Laplacian')
        table=form(data[:,1:])
        archive[name]=table.reshape(n//BATCH,BATCH,-1).mean(1)
        log=(src/(name+'.log')).read_text().splitlines()
        check(log[0].endswith('seed '+str(cmd[3])) and log[-1].startswith(f'outer {n} '),'log')
        index.append(','.join(map(str,(name,cmd[3],n,path.stat().st_size,
                                        hashlib.sha256(path.read_bytes()).hexdigest(),log[-1].split()[-1]))))
    out.mkdir(parents=True,exist_ok=True)
    with (out/'slice_batches.npz').open('xb') as h:
        np.savez_compressed(h,**archive)
    with (out/'slice_chains.csv').open('x') as h:
        h.write('\n'.join(index)+'\n')


def entries(a,i,alpha):
    n=(len(a)-NSTATIC)//5
    B=a[NSTATIC:NSTATIC+2*n].reshape(n,2)[i]
    dx=a[NSTATIC+2*n:].reshape(n,3)[i]
    D=dx-alpha*a[4:7]
    return B,D


def response(row):
    grad=row[4:7][[[0,1],[1,2]]]
    cov=row[17:19]-row[:2]*row[10]
    # Conditioning signs are central. Conjugation forces both means to zero.
    sym=row[17:19]
    K=cov@np.linalg.solve(grad,cov)
    return np.r_[cov,cov[0]**2/grad[0,0],K,sym@np.linalg.solve(grad,sym)]


def summary(row,i,alpha):
    B,D=entries(row,i,alpha)
    H=D[[[0,1],[1,2]]]
    low=np.linalg.eigvalsh(H)[0]
    if low<=0:
        return np.r_[B,D,low,np.nan,np.nan]
    return np.r_[B,D,low,abs(B[0])/(2*np.sqrt(alpha*D[0])),
                 np.sqrt(B@np.linalg.solve(H,B)/(4*alpha))]


def jackknife(arr,stat):
    n=len(arr)
    check(n>=4,'minimum batches')
    s=arr.sum(axis=0)
    v=stat(s/n)
    samples=[stat((s-x)/(n-1)) for x in arr]
    return v,np.std(samples,axis=0,ddof=1)*(n-1)/np.sqrt(n)


def show(v,e):
    return ' '.join('%.6f(%.6f)'%(x,y) for x,y in zip(v,e))


def analyze(out):
    with np.load(out/'slice_batches.npz',allow_pickle=False) as f:
        print('Values (delete-500 jackknife SE). Conditional lags and time grid introduce additional bias.')
        for name in f.files:
            pattern,r,m,h,n,outer,l,support=JOBS[name]
            z=f[name]
            print('\n',name,pattern,'r',r,'h',h,'half',m*h,'rows',n,'support',support)
            v,e=jackknife(z,lambda x:x[:17])
            print('f, y, f2, y2',show(v[:4],e[:4]))
            print('grad11 12 22, half-Hessian11 12 22',show(v[4:10],e[4:10]))
            print('scores A U1 U2 L1 L2',show(v[10:15],e[10:15]))
            print('integration by parts minus mixed formula',show(v[15:],e[15:]))
            print('cov A:f1 A:f2 K(single) K(span) K(by symmetry)',show(*jackknife(z,response)))
            print('alpha lag B1 B2 D11 D12 D22 eigen-min b(single) b(span)')
            for alpha in (1.5,1.):
                for i,j in enumerate(lags(l)):
                    if alpha!=1.5 and j<l//2:
                        continue
                    val,err=jackknife(z,lambda x:summary(x,i,alpha))
                    print(alpha,j,show(val,err))
            z2=(z[0::2]+z[1::2])/2
            val,err=jackknife(z2,lambda x:summary(x,-1,1.5))
            print('lag-max 1000 batches',show(val[-2:],err[-2:]))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--raw',type=Path)
    ap.add_argument('--out',type=Path,default=HERE)
    ap.add_argument('names',nargs='*')
    opt=ap.parse_args()
    if opt.raw:
        compress(opt.raw,opt.out,opt.names or list(JOBS))
    analyze(opt.out)
