"""Floating point search for rational test matrices. No bounds are read back."""
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import root

SCALE=10**9
REQUESTS=[(n,r) for r in ('1/4','2/5') for n in (2,3,4,5,6,7,8,10,12,16,24,32,48,64)]


def symmetric(logs, n):
    if n==1:
        return np.ones(1)
    a=np.exp(np.r_[logs,0.])
    return np.r_[a,a[n//2-1::-1]]


def saddle(n,r):
    """Equalize the diagonal overlaps and the sums of flow across cuts."""
    j=(n-1)//2
    def evaluate(x,arrays=False):
        w=symmetric(x[:j],n)
        w*=n/w.sum()
        d=symmetric(x[j:],n-1)
        z=np.exp(np.r_[0,np.cumsum(d)*(np.log(r)/d.sum())])
        ratio=z[None,:]/z[:,None]
        k=np.minimum(ratio,1/ratio)
        e,v=np.linalg.eigh(k*np.outer(w,w))
        b=(v*(1/np.sqrt(e)))@v.T*np.outer(w,w)
        flow=np.triu(-b*k,1)
        cuts=np.cumsum(flow.sum(axis=1)-flow.sum(axis=0))[:-1]
        diag=np.diag(b@k)/w
        if arrays:
            return w,z,np.diag(b),flow,cuts.mean(),np.mean(diag)
        return np.r_[np.diff(diag)[:j],np.diff(cuts)[:(n-2)//2]]
    start=np.zeros(n-2)
    if n>2:
        sol=root(evaluate,start,tol=1.e-10)
        start=sol.x
        if np.max(np.abs(evaluate(start)))>1.e-9:
            raise ValueError((n,r,sol.message))
    return evaluate(start,True)


def propose(n,r):
    w,z,a,flow,cut,c=saddle(n,float(Fraction(r)))
    def scale(x):
        return np.rint(x*SCALE).astype(np.int64)
    f=scale(flow)
    for i in range(n-1):
        f[i,i+1]=0
        f[i,i+1]=scale(cut)-f[:i+1,i+1:].sum()
    if f.min()<0:
        raise ValueError('flow sign')
    print(n,r,'c',round(c,10),'b',round(np.sqrt(1/c**2-1),10))
    return dict(r=r,z=scale(z).tolist(),w=scale(w).tolist(),a=scale(a).tolist(),
                flow=[row[i+1:].tolist() for i,row in enumerate(f[:-1])])


if __name__=='__main__':
    import sys
    data=dict(scale=SCALE,tests=[propose(*pair) for pair in REQUESTS])
    with Path(sys.argv[1]).open('x') as out:
        json.dump(data,out,separators=(',',':'))
        out.write('\n')
