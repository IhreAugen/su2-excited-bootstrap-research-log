"""Full auxiliary matrix contractions and raw-vs-block checks for the path experiment."""
from pathlib import Path
from itertools import product
import gzip
import hashlib
import csv
import numpy as np
from moments import check
from run_probe import CASES,HERE


def group():
    # A finite group with exactly two invariants on four fundamental factors.
    units=np.r_[np.eye(4),-np.eye(4),np.array(list(product([-.5,.5],repeat=4)))]
    q=np.array([[[a-1j*d,-c-1j*b],[c-1j*b,a+1j*d]] for a,b,c,d in units])
    pairs=q[:,None]@q[None,:]
    table=np.argmin(np.abs(pairs[:,:,None]-q[None,None,:]).sum(axis=(-2,-1)),axis=2)
    check(np.array_equal(q[table],pairs),'closed subgroup')
    e=np.array([0.,1.,-1.,0.])/np.sqrt(2.)
    p=np.kron(e,e)
    r=-p.reshape(2,2,2,2).transpose(0,2,3,1).ravel()
    if p@r<0:r=-r
    check(abs(r@p-.5)<1.e-14,'pair basis')
    def four(a,b,c,d):return np.kron(np.kron(a,b),np.kron(c,d))
    Haar=np.mean([four(z,z,z,z) for z in q],axis=0)
    check(np.linalg.matrix_rank(Haar,tol=1.e-12)==2,'no extra invariants')
    check(np.allclose(Haar@r,r) and np.allclose(Haar@p,p),'singlets')
    a,b,c=np.indices((24,24,24)).reshape(3,-1)
    d=table[table[a,b],c]
    def close(x):return units[x,0]
    # Use reversal-symmetric paths with arbitrary central weights, not the
    # numerical SU(2) heat formula that is under test in the separate free run.
    y=units[:,0]
    h=(4+3*y+2*y*y)**2
    k=2+y
    l=3-y+y*y
    weights=h[a]*k[b]*h[c]*l[d]
    weights/=weights.sum()
    # Build the tensor using an ordinary fourfold Kronecker product, fixing
    # U_0=1 and restoring it by a left Haar projector.
    z=np.einsum('n,nab,nij,nkl->aikbjl',weights,q[a],q[table[a,b]],q[d],optimize=True)
    M=Haar@np.kron(np.eye(2),z.reshape(8,8))
    E=lambda x:np.sum(weights*x)
    A=E(close(a)*close(c))
    B=E(close(b)*close(d))
    u=.5*E(close(table[a,c]))
    expected=np.array([[A,(2*u-A)/np.sqrt(3)],[(2*u-A)/np.sqrt(3),(4*B-4*u+A)/3]])
    R=np.array([p,(2*r-p)/np.sqrt(3)])
    err=np.max(abs(M-R.T@expected@R))
    check(err<2.e-13,'coupled pair representation')
    for n in range(1,8):
        diff=abs(p@np.linalg.matrix_power(M,n)@p-np.linalg.matrix_power(expected,n)[0,0])
        check(diff<2.e-13,'word iteration')
    print('24-element subgroup. Full four-spin tensor rank',np.linalg.matrix_rank(M),
          'reconstruction and length 1..7 passed')


def raw(path,compiled):
    from analyze import compute
    with (compiled/'probe_chains.csv').open() as src:entries=list(csv.DictReader(src))
    with np.load(compiled/'probe_batches.npz',allow_pickle=False) as store:
        for entry in entries:
            name=entry['case']
            file=path/(name+'.csv.gz')
            check(hashlib.sha256(file.read_bytes()).hexdigest()==entry['sha256'],'checksum')
            L,seed,r,n,h,burn,rows,warm=CASES[name]
            N=3*L**3
            with gzip.open(file,'rt') as f:
                y=np.loadtxt(f,delimiter=',')
            values=compute(store[name].mean(axis=0),L,r)
            mean=y[:,1].mean()
            vv=N*((y[:,2:11]-mean*y[:,1,None]).mean(axis=0))
            err=[np.max(abs(vv-values['VV']))]
            for k,step in enumerate([1,2,3,4,6,8]):
                j=11+k*85
                for i in range(4):
                    p=j+19*i
                    a=y[:,p]
                    A=a.mean()
                    mixed=N*(y[:,p+1:p+10]-a[:,None]*mean).mean(axis=0)
                    auto=N*(y[:,p+10:p+19]-a[:,None]*A).mean(axis=0)
                    err.extend([np.max(abs(mixed-values['mix'][k,i])),
                                np.max(abs(auto-values['auto'][k,i]))])
                    if i<3:
                        m=step*h
                        g=(.75*i+.75)*3-(i+1)
                        coeff=(g+[0,2/3,144/97][i]+1.5)/3
                        eta=(i+1)+2*sum((i+1-d)*.2**d for d in range(1,i+1))
                        est=2*np.exp(coeff*m)/(m*m*eta)*mixed[0]
                        err.append(abs(est-values['mid0'][k,i]))
                local=(y[:,j+76:j+85]-a[:,None]*A).mean(axis=0)
                err.append(np.max(abs(local-values['local'][k])))
            check(max(err)<1.e-8,'raw versus block')
            print(name,'raw column and midpoint differences %.3g'%max(err))


if __name__=='__main__':
    import sys
    group()
    if len(sys.argv)>1:raw(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE)
