"""Free references, two estimators recomputed without roll/batch calculations."""
from pathlib import Path
from itertools import product
from math import exp,cos,pi,fsum
from torus_run import geometry,JOBS,HERE,check


def rho(t,T,K):
    c=lambda j:j*(j+2)/4
    num=fsum((j+1)*(j+2)/2*(exp(-c(j)*t-c(j+1)*(T-t))
                               +exp(-c(j+1)*t-c(j)*(T-t))) for j in range(K))
    return num/fsum((j+1)**2*exp(-c(j)*T) for j in range(K))


def free(T,h,K):
    n=round(T/h)
    return h*fsum(rho(i*h,T,K)**4/4 for i in range(n))


def analytic():
    for L in (4,5,6,7,8):
        # Rebuild rows by inspecting axes and endpoints of signed link indices.
        rows=geometry(L).decode().splitlines()
        xyz=list(product(range(L),repeat=3))
        for p,r in enumerate(rows[1:]):
            sign,n,*word=map(int,r.split())
            check(n==4 and sign==1,'size')
            signed=[]
            for e in word:
                k,a=divmod(abs(e)-1,3)
                x=xyz[k]
                y=tuple((v+(b==a))%L for b,v in enumerate(x))
                signed.append((x,y) if e>0 else (y,x))
            k,s=divmod(p//(L*L),L)
            check({x[k] for pair in signed for x in pair}=={s},'normal')
            check(all(a[1]==b[0] for a,b in zip(signed,signed[1:]+signed[:1])),'contour')
        print('closed planes',L,len(rows)-1)
    for T,h in [(12,.5),(12,.25),(24,.5)]:
        a=free(T,h,16)
        check(abs(free(T,h,9)-a)<1.e-14,'mode stability')
        print('free T',T,'h',h,'sampled grid %.12f'%a)
    # Quadrature diagnostic only, not used by the estimator.
    for n in [512,1024,2048]:
        t=12/n
        print('free integral T 12 Simpson',n,'%.12f'%((4*free(12,t,16)-free(12,2*t,16))/3))


def raw_audit(directory,compiled):
    import gzip
    import numpy as np
    from torus_analysis import compute
    # Independent aggregator based on spatial Fourier transforms of raw time averages.
    with np.load(compiled/'torus_batches.npz') as store:
        for name in store.files:
            with gzip.open(directory/(name+'.csv.gz'),'rt') as src:
                x=np.loadtxt(src,delimiter=',')
            L,r,T,h,b,n=JOBS[name]
            w=x[:,2:2+3*L].reshape(-1,L)
            N=x[:,2+3*L:2+6*L].reshape(-1,L)
            c=N.mean()
            def lag(a,b):
                y=np.fft.fft(a-a.mean())
                z=np.fft.fft(b-b.mean())
                return L*np.fft.ifft((y*z.conj()).real.mean(axis=0)).real[:1+L//2]
            d=1+L//2
            S=compute(store[name].mean(0),JOBS[name])
            val=T*lag(w,w)
            ia=9 if r else 3
            errs=[np.max(abs(val-S[ia+d:ia+2*d]))]
            if r:
                event=lag(N,N)/(r*r*T)
                event[0]-=c/(r*r*T)
                mixed=lag(N,w)/r
                errs.extend([np.max(abs(S[ia+2*d:ia+3*d]-mixed)),
                             np.max(abs(S[ia+3*d:ia+4*d]-event))])
                y=w.reshape(n,-1).mean(1)
                z=N.reshape(n,-1).mean(1)
                mat=np.cov(np.array([y,z]),bias=True)*3*L**3
                rhs=[mat[0,0]*T,mat[0,1]/r,(mat[1,1]-c)/(T*r*r)]
                errs.append(np.max(abs(S[4:7]-rhs)))
                # Direct averages at one normal (including local centering correction).
                a=w.mean(1)
                b=N.mean(1)
                mat0=np.cov(np.array([a,b]),bias=True)*L**3
                diag=np.array([mat0[0,0]*T,mat0[0,1]/r,(mat0[1,1]-c)/(T*r*r)])
                errs.append(np.max(abs(S[-9:-6]-diag)))
                P=a.reshape(n,3)
                Q=b.reshape(n,3)
                def off(A,B):
                    return L**3*(np.mean(A[:,:,None]*B[:,None,:]*(1-np.eye(3)))*1.5-A.mean()*B.mean())
                cross=np.array([off(P,P)*T,off(P,Q)/r,off(Q,Q)/(T*r*r)])
                errs.append(np.max(abs(S[-6:-3]-cross)))
                errs.append(np.max(abs(S[-3:]-(diag-cross))))
            check(max(errs)<1.e-9,'Fourier covariance')
            print(name,'Fourier/pair maximum error %.3g'%max(errs))


if __name__=='__main__':
    import sys
    analytic()
    if len(sys.argv)>1:
        raw_audit(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE)
