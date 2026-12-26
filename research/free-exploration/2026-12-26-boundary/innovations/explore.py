"""Numerical recurrence check in nested Gegenbauer harmonics."""
import numpy as np
from functools import lru_cache


def indices(k,N):
    return [(n,l) for n in range(k,N+1) for l in range(k,n+1)]


@lru_cache(None)
def mult(k,N):
    ids=indices(k,N)
    pos={p:i for i,p in enumerate(ids)}
    d=len(ids)
    X,Y=np.zeros((2,d,d))
    for i,(n,l) in enumerate(ids):
        if n<N:
            X[i,pos[n+1,l]]=(n-l+1)/(2*(n+1))
            Y[i,pos[n+1,l+1]]=(l-k+1)/(2*l+1)*(l+1)/(n+1)
            if l>k:
                Y[i,pos[n+1,l-1]]=-(l+k)/(2*l+1)*(n-l+1)*(n-l+2)/(4*l*(n+1))
        if n>l:
            X[i,pos[n-1,l]]=(n+l+1)/(2*(n+1))
        if n>=l+2:
            Y[i,pos[n-1,l+1]]=-(l-k+1)/(2*l+1)*(l+1)/(n+1)
        if l>k:
            Y[i,pos[n-1,l-1]]=(l+k)/(2*l+1)*(n+l)*(n+l+1)/(4*l*(n+1))
    for a in [X,Y]:
        a[:]=np.sign(a)*np.sqrt(a*a.T)
    return X,Y


def lap(p):
    q={}
    for (a,b),v in p.items():
        for i,j,x in [(a-2,b,a*(a-1)),(a,b-2,b*(b-1)),(a,b,-(a+b)*(a+b+2))]:
            if x*v:
                q[i,j]=q.get((i,j),0)+x*v
    return q


def weights(a,b,beta=1,tail=.141,loss=0):
    ws=[]
    for poly,err in [([.986/2,.329/2,.036/2],[-.986/2,-.329/2,-.036/2]),
                     ([-.286-loss,.35,.075],[-.345,.205,-.075])]:
        p={}
        for i,c in enumerate(poly):
            p[i,0]=p.get((i,0),0)+c+tail*err[i]
            p[i+1,0]=c*a*beta
            p[i,1]=c*b*beta
        ws.append(p)
    return ws


@lru_cache(None)
def blocks(k,N):
    X,Y=mult(k,N+6)
    ids=indices(k,N+3)
    d=len(ids)
    I=np.eye(len(X))
    mats={(a,0):t[:d,:d] for a,t in enumerate((I,X,X@X,X@X@X))}
    mats.update({(a,1):t[:d,:d] for a,t in enumerate((Y,X@Y,X@X@Y))})
    lam=np.array([n*(n+2) for n,l in ids])
    z=lam[:,None]+lam[None,:]
    return mats,lam,z


def calc(a,b,k=0,N=6,H=4,smin=.06,vmin=-1.05,**pars):
    (w,v)=weights(a,b,**pars)
    mat,L,z=blocks(k,N)
    def M(p):
        return sum(q*mat[i] for i,q in p.items())
    h=((z-4)*z*M(w)+(2*z-4)*M(lap(w))+M(lap(lap(w))))*.25
    Q=h+.5*(z*M(v)+M(lap(v)))
    idx=L>0
    L=L[idx]
    Q=Q[idx,:][:,idx]/np.sqrt(np.outer(L,L))
    l=np.sum(L<H*(H+2))
    d=np.sum(L<=N*(N+2))
    B=np.linalg.solve(Q[l:d,l:d],Q[l:d,:l])
    Z=Q[:l,:l]-Q[:l,l:d]@B
    R=Q[d:,:l]-Q[d:,l:d]@B
    check=Z-R.T@(R/(smin*(L[d:,None]-2)+vmin))
    return [np.linalg.eigvalsh(A)[0] for A in (Q,Z,check)]


if __name__=='__main__':
    from radial import VERTICES
    for N in (4,5,6,7):
        low=min((float(calc(float(a),float(b),k=k,N=N)[-1]),k,a,b)
                for k in range(4) for a,b in VERTICES)
        print('Ritz degree',N,'min low generalized eigenvalue %.10f'%low[0],
              'mode',low[1],'vertex',low[2],low[3])
