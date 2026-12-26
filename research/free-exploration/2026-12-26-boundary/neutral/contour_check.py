"""Two independent evaluations of finite-system, multi-time transforms.

A real two-site Hamiltonian with diagonal, commuting insertion operators is used.
On the real Euclidean axis integrate ordered heat products by Gaussian quadrature.
On vertical contours sum jumps over intermediate eigenstates without quadrature.
This checks signs, collision multiplicities, centering, thermal wrapping and phases.
"""
from itertools import product
import numpy as np


def inputs():
    rng=np.random.default_rng(48298)
    q,r=np.linalg.qr(rng.normal(size=(4,4)))
    q*=np.sign(np.diag(r))[None,:]
    ev=np.array([0.,1.,2.13,4.19])
    A=np.diag([1.,1.,-1.,-1.])
    B=np.diag([1.,-1.,1.,-1.])
    return ev,[q.T@x@q for x in (A,B)]


def ordered(config,u,T):
    return sorted(((s+b*u)%T if T else s+b*u,b) for s,b in config)


def real_axis(config,w,T,cuts,ev,mats):
    def mean(args):
        r=np.eye(len(ev))
        last=args[0][0]
        for t,b in args:
            r=(r*np.exp(-ev*(t-last)))@mats[b]
            last=t
        if not T:return r[0,0]
        return (np.diag(r)@np.exp(-ev*(T+args[0][0]-last)))/np.exp(-ev*T).sum()
    center=np.prod([mean(ordered([(s,b) for s,b in config if b==j],0,T)) for j in [0,1]])
    grid=[0]+cuts+[T] if T else [-56]+cuts+[56]
    x,g=np.polynomial.legendre.leggauss(20)
    result=0j
    for u,v in zip(grid,grid[1:]):
        mesh=np.linspace(u,v,1+max(1,int(np.ceil(v-u))))
        for l,r in zip(mesh,mesh[1:]):
            y=(l+r)/2+x*((r-l)/2)
            z=np.array([mean(ordered(config,float(t),T)) for t in y])
            result+=(r-l)/2*(g@(np.exp(1j*w*y)*(z-center)))
    return result


def vertical(config,w,T,cuts,ev,mats):
    sgn=np.sign(w)
    def step(u,side):
        items=[((s+b*u)%T if T else s+b*u,b) for s,b in config]
        # Crossing the time origin is harmless for a cyclic trace. Values here are dyadic.
        items.sort(key=lambda v:(v[0],side*v[1]))
        n=len(items)
        z=0j
        for vector in product(range(len(ev)),repeat=n if T else n-1):
            path=list(vector)+[vector[0]] if T else [0]+list(vector)+[0]
            amplitude=1.
            h=0.
            for i,(t,b) in enumerate(items):
                a,c=path[i],path[i+1]
                dt=(items[i+1][0]-t if i<n-1 else T+items[0][0]-t if T else 0)
                amplitude*=mats[b][a,c]*np.exp(-ev[c]*dt)
                if b:h+=ev[a]-ev[c]
            z+=amplitude/(abs(w)+1j*sgn*h)
        return z/(np.exp(-ev*T).sum() if T else 1)
    return sum(1j*sgn*np.exp(1j*w*u)*(step(u,1)-step(u,-1)) for u in cuts)


def main():
    ev,mats=inputs()
    cases=[([.25],[.75]),([.25,1.25],[.5,1.5]),([.125,.75,1.875],[.25,1.25])]
    errors=[]
    for a,b in cases:
        cfg=[(s,0) for s in a]+[(s,1) for s in b]
        for T in (0.,4.):
            cuts=sorted({(s-t)%T if T else s-t for s in a for t in b})
            for k in [-2,1,3]:
                w=(2*np.pi/T if T else .68)*k
                x=real_axis(cfg,w,T,cuts,ev,mats)
                y=vertical(cfg,w,T,cuts,ev,mats)
                errors.append(abs(x-y))
                if abs(x-y)>2e-12:raise ValueError((cfg,T,k,x,y))
                print(len(a),len(b),'T',T,'mode',k,'crossings',len(cuts),
                      'real and imag',format(x.real,'.9f'),format(x.imag,'.9f'))
    print('all',len(errors),'complex comparisons below 2e-12')


if __name__=='__main__':
    main()
