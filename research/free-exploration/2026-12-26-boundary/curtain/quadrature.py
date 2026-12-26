"""Independent finite diagnostic, not used to set the rigorous margins.

Integrate the minimum itself on the v axis. For a free side integrate
over the child's starting time by length of the intersection, directly
from K0 and the correction K2-K0. Also check the envelope used by the proof. No imports from the proofs.
"""
import math
from itertools import product
import numpy as np


def kernels(u,v,mode):
    x=u+v
    z=np.minimum(u,v)
    outside=.03/3/(1-.001)
    value=outside
    terms=[(.25,1.498),(.75,-.502),(-1,-.002)]
    if mode=='coarse':
        terms.append((.03/3,1.498))
    elif mode=='exact':
        terms.extend([(.03,-.002),(-.02,-.502)])
    else:
        value+=.03/3*(x+u*v)
    for coef,r in terms:
        value=value+coef*(np.abs(u-v)*np.exp(r*z)+2*np.expm1(r*z)/r)
    return np.exp(-.749*x)*value


def sample(denom):
    u=np.arange(0,32*8+1)[:,None]/8
    v=(np.arange(64*denom)[None,:]+.5)/denom
    F=lambda t:.04+np.exp(-.365*t)+.0145*t**3*np.exp(-.51*t)
    F0=lambda t:.09+np.exp(-.21*t)
    O=lambda t:.065+np.exp(-.55*t)
    h={mode:kernels(u,v,mode) for mode in ("coarse","envelope","exact")}
    coef=3*1.3/4
    for old in (True,False):
        name='two' if old else 'four'
        child=O(v)*F0(v)**2 if old else (.04+np.exp(-.18*v))**3
        margins={}
        for mode,M in h.items():
            lhs=.005+np.exp(-.75*u)+coef*np.sum(M*child,axis=1)[:,None]/denom
            margins[mode]=((O(u) if old else F(u))-lhs)[:,0]
        mu=margins['envelope']
        if np.any(mu>margins['exact']+1.e-10):
            raise ArithmeticError('correction envelope')
        print(name,'ordinary minima coarse, envelope, exact kernel',
              *('%.6f'%v.min() for v in margins.values()))
        density=(O(v)**2*F0(v) if old else F(v)**3)*np.exp(.001*(u+v))/denom
        if old:
            A=u*v*(3/8)
            B=[np.exp(-.545*u-t*v)*(u+v+2/.848)+(u+v)*np.exp(-a*u-b*v)
               for t,a,b in ((.68,.545,.435),(.61,.545,.315),(.545,.37,.37))]
        else:
            A=(3/8)*u*v*(1-.5*np.exp(-2*v))
            B=[(u+v+.59)*np.exp(-a*u-b*v)
               for a,b in ((.545,.555),(.545,.455),(.46,.46))]
        beta=.099
        cost=beta**2/(2-12*beta)
        h0=1/(2-3*(2*beta+cost))
        gain=[beta/(2-2*d*beta-(d-1)*cost) for d in range(1,5)]
        tail=np.zeros(len(u))
        for k in range(16,0,-1):
            price=[3*tail]
            for d in range(1,4):
                w=h0*gain[3]**(k-1)*gain[d-1]
                t=np.minimum(B[d-1],w*A)
                price.append((d-1)*tail+1.01**k*(4-d)*1.3/4*np.sum(density*t,axis=1))
            tail=np.maximum.reduce(price)
        rhs=(F0(u) if old else F(u))[:,0]
        margin=rhs-np.exp(-(.37 if old else .46)*u[:,0])-3*tail
        print(name,'bridge minimum %.6f at %.3f'%(margin.min(),u[margin.argmin(),0]))
        if min(mu.min(),margin.min())<=0:
            raise ArithmeticError('quadrature sign change')


def local():
    # Enumerate every subset of the 7 edges on a two-by-three open grid.
    edges=[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)]
    b=.099
    count=0
    for keep in product((0,1),repeat=7):
        A=np.zeros((6,6))
        for (i,j),k in zip(edges,keep):
            A[i,j]=A[j,i]=k
        d=A.sum(axis=1)
        M=2*np.eye(6)-b*(2*np.diag(d)+A)
        true=np.linalg.inv(M)
        for root in range(6):
            values=np.zeros(6)
            def expand(path,w):
                here=path[-1]
                remaining=[a for a in range(6) if a not in path[:-1]]
                j=remaining.index(here)
                diag=np.linalg.inv(M[np.ix_(remaining,remaining)])[j,j]
                values[here]+=w*diag
                c=d[here]-int(len(path)>1)
                bound=1/(2-2*b*d[here]-b*b*c/(2-12*b))
                if diag>bound+1e-12:
                    raise ArithmeticError('deleted inverse')
                for x in remaining:
                    if A[here,x]:
                        expand(path+[x],w*b*diag)
            expand([root],1.)
            if np.max(abs(values-true[root]))>2e-12:
                raise ArithmeticError('path expansion')
            count+=1
    print('direct inversions and path sums, rooted graphs',count)
    for f in range(1,4):
        def effort(i,j):
            def law(l):
                return ((l-1,l/(2*l+2)),(l+1,(l+2)/(2*l+2)))
            e=lambda x:x*(x+2)/4
            t=.5 if f==1 else 2/3
            m=(0,1.02,.92,.84)[f]
            return math.fsum(0.25*a*b/(1.2-m+t*(e(x)+e(y)-.08*(f+1)))
                             for x,a in law(i) for y,b in law(j))
        z=max(effort(i,j) for i,j in product(range(21),repeat=2))
        if z>=(0,.34,.28,.26)[f]:
            raise ArithmeticError('Schur check')
        print('root degrees through 20, f',f,'maximum %.9f'%z)


if __name__=='__main__':
    local()
    for n in (10,25):
        print('v in [0,64], midpoint step 1/'+str(n),'u grid 1/8, path lengths 1..16')
        sample(n)
