"""Independent small-system checks for BLOCKS, WINDOWS, SHEET, WIRES.

Rational tests use the stdlib. With --numerical, also use numpy and mpmath
to test scalar sums and actual finite probability spaces by a second route.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import sys


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def literal_checks():
    check(sum(Q(7**j, factorial(j)) for j in range(16))>1001, 'exp 7')
    q = Q(1,1000)
    a = 1-Q(4,5)/(1+q)
    check(a==Q(201,1001), 'distortion')
    for w in ([1,1,1,1,1], [1,10,15,15,9]):
        n = sum(t*t for t in w)
        c = Q(sum(x*y for x,y in zip(w,w[1:])),n)
        p = sum(x*q**i for i,x in enumerate(w))**2/n
        rho = (a+p+2*q/(1-q))/c
        print('weights',w,'sum2',n,'c1',c,'conditional means term',p)
        print('upper bound',rho,'<=',Q((10**10*rho).__ceil__(),10**10))
        if w[0]==w[1]:
            check(rho > Q(1,4), 'constant weights not enough')
        else:
            check(c == Q(65,79) and n==632 and rho < Q('0.24845'), 'window bound')


def checks_ir():
    # Avoid shell grouping; diagonalize the periodic second difference.
    for L in (6,16,64,256,512):
        D = 2*np.eye(L)-np.roll(np.eye(L),1,0)-np.roll(np.eye(L),-1,0)
        s = np.linalg.eigvalsh(D)
        energy = np.add.outer(s,s).ravel()
        I = (energy[1:]**(-0.5)).sum()/(L*L)
        mu = 1-np.sqrt(1.5)*I
        print('periodic Laplacian',L, 'IR %.10f order %.10f' % (I,mu))
        check(I<19/28 and mu>1/6, 'IR')
        for j in range(1,L//2):
            v = [min(abs(a),abs(b))**2/j**2 for a,b in
                 [(s*j,i) for i in range(-j,j+1) for s in (-1,1)]
                 +[(i,s*j) for i in range(-j+1,j) for s in (-1,1)]]
            check(abs(sum(v)/len(v)-(1/3+1/(6*j*j)))<1e-11, 'shell average')


def antipodal():
    # Character basis on the class functions. Insertion of cos(theta)
    # shifts a character index in both directions with a factor 1/2.
    with mp.workdps(200):
        for S in (mp.mpf(1)/6, mp.mpf(1)/8, mp.mpf(1)/20):
            for a in (mp.mpf(1)/5,mp.mpf(2)/5):
                def free(t, opposite):
                    return [n*(-1 if opposite and n%2==0 else 1)*mp.exp(-t*(n*n-1)/4)
                            for n in range(1,501)]
                def times_cos(v):
                    return [(x+y)/2 for x,y in zip([0]+v[:-1],v[1:]+[0])]
                u, v = free(a*S,False), free((1-a)*S,True)
                D = mp.fdot(u,v)
                check(abs(D/mp.fdot(free(S,True),range(1,501))-1)<mp.mpf('1e-90'),
                      'heat composition')
                m1 = mp.fdot(times_cos(u),v)/D
                m2 = 1-mp.fdot(times_cos(u),times_cos(v))/D
                print('antipodal spectral S, alpha, <Re>, <Im^2>',
                      *[mp.nstr(k,13) for k in (S,a,m1,m2)])
                check(m1>(.78 if a<.3 else .28) and (a<.3 or m2>7/8),'antipodal margins')


def conditional_projection(x,p,keys):
    # Conjugate by sqrt(probability) for ordinary Euclidean orthogonality.
    groups = {}
    for i, row in enumerate(x[:,keys]):
        groups.setdefault(tuple(row),[]).append(i)
    et = np.zeros((len(x),len(x)))
    for ids in groups.values():
        u = np.sqrt(p[ids]/sum(p[ids]))
        et[np.ix_(ids,ids)] = np.outer(u,u)
    return et


def hgr(x,p,left,right):
    i = np.unique(x[:,left],axis=0,return_inverse=True)[1].ravel()
    j = np.unique(x[:,right],axis=0,return_inverse=True)[1].ravel()
    joint = np.zeros((max(i)+1,max(j)+1))
    np.add.at(joint,(i,j),p)
    u = joint.sum(1)
    v = joint.sum(0)
    k = (joint-np.outer(u,v))/np.sqrt(np.outer(u,v))
    return np.linalg.svd(k,compute_uv=False)[0]


def chain_test(n, field, coupling):
    x = np.array(list(product((-1,1),repeat=n)))
    p = np.exp(x@field+(x[:,1:]*x[:,:-1])@coupling)
    p /= p.sum()
    even = np.arange(1,n,2)
    Qe = conditional_projection(x,p,even)
    eye = np.eye(len(x))
    D = np.zeros_like(eye)
    for j in even:
        E = conditional_projection(x,p,[i for i in range(n) if abs(i-j)>1])
        check(np.max(abs(E@Qe-Qe@E))<1e-12,'reducing subspace')
        D += eye-E
    rho = 0.
    for j in even[:-1]:
        mask = [i for i in even if i not in (j,j+2)]
        for val in product((-1,1),repeat=len(mask)):
            b = (x[:,mask]==val).all(1)
            rho = max(rho,hgr(x[b],p[b]/p[b].sum(),[j],[j+2]))
    gap = np.linalg.eigvalsh(D)[1]
    check(gap>=1-2*rho-1e-10, 'patch gap')
    check(np.linalg.eigvalsh(D-(eye-Qe)).min()>-1e-10,'odd subspace')
    print('chain',n,'conditional max %.10f bound %.10f gap %.10f' % (rho,1-2*rho,gap))
    if n==5:
        a,b,c = (hgr(x,p,[i],[j]) for i,j in [(1,2),(3,2),(1,3)])
        check(abs(a*b-c)<1e-12, 'binary separator')
        print('separator %.10f * %.10f = %.10f' % (a,b,c))


def martingale_test():
    # Two observed binary paths, no latent sites. Deliberately asymmetric in time.
    # Compute every conditional expectation by enumeration, independently of (1).
    n = 5
    x = np.array(list(product((-1,1),repeat=2*n)))
    p = np.exp((x[:,::2]*x[:,1::2])@np.linspace(0.15,0.9,n)
               +(x[:,2:]*x[:,:-2])@np.linspace(-0.8,1.1,2*n-2)+0.3*x[:,0])
    p /= p.sum()
    A,C = [list(range(j,2*n,2)) for j in (0,1)]
    full_rho = hgr(x,p,A,C)
    q = np.tanh(1.1)
    u = np.sqrt(p)
    f = np.sin(x[:,A]@np.linspace(-.3,1.1,n))
    g = np.cos(x[:,C]@np.linspace(-1.,1.5,n))
    def centered(y):
        y = (y-p@y)*u
        return y/np.linalg.norm(y)
    f,g = centered(f),centered(g)
    def diff(z,mask):
        past = np.zeros(len(x))
        rows = []
        for j in range(n):
            now = conditional_projection(x,p,mask[:j+1])@z
            rows.append(now-past)
            past = now
        return np.array(rows)
    d,e = diff(f,A),diff(g,C)
    w = [1,10,15,15,9]
    n2 = sum(a*a for a in w)
    pred = sum(w[j]*q**j for j in range(len(w)))**2/n2
    past_cost = np.zeros(2)
    sums = np.zeros(3)
    for i in range(-len(w),n-1):
        k = [w[j-i-1] if 1<=j-i<=len(w) else 0 for j in range(n)]
        a,b = k@d, k@e
        sums += [a@a,b@b,a@b]
        if i>=0:
            P = conditional_projection(x,p,list(range(2*i+2)))
            for j in range(i+1,n):
                for y in (d,e):
                    check(np.linalg.norm(P@y[j])<=np.linalg.norm(y[j])*q**(j-i-1)+1e-11,'prediction')
            past_cost += [a@(P@a),b@(P@b)]
    cb = np.array([sum(a*b for a,b in zip(w,w[j:]))/n2 for j in range(n)])
    terms = np.zeros(n)
    for i,j in product(range(n), repeat=2):
        terms[abs(i-j)] += d[i]@e[j]
    check(np.max(abs(sums/n2-[1,1,cb@terms]))<1e-11,'taper identity')
    check(np.max(past_cost/n2)<pred+1e-11,'history penalty')
    check(abs(terms[1::2].sum())<=full_rho+1e-11,'parity contraction')
    print('filtrations rho %.10f alternating odd sum %.10f taper %.10f'
          % (full_rho,terms[1::2].sum(),cb@terms))


if __name__=='__main__':
    literal_checks()
    if '--numerical' in sys.argv:
        import numpy as np
        import mpmath as mp
        checks_ir()
        antipodal()
        chain_test(5,np.array([0.,1.,0.,1.,0.]),np.array([.9,.5,.5,.9]))
        chain_test(7,np.linspace(-.5,.5,7),np.linspace(-1.,.8,6))
        chain_test(7,np.zeros(7),1.8*np.ones(6))
        martingale_test()
