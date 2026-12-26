"""Nyström, quaternion quadrature and sign checks for INTERFACE.
Floating diagnostics; the operator upper certificate is corner.py.
"""
from itertools import product
import numpy as np
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss


def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def nystrom():
    # Direct even full-line integral, with the cusp on the diagonal.
    for n in (64,128,256,512):
        z,w = leggauss(n)
        x = 15*(z+1)
        s = np.sqrt(15*w*np.exp(-x))
        def kernel(y):
            return (1+abs(y))*np.exp(-abs(y))
        gram = (kernel(x[:,None]-x)+kernel(x[:,None]+x))*np.outer(s,s)
        a = eigh(gram,subset_by_index=[n-1,n-1],eigvals_only=True)[0]/9
        print('quadrature',n, 'corner %.12f'%a)
    check(0.14877<a<0.14879, 'quadrature broad range')


def direct_time():
    # Grid the two uncollapsed time coordinates. Apply the product covariance
    # by multiplication on both axes. Rayleigh ratios from the same-time
    # words approach 34/243. The diagonal in (t,s) has zero Lebesgue measure.
    for h,T in [(.5,16),(.25,16),(.25,32),(.125,32),(.125,64)]:
        t = np.arange(0,T,h)
        R = np.exp(-.75*np.abs(t-t[:,None]))
        same = .25*(R@R)*h
        denom = .25*np.sum(R**2)*h*h
        s = .25*np.sum(R*same**2)*h*h/denom
        root = R**.5
        op = lambda f: (h*h/16)*root*(R@(f*root)@R)
        f = root.copy()
        for _ in range(80):
            z = op(f)
            f = z/np.linalg.norm(z)
        top = np.sum(f*op(f))
        print('time quadrature h',h,'T',T,'equal %.9f optimum trial %.9f'%(s,top))
        check(s<=top+1e-8,'variational comparison')


def qmul(a,b):
    x,y,z,t = a
    return np.array([[x,-y,-z,-t],[y,x,-t,z],[z,t,x,-y],[t,-z,y,x]])@b


def bar(a):
    return a*np.array([1,-1,-1,-1])


def half(a,b,c,d):
    return qmul(qmul(a,b),bar(c))@d


def contraction():
    # The eight signed quaternion units integrate monomials of degree <=2.
    # Two-time moments at the required degree are reproduced exactly in
    # expectation by retaining a unit with probability exp(-.75*gap) and
    # redrawing it independently otherwise.
    units = np.r_[np.eye(4),-np.eye(4)]
    rng = np.random.default_rng(6227)
    worst = 0
    for _ in range(60):
        z = rng.normal(size=(6,4))
        a,b,c,d,r,s = z/np.linalg.norm(z,axis=1)[:,None]
        l = np.mean([half(a,u,c,v)*half(b,u,d,v) for u,v in product(units,repeat=2)])
        t = np.mean([half(a,r,c,u)*half(b,s,d,u) for u in units])
        f = qmul(bar(a),b)@qmul(qmul(r,qmul(bar(c),d)),bar(s))
        worst = max(worst,abs(l-.25*(a@b)*(c@d)),abs(t-.25*f))
        check(abs(np.mean([half(a,r,c,u) for u in units]))<1e-13,'one insertion')
    print('60 pairs bulk and corner quaternion contractions error < 1e-13')
    check(worst<1e-13,'two insertions')


if __name__=='__main__':
    contraction()
    nystrom()
    direct_time()
