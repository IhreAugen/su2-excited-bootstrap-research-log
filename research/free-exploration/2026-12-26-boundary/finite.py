"""Outward finite-window mesh arithmetic and a small finite lift test.

No SU(2) large matrix is enumerated. The optional example checks the matrix
operations with a finite reference law, not a time or spin approximation
certified for the Hamiltonian.
"""
from fractions import Fraction as Q
from itertools import product
import sys


def check(ok, note):
    if not ok:
        raise ArithmeticError(note)


def upward_power2(x):
    k = 1
    while k<x:
        k *= 2
    return k


def mesh(ne, np, T, tol):
    """Choose explicit grids giving error below tol. T and tol are rational."""
    x = tol/(32*T*np)
    J = 256*np+1
    M = upward_power2(max(3*T/x,T))
    t = Q(T,M)
    while True:
        # Require 8*ne*M*exp(8*T+2-x^2/(16*t)) <= (tol/8)^2.
        # exp(-y)<=2^-floor(y) for y>=0.
        loss = (x*x/(16*t)-8*T-2).__floor__()
        if loss>0 and 8*ne*M*64<=tol**2*(2**loss):
            break
        M *= 2
        t /= 2
    eta = min(t*tol/(32*28*ne*M),x/4)
    D = upward_power2(64*J*T*np/tol)
    e0 = 28*ne*M*eta/t
    e = e0+T*np*(4*x+4*eta+Q(2*J,D))
    p = (tol/8)**2
    error = tol/4+(3*p+p**2)/(1-p)+2*e
    check(0<t<=min(x/3,1) and e0<=1 and p<1 and error<tol,'mesh parameters')
    # 3 equal angular increments, each length <=2*pi/K.
    K = upward_power2(19/eta)
    # The coarse encoding below uses K bins per angular variable.
    check(Q(19,K)<=eta,'angular grid')
    print('edges',ne,'faces',np,'T',T,'tol',tol)
    print('  M=2^%d K=2^%d D=2^%d' % tuple(a.bit_length()-1 for a in (M,K,D)))
    print('  log2 product-label count for one free link (M+1 nodes)',3*(K.bit_length()-1)*(M+1))
    print('  HGR error <=',Q((error*10**8).__ceil__(),10**8))


def hgr(p):
    p = p/p.sum()
    a,b = p.sum(1),p.sum(0)
    v = (p-np.outer(a,b))/np.sqrt(np.outer(a,b))
    u,s,w = np.linalg.svd(v,full_matrices=False)
    return s[0], u[:,0]/np.sqrt(a),w[0]/np.sqrt(b)


def lift():
    # Discrete stress test: interaction via a hidden three-state variable,
    # product extra information on both sides and rare observable outcomes.
    # Compute the HGR of both the integrated table and the full table.
    P = np.array([[3., 4., 7.],[5.,11.,1.]])
    R = np.array([[8.,2.,11.],[7.,6.,2.]])
    t = P@R.T
    a = np.array([[0.2,0.8],[0.75,0.25]])
    b = np.array([[0.1,0.3,0.6],[0.2,0.2,0.6]])
    lifted = np.einsum('ac,ai,cj->aicj',t,a,b).reshape(4,6)
    rho,f,g = hgr(lifted)
    check(abs(rho-hgr(t)[0])<1e-12, 'extra independent information')
    check(abs(f@lifted@g/lifted.sum()-rho)<1e-12,'optimizer')
    u,v = lifted.sum(1),lifted.sum(0)
    w = lifted-np.outer(u,v)/lifted.sum()
    for d in [-1e-5,1e-5]:
        H = np.block([[(rho+d)*np.diag(u),w],[w.T,(rho+d)*np.diag(v)]])
        check(d*np.linalg.eigvalsh(H).min()>0,'Schur test direction')
    print('finite toy HGR original %.10f lift %.10f Schur signs - +' % (hgr(t)[0],rho))
    # A misleading TV-only control: vanishing mass on an almost perfectly
    # shared rare label can give correlation tending to 1.
    for e in [1e-2,1e-6,1e-10]:
        m = np.zeros((3,3))
        m[:2,:2]=t/t.sum()
        m[2,2] = e
        m[2,:2] = m[:2,2] = e*e
        score = hgr(m)[0]
        print('  added rare mass %.1e full HGR %.10f max conditional bad %.10f' %
              (e,score,e/m[2,:].sum()))
        check(score>0.95,'rare-label negative control')


if __name__=='__main__':
    for ne,n in [(2,1),(174,224)]:
        for t in [Q(1,40),Q(16)]:
            mesh(ne,n,t,Q(1,100))
    if '--numerical' in sys.argv:
        import numpy as np
        lift()
