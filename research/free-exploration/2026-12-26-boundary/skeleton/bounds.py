"""Slack for continued single-link functions, scalar/adjoint rings and surfaces."""
from fractions import Fraction as Q
from math import factorial


def check(x,note):
    if not x:
        raise ArithmeticError(note)


def ceil(x):
    return -(-x*10**9//1)


def kernels():
    m=Q(13,20)
    M=Q(6,5)
    a=Q(3,4)
    b=Q(16,25)
    s=2/M*(1/(2*b+2*m)-1/(2*b+m+a))
    sh=1/(8*b*b)
    scalar=sh+Q(3,2)/(2*b+M)**2-2/(2*b+2*a)**2+s
    adj=sh+s
    print('feedback scalar',3*scalar,ceil(3*scalar),'adjoint',adj,ceil(adj))
    check(3*scalar<Q(19,20) and adj<Q(1,3),'ring slack')
    surface=(1+Q(1,1000))**3/(1-Q(2,1000))/(4*(b-Q(1,4000)))
    print('surface factor',surface,ceil(surface))
    check(surface<Q(2,5),'surface')


def local():
    # Independent oscillator gap m works for both types of intervals.
    m=Q(13,20)
    beta=Q(129,200)
    d=Q(1,1000)
    h=Q(1,2000000)
    eps=Q(1,10**10)
    y=1-beta-3*d-h
    k=m-3*d
    f=1/(1-d-h)
    # Parent length u, upper bounds A u + B including all discrete tests.
    A=eps*f/y
    B=eps*f*(1+1/y**2+2/(y*k))
    root=eps*f/(y*d)+eps*f
    print('available exponents',y,k,beta-d-d-h)
    print('child coefficients',A,B,'outer hard core',root)
    check(min(y,k)>0 and max(A,B)<h and root<d,'local proof')
    check(beta-2*d-h>Q(16,25),'root')
    # Absorb a factor e^(u/1000) per fixed additional interval.
    check(3*d+h<Q(1,100),'atomic lengths')


if __name__=='__main__':
    local()
    kernels()
