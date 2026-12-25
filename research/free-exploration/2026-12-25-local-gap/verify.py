#!/usr/bin/env python3
"""Finite rational audit of the SU(2) moment bounds in PROOF.md.
No diagonalization or assumed vacuum data. No third-party dependencies.
Run: python3 -B -S verify.py [--json] [--quick]
"""
import argparse
import json
from fractions import Fraction as F
from math import isqrt

# r*, graph order N, published C for |gap^2 - (9-71 r^2/70)| <= C r^4
CASES = (("1/50",16,1640),("3/125",18,1660),("3/100",20,1700),
         ("1/20",32,1920),("1/16",46,2170),("3/40",90,2570))
BETA = F(33,10)
K2 = F(71,420)
V2 = F(161,208)

def check(condition, name):
    if not condition:
        raise ArithmeticError(name)

def sqrt_down(x, places=10):
    check(x >= 0, 'negative radicand')
    scale = 10**places
    return F(isqrt(x.numerator * scale**2 // x.denominator), scale)

def sqrt_up(x, places=10):
    a = sqrt_down(x,places)
    return a if a*a == x else a + F(1,10**places)

def decimal(x, places=10, upper=False):
    t = 10**places
    a = -((-x*t)//1) if upper else (x*t)//1
    return ('-' if a < 0 else '')+str(abs(a)//t)+'.'+str(abs(a)%t).zfill(places)

def vacuum_cap(t):
    # The smaller root is rounded UP. Check the invariant interval directly.
    s = t - (1-V2)*t*t
    b = (1-sqrt_down(1-4*s, 64))/2
    check(0<t and t+V2*t*t<=b<F(1,2) and s<=b*(1-b), 'vacuum cap')
    return b

def coefficients(r, N, parity=True):
    check(0<r<=F(3,40) and N>=3, 'parameter range')
    t = 4*r/3
    a = [F(0),t,V2*t*t]
    # Labeled input plaquette W=chi/2 has h-norm 6.
    self_cost = F(9,4)*F(8,5)
    pair_cost = 12*F(3,4)*(3+F(13,7))
    u = [F(1),r*(self_cost+pair_cost)/9]
    c = [F(0),F(0)]
    for n in range(2,N+1):
        if n>=3:
            a.append(sum(a[i]*a[n-i] for i in range(1,n)))
        if n==2:
            cn = K2*r*r
        elif parity and n%2==1 and n<=45:
            cn = F(0)
        else:
            # Even vacuum orders up to 46 have no P part.
            cn = 3*(r*u[n-1]/12 + sum(
                2*a[i]*u[n-i]*(F(1,4) if parity and i%2==0 and i<=46 and i<n
                                else F(1,2)) for i in range(2,n+1)))
        c.append(cn)
        un = sum((F(17,7) if i==1 else 3)*2*a[i]*u[n-i] for i in range(1,n+1))
        un += F(2,3)*sum(c[i]*u[n-i] for i in range(2,n))
        u.append(un)
    return a,u,c

def evaluate(p, x):
    out = F(0)
    for a in reversed(p):
        out = out*x+a
    return out

def tail(a,u,c,t,rho):
    # Strictly positive tail. The subtraction uses exact low-degree coefficients.
    N = len(u)-1
    b = vacuum_cap(t*rho)
    C,U = evaluate(c,rho),evaluate(u,rho)
    head = [sum((2*a[i]+c[i]/3)*u[n-i] for i in range(1,n+1))
            for n in range(N+1)]
    W = (2*b+C/3)*U - evaluate(head,rho)
    check(W>0, 'residual tail')
    return W,b,C

def count_input(r):
    t = 4*r/3
    b = vacuum_cap(t)
    alpha = r/12 + (b-t)
    # At beta, bound the column of h(h-beta)^(-1) B on P and Q separately.
    k = 3*alpha/(BETA-3)+2*b/(1-2*BETA/9)
    check(k<1, 'rank cut')
    return t,b,alpha,k

def moment_budget(r,N,parity=True):
    t,b,alpha,k = count_input(r)
    a,u,c = coefficients(r,N,parity)
    # Nonconstant Haar-block expectation and a uniform singular value of J.
    ell = (2*r/3+2*(b-t))/(8*(1-2*b))
    check(F(3,4)+24*ell<F(11,10)**2,'reference column norm')
    lower = (F(3,4)-24*ell*sum(u))/F(11,10)
    check(lower>0,'test map injectivity')
    rho = 1+F(5,N+1)
    W,bp,C = tail(a,u,c,t,rho)
    E = (N+2)*(N+4)
    check(F((N+3)*(N+5),E)**2<rho,'weighted energy monotonicity')
    z = E**2/rho**(N+1)*(1+2*bp+(3+C)/E)*W
    eps = 5*z/lower
    d = sum(c)
    raw = (6*(d-c[2])+d*d+2*eps)/r**4
    return dict(r=r,N=N,b=b,alpha=alpha,count=k,ell=ell,U=sum(u),d=d,
                D2=c[2],sigma=lower,rho=rho,W=W,z=z,eps=eps,C_min=raw)

def certify(r,N,C):
    out = moment_budget(r,N)
    check(out['C_min']<C,'fourth-order allowance')
    center = 9-6*K2*r*r
    rad = C*r**4
    check(0<center-rad and 6*K2*r*r+rad < BETA**2-9,'spectral endpoints')
    out.update(C=C,lo=sqrt_down(center-rad),hi=sqrt_up(center+rad),
               cutoff_slack=BETA**2-9-6*K2*r*r-rad)
    return out

def short_bound(r):
    # Separate graph / eigenvalue check with N=3. This is not moment negativity.
    t,b,alpha,_ = count_input(r)
    a,u,c = coefficients(r,3)
    w,_,_ = tail(a,u,c,t,F(1))
    h = F(1,3)-2*b-F(2,3)*(sum(u)-1)*alpha
    check(h>0, 'high-block inverse')
    # The truncated graph defect can return to P. Keep BOTH PR and QR.
    # P R comes from order > 3 of -P B Y; the high-order Y D part is in Q.
    wp = r*u[3]/12+sum(u[j]*(b-sum(a[:max(2,4-j)])) for j in range(4))
    check(0<wp and 0<w, 'two projected tails')
    ratio = alpha/h
    extra = max(F(0),1+(F(2,3)*(sum(u)-1)-1)*ratio)
    return 3-sum(c)-3*(ratio*w+extra*min(w,wp))

def finite_checks():
    # Geometry-free constants. Geometry and explicit SU(2) checks in audit.py.
    q2 = F(2,3)*(F(9,4)*F(2,3)+6*F(3,2)*(2-F(4,39)))/16
    check(q2==V2,'second vacuum order')
    check(F(1,3)<=F(8,27)**2*4,'high-high RMS')
    check(F(17,7)==(3+F(13,7))/2,'split channels')
    check(F(24)<25,'gradient norm')
    check(6*K2==F(71,70),'gap-squared slope')
    check(count_input(F(3,40))[-1]<1,'rank continuation on full interval')

def run(quick=False):
    finite_checks()
    rows = []
    for rs,N,C in CASES:
        if quick and rs!='1/16':
            continue
        r = F(rs)
        row = certify(r,N,C)
        row['short'] = short_bound(r)
        rows.append(row)
    return rows

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--quick',action='store_true')
    cli.add_argument('--json',action='store_true',help='Exact rational strings, including bounds')
    args=cli.parse_args()
    rows=run(args.quick)
    if args.json:
        print(json.dumps(rows,default=str,indent=2))
        return
    print('r*       N  C    lower        upper        short lower   rank cap   sigma>     eps<        C_min<')
    for x in rows:
        show = lambda k,p=10,up=False: decimal(x[k],p,up)
        print(f"{str(x['r']):7s} {x['N']:2d} {x['C']:4d} {show('lo')} {show('hi',10,True)} "
              f"{show('short')}  {show('count',6,True)}   {show('sigma',6)}   "
              f"{show('eps',9,True)} {show('C_min',4,True)}")
    print('PASS: rational budgets conditional on the analytic lemmas in PROOF.md.')
    print('No many-body diagonalization, explicit high-order spin-network enumeration or SDP.')
if __name__=='__main__':
    main()
