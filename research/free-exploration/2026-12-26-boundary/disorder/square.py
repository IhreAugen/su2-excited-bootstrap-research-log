"""Isolated SU(2) plaquette. Decimal proposals, integer residual and inertia certificate."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import isqrt


def check(ok,tag):
    if not ok:raise ArithmeticError(tag)


def propose(r,n):
    # Upper-left finite block, positive inverse pivots as long as the trial
    # energy is strictly below its first eigenvalue.
    with localcontext() as ctx:
        ctx.prec=118
        hop=D(r)/2
        lo,hi=D(-r),D(0)
        for _ in range(315):
            energy=(lo+hi)/2
            pivot=-energy
            for j in range(1,n):
                if pivot<=0:break
                pivot=j*(j+2)-energy-hop*hop/pivot
            if pivot>0:lo=energy
            else:hi=energy
        rat=[D(0)]*n
        for j in range(n-1,0,-1):
            rat[j-1]=hop/(j*(j+2)-lo-hop*rat[j])
        x=[D(1)]
        for t in rat[:-1]:x.append(t*x[-1])
        base=10**56
        return Q(int(lo*base),base),[int(y*base) for y in x]


def inertia(r,n,z):
    # LDL signs from leading minors of 2*den*(H_- - z).
    p,d=z.numerator,z.denominator
    last,now,neg=0,1,0
    for j in range(n):
        a=2*d*j*(j+2)-2*p-(j==n-1)*d*r
        last,now=now,a*now-(d*r)**2*last
        check(now!=0,'zero minor')
        neg+=int((now<0)!=(last<0))
    check(n*(n+2)-r>z,'tail')
    return neg


def refine(r,n,z,digits):
    # Backward ratios and the derivative of the first Schur pivot.
    # Any failure to converge must fail the integer checks below.
    with localcontext() as ctx:
        ctx.prec=digits+28
        hop=D(r)/2
        energy=D(z.numerator)/D(z.denominator)
        for step in range(12):
            y=D(0)
            dy=D(0)
            for j in range(n-1,0,-1):
                pivot=j*(j+2)-energy-hop*y
                y=hop/pivot
                dy=y*(1+hop*dy)/pivot
            change=(energy+hop*y)/(1+hop*dy)
            energy-=change
            if abs(change)<D(10)**(-digits-5):break
        v=[D(0)]*n
        for j in range(n-1,0,-1):
            v[j-1]=hop/(j*(j+2)-energy-hop*v[j])
        x=[D(1)]
        for y in v[:-1]:x.append(x[-1]*y)
        base=10**(digits+14)
        return Q(int(energy*base),base),[int(y*base) for y in x]


def test(r,early):
    n=13*(1+isqrt(isqrt(r)))+8
    z,x=propose(r,n)
    digits=22
    if not early:
        digits=24+(4*isqrt(r)+4)//5
        n+=3*isqrt(r)
        z,x=refine(r,n,z,digits)
    p,d=z.numerator,z.denominator
    norm=sum(a*a for a in x)
    res=(d*r*x[-1])**2
    for j,xj in enumerate(x):
        y=(x[j-1] if j else 0)+(x[j+1] if j<n-1 else 0)
        res+=(2*(d*j*(j+2)-p)*xj-d*r*y)**2
    delta=Q(1,10**digits)
    check(res*delta.denominator**2<=4*d*d*norm,'residual')
    upper=z+1 if early else Q(z//1)+Q(7,3)
    check(inertia(r,n,upper)==1,'single isolated level')
    gap=-z
    peak=max(Q(y*y,norm*(j+1)**2) for j,y in enumerate(x))
    parity=Q(sum((-1)**j*y*y for j,y in enumerate(x)),norm)
    check(peak>delta and parity>-delta,'overlaps')
    # Conservative small-time estimates at r=1 and weak-coupling exponent.
    check((peak+delta)**4*r**3<39**4,'weak-coupling bound')
    if r>=100:check(16*(gap-delta)**2>9*r,'nontrivial deletion cost')
    if not early:
        check(parity>10**12*delta,'resolve center sign')
        with localcontext() as ctx:
            ctx.prec=25
            signed=D(parity.numerator)/D(parity.denominator)
            print('r',r,'columns',n,'residual <= 10^-'+str(digits),
                  'shift',f'{float(gap):.10g}','max Schmidt squared',
                  f'{float(peak):.10g}','scaled',f'{float(peak)*r**.75:.10g}',
                  'center',f'{signed:.10E}', 'rate',f'{-signed.ln()/D(r).sqrt():.10f}',flush=True)
        return
    print('r',r,'columns',n,'shift',f'{float(gap):.10g}','max Schmidt squared',
          f'{float(peak):.10g}','scaled',f'{float(peak)*r**.75:.10g}',
          'center',f'{float(parity):.10g}')


if __name__=='__main__':
    import sys
    early='--initial' in sys.argv
    for r in (1,4,16,100,1000,10000,100000,1000000):
        test(r,early)
    if early:print('integer tests: full residual <= 1e-22, one level below trial energy + 1')
    else:print('integer tests: full residual, unique isolated level, center > 10^12 x residual bound')
