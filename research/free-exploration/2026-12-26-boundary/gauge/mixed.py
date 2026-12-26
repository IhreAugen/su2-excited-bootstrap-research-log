"""Bounds on the inverse Haar integral of the reciprocal SU(2) heat density.

The only rounded arithmetic in the proof is fixed-point integer arithmetic with
explicit error bounds. Decimal output is an outward conversion of fractions.
"""
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as Q


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def endpoints(x, y, prec=10):
    out=[]
    with localcontext() as ctx:
        ctx.prec = prec
        for z, mode in [(x,ROUND_FLOOR),(y,ROUND_CEILING)]:
            ctx.rounding=mode
            out.append(str(Decimal(z.numerator)/z.denominator))
    return ' '.join(out)


def exponential(s, scale):
    """floor approximation to exp(-s) with error below one scaled unit."""
    term=total=Q(1)
    for k in range(1,1025):
        term *= s/k
        total += term
        if k>2*s and term*scale < Q(1,4):
            hi=total+term
            candidate=scale//total
            if candidate*hi <= scale:
                return candidate
    raise ArithmeticError('exponential precision')


def fixed_power(v, k, scale):
    out=scale
    while k:
        if k&1:
            out=out*v//scale
        k>>=1
        if k:
            v=v*v//scale
    return out


def prepare(s,bits):
    scale=1<<bits
    q=exponential(s,scale)
    n=3
    # Once the ratio is <=1/2, two copies of the first omitted upper
    # bound suffice. 2^(-z) majorizes exp(-z) for z>0.
    while (s*n*(n+2) < bits+2*(n+1).bit_length()+2 or s*(2*n+3)<3):
        n+=1
    coeff=[]
    err=1
    for j in range(n):
        k=j*(j+2)
        coeff.append((j+1)*fixed_power(q,k,scale))
        # true U_j has magnitude <= j+1, the recurrence error <= j(j+1)/2.
        err+=2*k*(j+1)**2 + j*(j+1)**2//2
    return scale, coeff, err


def pair_at(a,b,prepared):
    """Enclose p(x) and p(-x), x=a/b exactly specified, in scaled units."""
    scale,c,err=prepared
    lo,hi=0,scale
    pos=neg=0
    for j,val in enumerate(c):
        pos+=val*hi
        neg+=val*hi*(-1 if j&1 else 1)
        lo,hi=hi,(2*a*hi)//b-lo
    pos//=scale
    neg//=scale
    check(min(pos,neg)>err+1,'nonpositive lower enclosure')
    return (pos-err-1,pos+err+1),(neg-err-1,neg+err+1)


def haar_integral(delay, grid, bits):
    data=prepare(Q(delay,24),bits)
    scale=data[0]
    # u=tan(theta/2), pair u in [0,1] with 1/u. Use a cubic grid.
    m=grid**6
    low=high=0
    plus,minus=pair_at(1,1,data)
    minimum=minus
    for i in range(1,grid+1):
        v=i**6
        old=(i-1)**6
        cur_p,cur_m=pair_at(m-v,m+v,data)
        # Haar weight excluding pi and denominators, times a common grid^9.
        weight=16*(i**9-(i-1)**9)*m**3
        for bottom,top in [(cur_p[0],plus[1]),(minus[0],cur_m[1])]:
            lower=weight*scale**2//(3*grid**9*(m+v)**3*top)
            upper=weight*scale**2//(3*grid**9*(m+old)**3*bottom)+1
            low+=lower
            high+=upper
        plus,minus=cur_p,cur_m
    # pi via a rational Machin bound.
    pi0,pi1=pi_bounds()
    eta0=pi0*scale/high
    eta1=pi1*scale/low
    check(0<eta0<eta1 and eta0<=1,'inverse integral')
    return eta0,min(eta1,Q(1)),Q(minimum[0],scale),len(data[1])


def pi_bounds():
    def at(n):
        s=sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(18))
        return s,s+Q(1,37*n**37)
    x,y=at(5)
    u,v=at(239)
    return 16*x-4*v,16*y-4*u


if __name__=='__main__':
    for delay,bits,grid in [(Q(1,8),896,4096),(Q(1,2),320,4096),
                            (1,224,4096),(2,192,4096),(4,128,4096),
                            (8,128,8192),(16,128,16384),(32,128,16384)]:
        a,b,p,n=haar_integral(delay,grid,bits)
        print('delay',delay,'grid',grid,'bits',bits,'terms',n,
              'pmin >=',endpoints(p,p).split()[0],
              'eta',endpoints(a,b),flush=True)
