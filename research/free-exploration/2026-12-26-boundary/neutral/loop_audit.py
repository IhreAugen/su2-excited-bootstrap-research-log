"""Separate rational checks: backward bounds and positive walk expansion."""
from fractions import Fraction as F
from math import isqrt


def demand(b,msg):
    if not b:raise ValueError(msg)


def high(x,d=13):
    return F((x*10**d).__ceil__(),10**d)


def root(x):
    d=10**15
    r=isqrt((x.numerator*d*d)//x.denominator)
    return F(r+1,d)


I=F('12.42635334')
B=F('.6194')
K=F('5.65685425')


def spectral():
    # Independent slightly rounded upper inputs. Backwards Schur from j=10.
    for case,(t0,M0) in enumerate([('17.52','.7462'),('14.42','.6194'),('4.406','1.443')]):
        t,M=F(t0),F(M0)
        s=F(0)
        for i in range(10,-1,-1):
            n=i if case==0 else 2*i
            a=n*(n+2)+M*t-I/4
            if i==10:a-=(1,1,3)[case]*t
            elif case==2 and i:a-=t
            demand(a>s,'dual spectrum')
            if i:
                coupling2=(F(1,4),F(i*i,4*i*i-1),F(1))[case]
                s=high(t*t*coupling2/(a-s))
        print('positive ground form margin',case,-high(s-a))


def walk(v,c,a,steps=45):
    # All coefficients nonnegative. Round up each operation.
    out=[F(0)]*(len(v)+steps)
    term=[high(x/c) for x in v]
    for j in range(steps):
        for i,t in enumerate(term):out[i]+=t
        w=[F(0)]+term+[F(0),F(0)]
        term=[high(a*(w[i]+w[i+2])/c) for i in range(len(term)+1)]
    # Bound the complete remaining mass by a two-way geometric walk.
    return out,high(sum(term)/(1-2*a/c))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def test(m):
    a=high(2*F('.7462')**m)
    nn=(2*B**2+F('.2042')**2)*B**(m-2)
    b=[0,0,root(3*B**m*nn)]
    d=3*nn
    for j in range(3,24):
        u=root(min(I/(I+(j+2)**2),K/(K+j*(j+2))))
        r=high((j+1)*u**m)
        d+=(j+1)*r
        b.append(r)
    e=high(F(12,5)**m/((m-3)*24**(m-3)))
    c=1-high(d+e)
    r,rerr=walk([F(1)],F(1),a)
    y,yerr=walk(b,F(1),a)
    yerr+=e/(1-2*a)
    z,zerr=walk(y,c,a)
    zerr+=yerr/(c-2*a)
    # All omitted tails bounded in l1.
    X=r[0]+rerr
    Y=dot(r,y)+max(y)*rerr+(max(r)+rerr)*yerr
    Z=dot(y,z)+max(z)*yerr+(max(y)+yerr)*zerr
    U=X+Y+Z
    return root(1-1/U)


def main():
    demand(K*K>=32 and I*F('1.1915')>F('14.806'),'rounded inputs')
    spectral()
    for p,m in [(1,8),(1,9),(1,10),(16,12),(256,17),(4096,22)]:
        a=root(p*test(m)**2)
        print('p,m',p,m,'independent walk bound <=',high(a,8))
        demand(a<F(1,4),'quarter threshold')


if __name__=='__main__':
    main()
