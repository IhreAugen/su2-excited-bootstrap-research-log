"""A bridge of arbitrary length. All comparisons use exact rationals or directed integers."""
from fractions import Fraction as Q
from math import comb,factorial

from sides import SCALE,require,tree,certify,step,down,up,cubic,T,marked

F={0:Q(2,25),Q(1,9):Q(1),3:Q(7,20)}
Z=Q(3,2)
V=Q(13,500)
DUAL=Q(9,4)
FAST=Q(7,10)
SLOW=Q(3,5)
THETA=Q(1,5000)
DIST=1+Q(3,10**7)
PAY=Q(201,200)


def inputs():
    # One open end uses the single-branch result of islands/CHARGE.md.
    e=Q(2,25)
    lam=2*SLOW-e
    A=Q(3,2)-lam
    B=2+A-1/(Q(11,4)-lam)
    t=Q(3,4)+FAST-lam-1/(6*B)
    v=1/(4*A)+1/(12*B)
    margins=[A,B,t-v/4,(t-v/4)*(t+4-3*v/4)-3*v*v/16,t+2-v]
    require(min(margins)>0,'double excitation')
    print('two terminal charges Schur margins millionths >=',*[down(x*10**6) for x in margins])
    h=Q(9,4)+FAST+e
    k=6-1+e
    v0=(Q(3,4)+(1+(1-e)/k)/(3*k))/(2*(h-1/k))**2
    require(v0<V,'terminal kinetic')
    b=Q(9,200)
    j=4-1+e+b
    det=(e+b)*(h-Q(3,4)+b-1/j)-Q(1,4)
    require(det>0 and (Q(1,25)+b)/(Q(1,25)-2*T)<=DUAL,'neutral form')
    print('kinetic millionths <=',up(10**6*v0),'dual determinant',det,
          'resolvent constant',DUAL)


def distance():
    # Strip endpoint cuts give (n+2)^2 / ((1.01/1.004)^n).
    z=Q(251,250)
    n=0
    while (n+3)**2*z>(n+2)**2*Q(101,100):
        n+=1
    peak=(n+2)**2*(z/Q(101,100))**n
    require(peak*4<10**6 and z>Q(10019,10000)**2,'strip')
    # For the square-root bound with 2000 exp(-x/4-g/50), drop u decay
    # after integrating v. Use u exp(-a u) <= 1/a.
    a=Q(1,4)-T
    M=2000*3*Z/4*sum(F.values())**3*(2/a**2+2/(Q(1,50)-2*T)/a)
    require(M<10**7 and DIST**5000<Q(10019,10000) and PAY**5000>10**7,
            'spatial tilt')
    print('loss peak',n,up(peak),'interpolation majorant',up(M),'price',PAY,'spatial base',DIST)


def coefficients():
    # B1(u) <= sum_{p,j} a[p][j] u^j exp(-p u).
    a={rate-T:[Q()]*4 for rate in (SLOW,FAST)}
    for r,x in cubic(F).items():
        for p,g in a.items():
            q=p+r
            h=x*V*3*Z/4
            for j in range(4):
                g[3-j]+=h*comb(3,j)*factorial(j)/(2*q**(j+1))
            if p==FAST-T:
                g[2]+=h*DUAL/q**3
    # Interpolate only the subtree term, excluding an unused slot.
    for p,g in a.items():
        a[p]=[c*PAY*(1-THETA) for c in g]
    a[SLOW-T][0]+=1
    return a


def halfline(a,hz=1024,until=50):
    slow,fast=step(Q(1,9*hz))[0],step(Q(3,hz))[0]
    props=[step(p/hz)[1] for p in a]
    factors=[[up(c*SCALE/hz**i) for i,c in enumerate(g)] for g in a.values()]
    lo=hi=SCALE
    exp=[SCALE]*len(a)
    low0=down((F[0]-PAY*THETA)*SCALE)
    worst,at=SCALE**2,0
    for j in range(1,hz*until+1):
        lo=lo*slow//SCALE
        hi=hi*fast//SCALE
        margin=(low0+lo+down(F[3]*hi))*SCALE
        for i,(w,x,y,z) in enumerate(factors):
            margin-=(w+j*(x+j*(y+j*z)))*exp[i]
            exp[i]=(exp[i]*props[i]+SCALE-1)//SCALE
        if margin<worst:
            worst,at=margin,j-1
    tail=low0*SCALE-sum(exp[i]*(w+j*(x+j*(y+j*z)))
                        for i,(w,x,y,z) in enumerate(factors))
    require(worst>0 and tail>0 and min(a)*until>=3,'all positive lengths')
    print('bridge cells',j,'worst left',Q(at,hz),'lower millionths',worst*10**6//SCALE**2,
          'tail millionths',tail*10**6//SCALE**2)


def run():
    inputs()
    distance()
    eta,y=Q(3,50),Q(1,100)
    certify(*tree(F,{Q(3,4):Q(1)},Z,eta,y))
    a=coefficients()
    for p,g in a.items():
        print('bridge rate',p,'upper millionths',*[up(z*10**6) for z in g])
    halfline(a)
    # Root cannot use the interpolated constant term on an infinite length
    # axis. Integrate first, then interpolate with the weighted rough bound.
    short=sum(c*factorial(j)/(p-T)**(j+1) for p,g in a.items() for j,c in enumerate(g))
    rate=Q(1,4)-2*T
    rough=2000*3*Z/4*sum(F.values())**3*(2/rate**3+2/(Q(1,50)-2*T)/rate**2)
    require(rough<10**8 and PAY**5000>10**8,'root interpolation')
    root=max(1/(Q(1,9)-T),short+PAY*THETA)*Z*sum(F.values())**3
    reserve=Q(41,40)
    require((Z/reserve/Q(101,100))**64>=Q(4,3)/(y*y*eta**5),'cycles')
    print('integrated rough upper',up(rough),'root upper thousandths',up(root*1000))
    marked(10**14,4*3*3**3*root,1/reserve,5)


if __name__=='__main__':
    run()
