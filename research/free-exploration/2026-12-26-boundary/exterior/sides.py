"""All lengths, all generations. Rational proof of the interval recursion in TREE.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


T=Q(1,1000)
G=Q(3,4)-T
SCALE=1<<96


def down(x):
    return x.numerator//x.denominator


def up(x):
    return -down(-x)


def step(p):
    # Enclose exp(-p) by alternating Taylor polynomials.
    require(0<=p<=1,p)
    term=s=Q(1)
    for j in range(1,18):
        term*=-p/j
        s+=term
    return down(SCALE*s),up(SCALE*(s-term))


def cubic(F):
    r=Counter()
    for a,b,c in product(F,repeat=3):
        r[a+b+c]+=F[a]*F[b]*F[c]
    return r


def tree(F,C,z,eta,y):
    # F-C-y minus the integral majorant, as a sum (a+b*u) exp(-p*u).
    A=Counter(F)
    A.subtract(C)
    A[0]-=y
    B=Counter()
    for p,v in cubic(F).items():
        s=G+p
        for beta,c in ((2*G,G/2),(2*G-2,-3*(1-G)/2),(-2*T,2*T)):
            d=s-beta
            require(d,'resonance')
            price=z*Q(3,4)*v*c/s
            B[G]-=price/d
            offset=price*(1/s-1/d)/d
            A[G]-=offset
            A[G+d]+=offset
        A[G]-=eta*z*v/4*(1/s**2+1/((1-T)*s))
        B[G]-=eta*z*v/4*(1/s**2+1/s)
    return A,B


def certify(A,B,hz=64,until=90):
    require(not B[0] and A[0]>0,'constant tail')
    # |g''| <= sum p^2 |a| + 3 p |b| since p*u*exp(-p*u) <= 1.
    ps=sorted(set(A)|set(B))
    curvature=sum(p*p*abs(A[p])+3*p*abs(B[p]) for p in ps)
    weight=[]
    for p in ps:
        require(p>=0,'negative decay')
        lo,hi=step(Q(p,hz))
        weight.append((lo,hi,down(SCALE*A[p]),up(SCALE*A[p]),
                       down(Q(SCALE*B[p],hz)),up(Q(SCALE*B[p],hz))))
    lower=[SCALE]*len(ps)
    upper=lower[:]
    worst=SCALE*SCALE*100
    at=-1
    for j in range(until*hz+1):
        total=0
        for i,(lo,hi,a,aa,b,bb) in enumerate(weight):
            if j:
                lower[i]=lower[i]*lo//SCALE
                upper[i]=(upper[i]*hi+SCALE-1)//SCALE
            m=a+j*b
            total+=m*(lower[i] if m>=0 else upper[i])
        if total<worst:
            worst,at=total,j
    margin=Q(worst,SCALE**2)-curvature/(8*hz**2)
    require(margin>0,('interior',at,float(margin)))
    require(all(until*p>=1 for p in ps if p),'decreasing tail')
    tail=A[0]-sum(Q(upper[i],SCALE)*(abs(A[p])+until*abs(B[p]))
                  for i,p in enumerate(ps) if p)
    require(tail>0,('tail',float(tail)))
    print('exponents',len(ps),'cells',until*hz,'max second derivative <=',up(curvature))
    print('lowest grid at',Q(at,hz),'interior margin millionths',down(margin*10**6),
          'tail margin millionths',down(tail*10**6))


def marked(h,pref,q,k):
    # Maximum over n >= 1 of pref * n^k * q^n.
    n=1
    while (n+1)**k*q>n**k:
        n+=1
    val=pref*n**k*q**n
    require(val<h,'marked constant')
    print('marks power',k,'peak',n,'upper',up(val),'claimed',h)


def check(name,F,C,z,eta,y,rate,m,tree_ratio,extra,h):
    require(sum(C.values())==1 and min(F.values())>=0 and min(C.values())>=0,name)
    if name!='free choice':
        require(F[rate]>=1,'blocked side')
    print(name,'face',z,'color',eta,'omission',y)
    certify(*tree(F,C,z,eta,y))
    root=z*sum(F.values())**3/(rate-T)
    require(rate>T,'time')
    # Each extra cycle costs <= 4/(3*y^2*eta^5); ζ pays both that and the polynomials.
    cost=Q(4,3)/(y**2*eta**5)
    require((z/tree_ratio/extra)**m>=cost and tree_ratio>1 and extra>1,'excess')
    print('root upper thousandths',up(root*1000),'cycles per',m,
          'distance factor',1/tree_ratio,'unused exponential',extra)
    if name!='free choice':
        marked(h,4*root*3*3**3,1/extra,5)
    else:
        marked(h,4*root,1/extra,2)


def run():
    c=Q(1,3)
    V=Q(1,2)
    mass=V/(V+(Q(3,4)-c)**2)
    right=Q(3,4)+V/(Q(3,4)-c)
    print('two atoms',c,right,'first mass',mass)
    check('free choice',{0:Q(168,1000),c:Q(8127,10000),right:Q(673,10000)},
          {c:mass,right:1-mass},Q(17,10),Q(3,40),Q(1,100),c,
          44,Q(101,100),Q(101,100),1000000)
    check('fixed',{0:Q(2,25),Q(1,9):Q(1)},{Q(3,4):Q(1)},
          Q(3,2),Q(3,50),Q(1,100),Q(1,9),
          64,Q(101,100),Q(41,40),10**14)
    check('conditional',{0:Q(3,100),Q(1,15):Q(1)},{Q(3,4):Q(1)},
          Q(5,4),Q(1,50),Q(3,500),Q(1,15),
          160,Q(101,100),Q(51,50),10**15)


if __name__=='__main__':
    run()
