"""Rational closure of a maximum-spanning-tree envelope at arbitrary loop count."""
from fractions import Fraction as Q
from math import comb,factorial


def require(test,label):
    if not test:
        raise ArithmeticError(label)


def shifted(poly,left,right=None):
    # (1+y)^n P((left+right*y)/(1+y)), or P(left+y) on a ray.
    n=len(poly)-1
    out=[Q(0) for _ in poly]
    for j,c in enumerate(poly):
        for i in range(j+1):
            x=c*comb(j,i)*left**(j-i)
            if right is None:
                out[i]+=x
                continue
            for k in range(n-j+1):
                out[i+k]+=x*right**i*comb(n-j,k)
    require(min(out)>0,(left,right,out))
    print('interval',left,right,'coefficients',*out)
    return out


def run():
    B=Q(4,25)
    a=Q(1,50)
    x=Q(21,80)
    s=3-a-3*B
    require(s==Q(5,2),'child exponent')
    print('event-pair activity',x,'time',a,'message',B,'child rate',s)
    require(Q(2,5)**3>Q(1,4)**2,'concave tangent constant')
    # 1/10 - q(t) as a finite linear combination of decaying exponentials.
    shifted([4,-5,0,0,8,-6],0,1)
    diff={Q(3,2):Q(2,5),Q(2):-Q(1,2),Q(7,2):Q(4,5),Q(4):-Q(3,5)}
    d0=sum(c/r for r,c in diff.items())
    d1=sum(c/r**2 for r,c in diff.items())
    print('deficit integrals',d0,d1)
    short=3*x*(Q(1,20)+Q(1,5)/s+Q(1,4)/s**2)
    print('unit length comparison',short,B)
    require(short<B and Q(1,10)*Q(9,20)<Q(1,16),'small lengths')
    p=[Q(0)]+[B**i/factorial(i) for i in range(1,6)]
    p[0]-=3*x*(Q(1,10)/s**2+d1)
    p[1]-=3*x*(Q(1,5)/s-d0)
    p[2]-=3*x*Q(1,20)
    print('Taylor minus integrated kernel',*p)
    shifted(p,1,10)
    shifted(p,10,11)
    shifted(p,11)
    y=Q(41,42)
    n=1
    while (2*n+1)*y>2*n-1:
        n+=1
    root=x/(s-B)
    marks=2*root*(2*n-1)*y**n
    print('root',root,'two mark maximum at',n,'upper in millionths',-(-10**6*marks.numerator//marks.denominator))
    require(marks<7,'mark count')


if __name__=='__main__':
    run()
