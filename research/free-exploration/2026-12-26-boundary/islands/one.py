"""Certified propagation of a single link with one adjacent occupied square."""
from fractions import Fraction as Q
from math import comb


def require(ok,label):
    if not ok:
        raise ArithmeticError(label)


def moment(i):
    return Q() if i<0 or i%2 else Q(comb(i,i//2),2**i*(i//2+1))


def gram(r,t):
    i,j=r
    k,l=t
    return moment(i+k+int(j!=l))


def electric(r,t):
    i,j=r
    k,l=t
    return ((Q(3,4)+Q(3,2)*j+i*(i+Q(5,2)+j))*gram(r,t)
            -i*(j+Q(1,2))*gram((i-1,1-j),t)-i*(i-1)*gram((i-2,j),t))


def schur(matrix,k):
    a=[row[:] for row in matrix]
    pivots=[]
    for i in range(k):
        p=a[i][i]
        pivots.append(p)
        require(p>0,('nonpositive pivot',i,p))
        for j in range(i+1,len(a)):
            for h in range(i+1,len(a)):
                a[j][h]-=a[j][i]*a[i][h]/p
    return pivots,[row[k:] for row in a[k:]]


def charged(n,lower):
    basis=[(i,j) for i in range(n+1) for j in (0,1)]
    g=[[gram(r,t) for t in basis] for r in basis]
    p,rank=schur(g,2*n)
    e=[[electric((i,j),t)-gram((i+1,j),t)-lower*gram((i,j),t)
        for t in basis] for i,j in basis]
    require(e==[list(r) for r in zip(*e)],'symmetry')
    k=n+1
    denom=Q(3,4)+k*(k+Q(5,2))-1-lower
    require(denom>0,'next sector')
    for a in range(2):
        for b in range(2):
            e[2*n+a][2*n+b]-=rank[a][b]/denom
    pivots,_=schur(e,len(e))
    return pivots,denom


def vacuum():
    # Three radial characters, simple rational trial vector.
    x=(Q(1),Q(16388,10**5),Q(1014,10**5))
    return (sum(k*(k+2)*y*y for k,y in enumerate(x))-
            sum(a*b for a,b in zip(x,x[1:])))/sum(y*y for y in x)


if __name__=='__main__':
    e=vacuum()
    lower=Q(65719,100000)
    pivots,denom=charged(3,lower)
    require(e<-Q(8194,100000) and lower-e>Q(73913,100000),'rate')
    print('vacuum upper',e,'charged lower',lower,'tail denominator',denom)
    print('positive pivots',*pivots)
    print('one-link exponent >=',lower-e,'>',Q(73913,100000))
