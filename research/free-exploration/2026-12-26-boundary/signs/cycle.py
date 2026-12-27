"""Exact local checks for RESERVE.md and CYLINDER.md."""
from fractions import Fraction as F
from itertools import product
from math import prod


def require(ok):
    if not ok:
        raise ArithmeticError("finite comparison")


def bar(x):
    a,b,c,d=x
    return a,-b,-c,-d


def mul(x,y):
    a,b,c,d=x
    h,i,j,k=y
    return (a*h-b*i-c*j-d*k, a*i+b*h+c*k-d*j,
            a*j-b*k+c*h+d*i, a*k+b*j-c*i+d*h)


def word(x,*tail):
    for y in tail:
        x=mul(x,y)
    return x


def unit(*x):
    z=tuple(F(v,5) for v in x)
    require(mul(z,bar(z))==(1,0,0,0))
    return z


def frames():
    group=list(tuple(int(i==j) for i in range(4)) for j in range(4))
    B=[unit(0,4,0,3),unit(3,0,-4,0),unit(4,3,0,0),unit(0,3,4,0)]
    h=[unit(3,4,0,0),unit(0,-4,3,0),unit(4,0,-3,0),unit(0,0,3,4)]
    k=h[::-1]
    x,y=unit(3,0,0,4),unit(-4,0,3,0)
    loops=0
    for a,b in product(range(3), repeat=2):
        if a==b:
            continue
        c=3-a-b
        total=0
        for u in product(group,repeat=3):
            colors=[a,b,c,b]
            vals=[u[i] for i in colors]
            A=[word(vals[i],B[i],bar(vals[(i+1)%4])) for i in range(4)]
            R=[word(bar(h[i]),A[i],h[(i+1)%4]) for i in range(4)]
            require(word(*B)[0]==word(*R)[0])
            right=word(bar(k[0]),A[0],k[1])
            X=word(bar(h[0]),x,k[0])
            Y=word(bar(h[1]),y,k[1])
            w=word(X,right,bar(Y),bar(R[0]))[0]
            require(w==word(x,A[0],bar(y),bar(A[0]))[0])
            loops+=1
            total+=w
        require(total==64*x[0]*y[0])
    print("closed and crossing loops",loops,"reference",word(*B)[0],"scalar",total/64)


def edges():
    for L in (6,8,10,12,16):
        chosen=set(product(range(0,L,2),repeat=3))
        # All retained edges point along y. Common squares require a unit
        # difference along x or z, with both other coordinates identical.
        for x,y,z in chosen:
            require(((x+1)%L,y,z) not in chosen and (x,y,(z+1)%L) not in chosen)
        require(8*len(chosen)==L**3)
        print("active edges",L,len(chosen))


def reserved():
    # Two non-identical target rows on two columns, then two fair bits.
    states=list(product((-1,1),repeat=2))
    p=(F(1,5),F(-3,7))
    law={x:prod((1+r*s[0]*s[1])/4 for r,s in zip(p,x))
         for x in product(states,repeat=2)}
    for d in states:
        def recover(x):
            return tuple(d[i]*prod(row[i] for row in x) for i in range(2))
        data={}
        for x in law:
            for r in states:
                d0=tuple(prod(row[i] for row in x)*r[i] for i in range(2))
                if d0==d:
                    require(r==recover(x))
                    data[x]=law[x]/4
        require(sum(data.values())==F(1,4))
        require({x:4*v for x,v in data.items()}==law)
        for x in law:
            for pos in range(2):
                y=tuple(row if j!=pos else tuple(-s for s in row) for j,row in enumerate(x))
                require(law[x]==law[y] and recover(y)==tuple(-s for s in recover(x)))
    print("fixed product laws",len(states),"target configurations",len(law))
    # Rational certificate for s=c0/L and 2 alpha < sqrt(xi).
    # rho < 6/25, 1/(4 sqrt(2)) < 1/5.
    rho=F(6,25)
    require(F(19,28)**2/8 < rho**2)
    xi=(F(1,4)-rho)/3
    alpha=F(1,40)
    c0=F(1,20)
    require(rho/(1-c0/5)<rho+xi and 4*alpha**2<xi)
    print("axial sufficient parameters",xi,alpha,c0)


if __name__ == "__main__":
    frames()
    edges()
    reserved()
