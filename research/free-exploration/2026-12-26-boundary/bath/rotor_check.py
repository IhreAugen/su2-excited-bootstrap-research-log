"""Evaluate all oscillator columns independently via GREAT CIRCLES on S^3."""
from itertools import product
from math import factorial, comb
from fractions import Fraction as Q
from rotor import column, metric


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def neg(a):
    return tuple(-x for x in a)


def mult(a,b):
    x,y,z=a
    p,q,r=b
    return x*p,x*q+y*p,x*r+2*y*q+z*p


def powers(t,d):
    out=[(1,0,0)]
    for i in range(d):
        out.append(mult(out[-1],t))
    return out


def spherical_values(T,W,n):
    # Each tuple is value, first derivative and second derivative.
    for i in [1,2,3]:
        x=(1,0,-1)
        y=(0,int(i==1),0)
        t=(T,W if i==1 else 0,-T)
        s=add((T*T+W*W,0,0),neg(mult(t,t)))
        yield powers(t,n),powers(s,n//2),x,y,add((T,0,0),neg(mult(t,x))),add((W,0,0),neg(mult(t,y)))


def audit(n):
    omega=Q(87,40)
    columns=[]
    for vector in [False,True]:
        for b in ([0,1] if vector else [0]):
            for k in range(n+1-b):
                for j in range((n-k-b)//2+1):
                    index=(b,k,j)
                    entries=column(index,vector,omega)
                    if max(d+i+2*l for d,i,l in entries)>n+1:
                        raise ValueError('degree')
                    scaled={key:int(40*v) for key,v in entries.items()}
                    if any(scaled[key]!=40*v for key,v in entries.items()):
                        raise ValueError('denominator')
                    columns.append((vector,index,scaled))
                    # Expand (z1^2+z2^2+z3^2)^j in monomials at x=(1,0,0,0).
                    norm=0
                    for i in range(j+1):
                        for l in range(j+1-i):
                            r=j-i-l
                            norm+=comb(j,i)**2*comb(j-i,l)**2*factorial(2*i)*factorial(2*l)*factorial(2*r)*(3*(2*i+1) if b else 1)
                    if norm*factorial(k)!=metric(index):
                        raise ArithmeticError(index)
    count=0
    for T,W in product(range(n+2),repeat=2):
        paths=list(spherical_values(T,W,n))
        for vector,(b,k,j),entries in columns:
            second=[0,0]
            for t,s,x,y,u,v in paths:
                p=mult(t[k],s[j])
                if not vector:
                    second[0]+=p[2]
                else:
                    second[0]+=mult(u if b else x,p)[2]
                    second[1]+=mult(v if b else y,p)[2]
            direct=[-10*z for z in second]
            # At x=e0 the remaining part is the oscillator degree minus z0+d/dz0.
            direct[b]+=(87*(k+2*j+b)*T**k-40*(T**(k+1)+k*T**max(k-1,0)))*W**(2*j+b)
            given=[0,0]
            for (c,d,l),v in entries.items():
                given[c]+=v*T**d*W**(2*l+c)
            if given!=direct:
                raise ArithmeticError((T,W,vector,b,k,j,given,direct))
            count+=1
    print('Fock metrics and columns',len(columns),'grid',n+2,'degree <=',n+1,'comparisons',count)


if __name__=='__main__':
    audit(12)
