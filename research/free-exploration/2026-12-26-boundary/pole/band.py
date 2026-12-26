"""Positive scalar majorants for the invariant graph, magnetic response and dispersion."""
from fractions import Fraction as Q


def require(ok,where):
    if not ok:
        raise ArithmeticError(where)


def ceil(x,den=10**8):
    return Q(-(-x.numerator*den//x.denominator),den)


def a_data(R,N):
    raw=[0,Q(4,3),Q(161,117),Q(2609,1000),Q(5835,1000),Q(14186,1000),Q(3646,100)]
    terms=[x*R**i for i,x in enumerate(raw)]
    s=sum(terms)
    res=sum(c*d for i,c in enumerate(terms) for j,d in enumerate(terms) if i+j>6)
    lo,hi=0,10**10
    while hi-lo>1:
        k=(lo+hi)//2
        b=Q(k,2*10**10)
        if b>=s and (b-s)*(1-b-s)>=res:
            hi=k
        else:
            lo=k
    b=Q(hi,2*10**10)
    require(s<b<Q(1,2) and (b-s)*(1-b-s)>=res,'vacuum')
    for n in range(7,N+1):
        terms.append(sum(terms[i]*terms[n-i] for i in range(1,n)))
    require(sum(terms)<=b,'partial q')
    return terms,b


def graph(R,N=20):
    a,b=a_data(R,N)
    t=a[1]
    alpha=[0,R/12,*a[2:]]
    ret=R/12+(b-t)
    c=[0,0]
    u=[1,R/9*(Q(9,4)*Q(8,5)+9*(3+Q(13,7)))]
    for n in range(2,N+1):
        if n==2:
            c.append(Q(71,420)*R**2)
        elif n%2 and n<=45:
            c.append(0)
        else:
            c.append(3*sum(alpha[i]*u[n-i]*
                            (Q(1,2) if i%2==0 and i<n and i<=46 else 1) for i in range(1,n+1)))
        u.append(Q(34,7)*t*u[-1]+6*sum(a[i]*u[n-i] for i in range(2,n+1))+
                 Q(2,3)*sum(c[i]*u[n-i] for i in range(2,n)))
    base=sum(c)
    paid=sum(3*alpha[i]*u[j] for i in range(1,N+1) for j in range(N+1-i))
    def cost(x):
        D=ceil(base+3*ret*(1+x)-paid)
        y=u[1]+Q(34,7)*t*x+6*(b-t)*(1+x)+Q(2,3)*D*x
        return (D,ceil(y))
    x=ceil(sum(u[1:]))
    for _ in range(1000):
        D,y=cost(x)
        if y<=x:
            break
        x=y
        if x>20:
            return None
    if y>x:
        return None
    require(x>=sum(u[1:]) and D>=sum(c),'graph lower check')
    gap=(3+D)*Q(2,9)+2*b+Q(2,3)*x*ret
    ell=b/16/(1-2*b)
    err=24*((b-t)/16+2*b*ell+x*ell)
    if err>=Q(3,4):
        M=None
    else:
        M=ceil(D*(Q(3,4)+err)/(Q(3,4)-err))
    return b,x,D,gap,err,M


def scan():
    for i in (70,75,78,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96):
        R=Q(i,1000)
        data=graph(R)
        if data is None:
            print(i,'no supersolution')
            continue
        print(i,*(f'{float(x):.9f}' if x is not None else '-' for x in data))


if __name__=='__main__':
    scan()
