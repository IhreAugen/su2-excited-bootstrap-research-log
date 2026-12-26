"""A neutral bridge. Rational, full-space residuals for two eigenvectors and a resolvent."""
from fractions import Fraction as Q
from math import isqrt

N=16
UNIT=10**36
S=Q(9,4)


def require(ok,which):
    if not ok:
        raise ArithmeticError(which)


def t(n):
    return n*(n+2)


def root(x):
    require(x>=0,'norm')
    return Q(isqrt(x.numerator*UNIT**2//x.denominator)+1,UNIT)


def rnd(x):
    return Q(round(x*UNIT),UNIT)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def norm(x):
    return root(dot(x,x))


def display(lo,hi,places=18):
    def render(n):
        a,b=divmod(abs(n),10**places)
        return ('-' if n<0 else '')+str(a)+'.'+str(b).zfill(places)
    require(lo<=hi,'endpoints')
    return '['+render((lo*10**places).__floor__())+', '+render((hi*10**places).__ceil__())+']'


def guess(j,x):
    # Eliminate all but site j. Used only for proposing the vectors.
    d=[t(k)-x for k in range(N+1)]
    for k in range(N,j,-1):
        d[k-1]-=1/(4*d[k])
    if j:
        d[j]-=1/(4*d[0])
    return d


def state(j):
    a,b=(Q(2),Q(4)) if j else (Q(-1),Q(0))
    for _ in range(118):
        x=(a+b)/2
        if guess(j,x)[j]>0:
            a=x
        else:
            b=x
    x=(a+b)/2
    d=guess(j,x)
    v=[Q()]*(N+1)
    v[j]=Q(1)
    if j:
        v[0]=1/(2*d[0])
    for k in range(j+1,N+1):
        v[k]=v[k-1]/(2*d[k])
    scale=norm(v)
    v=[rnd(z/scale) for z in v]
    # Only the following residual, including the first omitted coordinate, is certified.
    res=[(t(i)-x)*v[i]-((v[i-1] if i else 0)+(v[i+1] if i<N else 0))/2
         for i in range(N+1)]
    res.append(-v[-1]/2)
    err=norm(res)
    require(abs(dot(v,v)-1)<Q(1,10**33) and err<Q(1,10**20),'trial quality')
    # The min-max intervals are [-1,0], [2,4], [7,9], ...
    require((2<x-2*err and x+2*err<4) if j else (-1<x-2*err and x+2*err<0),
            'identification')
    require((x>3 if j else x<0),'complement at least 1 away')
    angle=abs(dot(v,v)-1)+2*err+2*err**2
    print('level',j,display(x-2*err,x+2*err,19),'residual <=',display(0,err,25))
    return x,v,2*err,angle


def basis(n):
    return [(k,j) for k in range(n+1) for j in (0,1) if k or not j]


def act(n,j):
    # Ordinary, unnormalized tangent vector has norm squared t(n).
    yield (n,j),Q(t(n))+Q(3-4*j,4)
    if not j:
        if n:
            yield (n,1),Q(-1,2)
            yield (n-1,0),Q(-1,2)
        yield (n+1,0),Q(-1,2)
    else:
        yield (n,0),Q(-t(n),2)
        yield (n+1,1),Q(-n,2*(n+1))
        if n>1:
            yield (n-1,1),Q(-n-2,2*(n+1))


def weighted(r):
    return root(sum((t(n) if j else 1)*c*c for (n,j),c in r.items()))


def resolvent(x,v):
    indices=basis(N)
    index={a:i for i,a in enumerate(indices)}
    size=len(indices)
    A=[[Q()]*(size+1) for a in indices]
    for a,i in index.items():
        A[i][i]+=S-x
        A[i][-1]=v[a[0]] if not a[1] else Q()
        for b,c in act(*a):
            if b in index:
                A[index[b]][i]+=c
    for i in range(size):
        require(A[i][i]>0,'pivot')
        for k in range(i+1,size):
            if A[k][i]:
                u=A[k][i]/A[i][i]
                for j in range(i,size+1):
                    A[k][j]-=u*A[i][j]
    z=[Q()]*size
    for i in reversed(range(size)):
        z[i]=(A[i][-1]-dot(A[i][i+1:size],z[i+1:]))/A[i][i]
    w={a:rnd(z[i]) for a,i in index.items()}
    res={a:Q() for a in basis(N+1)}
    for a,c in w.items():
        res[a]+=(S-x)*c-(v[a[0]] if not a[1] else 0)
        for b,h in act(*a):
            res[b]+=h*c
    return [w[k,0] for k in range(N+1)],weighted(w),weighted(res)


def run():
    x,v,dx,dv=state(0)
    y,u,dy,du=state(1)
    col,r,res=resolvent(x,v)
    err=(dv+res+dx*r)/(S+Q(3,5))
    require(err<Q(1,10**20),'inverse error')
    amp=dot(col,u)
    radius=err+du*r
    require(amp>radius and u[1]>0 and v[0]>0,'strict overlap')
    # Remaining integrated covariance after subtracting vacuum and first pole.
    rem=[a-dot(v,col)*b-dot(u,col)*c for a,b,c in zip(col,v,u)]
    error=err+3*r*(du+dv)
    lo,hi=amp-radius,amp+radius
    total=(max(0,norm(rem)-error-Q(1,UNIT))**2,(norm(rem)+error)**2)
    print('neutral exponent',display(y-x-dx-dy,y-x+dx+dy,18))
    print('resolvent residual',display(0,res,25))
    print('integrated overlap',display(lo,hi,20))
    print('integrated pole mass',display(lo*lo,hi*hi,23))
    print('remaining mass',display(*total,places=24))
    require(hi**2<Q(1,10**5) and total[1]<Q(1,10**6),'weak comparison')


if __name__=='__main__':
    run()
