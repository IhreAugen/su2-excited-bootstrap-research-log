"""Rational all-order budgets for the uniform scalar minimum. See BOUND.md."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
from band import a_data,require

R=Q(1,10)
N=44
FIRST=Q(115,21)


def conv(a,b,n,start=1):
    return sum((a[i]*b[n-i] for i in range(start,n)),Q())


def majorants(norms):
    """Indices include R^n. No floating point enters any inequality."""
    a,b=a_data(R,N)
    ret=[0,R/12,*a[2:]]
    alpha=R/12+b-a[1]
    c=[Q(),Q(),Q(71,420)*R**2]
    u=[1,R/9*(Q(9,4)*Q(8,5)+9*(3+Q(13,7)))]
    ell=[0]
    high=[0]
    h=[0]
    d=[0]
    for n in range(1,N+1):
        if n>=3:
            cap=3*sum(ret[i]*u[n-i]*(Q(1,2) if i%2==0 and i<n else 1)
                      for i in range(1,n+1))
            c.append(0 if n%2 else cap)
        ell.append(a[n]/16+2*conv(a,ell,n))
        high.append((a[n]/16 if n>=2 else 0)+conv(ret,ell,n)+2*conv(a,high,n))
        h.append(0 if n%2 else 32*(high[n]+conv(u,high,n))+conv(u,ell,n))
        swap=conv(h,c,n)+conv(h,d,n)
        if n in norms:
            d.append(norms[n]*R**n)
            c[n]=min(c[n],d[n]+swap)
        else:
            d.append(c[n]+swap)
        require(d[n]<=c[n]+swap,('head compatibility',n))
        if n>=2:
            u.append(FIRST*R*u[-1]+6*(a[n]+conv(a,u,n,2))+Q(2,3)*conv(c,u,n))
    # Prove supersolutions by adding the head exactly and bounding only the tail.
    x=Q(11,5)
    C=Q(3,50)
    paid=3*sum(ret[i]*u[j] for i in range(1,N+1) for j in range(N+1-i))
    c_next=sum(c)+3*alpha*(1+x)-paid
    u_next=u[1]+FIRST*R*x+6*(b-a[1])*(1+x)+Q(2,3)*C*x
    require(sum(u)-1<=x and sum(c)<=C and c_next<=C and u_next<=x,
            ('graph',float(c_next),float(u_next)))
    el=b/16/(1-2*b)
    hi=((b-a[1])/16+alpha*el)/(1-2*b)
    H=32*hi*(1+x)+el*x
    require(H<1,'magnetic Gram')
    M=C*(1+H)/(1-H)
    require(sum(d)<=M and sum(h)<=H,'magnetic budget')
    return c,d,(b,x,C,H,M,alpha,c_next,u_next)


def upper(x,places=12):
    scale=10**places
    z=-(-x.numerator*scale//x.denominator)
    return f'{z//scale}.{z%scale:0{places}d}'


def run(path,scalar,r):
    norms={}
    weighted={}
    sums={}
    with path.open() as f:
        for raw in csv.DictReader(f):
            n=int(raw['n'])
            require(n>=2 and n%2==0 and n not in norms and 2*int(raw['maxdist'])<=n,n)
            norms[n]=Q(raw['norm'])
            weighted[n]=Q(raw['offsite_squared'])
            sums[n]=Q(raw['constant'])
    require(set(norms) and max(norms)<=N and list(norms)==list(range(2,max(norms)+1,2)) and
            norms[2]==Q(71,420) and weighted[2]==Q(1,7),'leading comparison')
    energy={}
    with scalar.open() as f:
        for raw in csv.DictReader(f):
            energy[int(raw['order'])]=Q(raw['gap'])
    require(all(-energy[n]==x for n,x in sums.items()) and energy[0]==3,'uniform component')
    last=max(energy)
    require(list(energy)==list(range(0,last+1,2)) and last<=N-2,'energy orders')
    c,d,(b,x,C,H,M,alpha,c_next,u_next)=majorants(norms)
    t=r/R
    require(0<t<1 and (N+2)**2*t<=(N+1)**2,'decreasing distant tail')
    cutoff=Q(10,3)
    require(3+C<cutoff,'graph below cutoff')
    exclusion=(FIRST*R+6*(b-Q(4,3)*R)+2*x*alpha)/(1-Q(2,3)*(cutoff-3))
    print('R',R,'head',N,'rho',r,'spectrum through',last,'spatial through',max(norms))
    print('b x C H M alpha',*(upper(v) for v in (b,x,C,H,M,alpha)))
    print('graph C x next',upper(c_next),upper(u_next))
    print('high exclusion through',cutoff,upper(exclusion))
    nonflat=Q(79,100)
    tail=sum(d[n]*nonflat**n for n in range(4,N+1))+(M-sum(d))*nonflat**(N+1)
    loss=42*tail/(nonflat*R)**2
    print('no flat sheet through',nonflat*R,upper(loss))
    require(loss<1,'separated momenta')
    terms=[]
    for n in range(4,N+1):
        terms.append(weighted[n]*r**n if n in weighted else d[n]*t**n*Q(n*n,4))
    known=sum(terms[:max(norms)-3])
    middle=sum(terms)-known
    far=(M-sum(d))*t**(N+1)*Q((N+1)**2,4)
    scale=Q(21,2)/r**2
    print('dispersion / leading: measured intermediate far total',
          *(upper(scale*v) for v in (known,middle,far,sum(terms)+far)))
    require(exclusion<1 and scale*(sum(terms)+far)<1,'comparison failed')
    print('r energy partial absolute_tail lower upper (outward-rounded)')
    for z in sorted({v for v in (Q(1,100),Q(1,50),Q(3,100),Q(1,25),Q(1,20),r) if v<=r}):
        m=sum(w*z**n for n,w in energy.items())
        err=sum(c[n]*(z/R)**n for n in range(last+2,N+1))+(C-sum(c))*(z/R)**(N+1)
        print(z,f'{float(m):.14f}',upper(err,19),upper(m-err-Q(1,10**15),15),upper(m+err,15))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spatial',type=Path,default=Path('spatial-ten/spatial_norms.csv'))
    parser.add_argument('--scalar',type=Path,default=Path('scalar.csv'))
    parser.add_argument('--rho',type=Q,default=Q(129,2000))
    args=parser.parse_args()
    run(args.spatial,args.scalar,args.rho)
