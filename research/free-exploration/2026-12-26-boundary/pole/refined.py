"""Exact renewal estimates at free energy three. See RENEWAL.md.
The power bound table, two free-column tables and spatial norm file are inputs.
Run power_check.py, audit.py and the two rooted-column computations separately.
"""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
from band import a_data,require
from certificate import conv,upper

R=Q(3,20)
N=76
X=Q(14,5)
C=Q(1,40)
CUT=Q(76,25)
ROOT=Path(__file__).resolve().parent


def power_data(path):
    full=[]
    terminal=[]
    lines=path.read_text().splitlines()
    for n in range(13):
        j,x,y=lines[n+2].split()
        require(n==int(j) and 0<Q(y)<=Q(x),'power table')
        full.append(Q(x))
        terminal.append(Q(y))
    require(full[0]==terminal[0]==1 and full[1]==Q(24,5),'first step')
    return full,terminal


def column_data(folder):
    lines=(folder/'rooted.txt').read_text().splitlines()
    first=[]
    for line in lines:
        if line.startswith('order '):
            _,n,_,m,_,x,_,_=line.split()
            first.append((int(n),int(m),Q(x)))
    independent=[]
    for line in (folder/'slices.txt').read_text().splitlines():
        n,_,m,x=line.split()
        independent.append((int(n),int(m),Q(x)))
    require(first==independent and [r[0] for r in first]==list(range(6)),'marked sources')
    return [v*R**n for n,_,v in first]


def spatial_data(folder):
    norms={}
    energy={}
    with (folder/'scalar.csv').open() as f:
        for row in csv.DictReader(f):
            n=int(row['order'])
            require(n not in energy,'energy order')
            energy[n]=Q(row['gap'])
    with (folder/'spatial_norms.csv').open() as f:
        for row in csv.DictReader(f):
            n=int(row['n'])
            require(n not in norms and 2*int(row['maxdist'])<=n,'distance')
            require(-energy[n]==Q(row['constant']),'constant eigenvalue')
            norms[n]=(Q(row['norm']),Q(row['offsite_squared']))
    require(list(norms)==list(range(2,13,2)) and list(energy)==[0,*norms],'orders')
    require(energy[0]==3 and norms[2]==(Q(71,420),Q(1,7)),'second order')
    return norms,energy


def transfer(full,terminal):
    m=len(full)-1
    def phi(z):
        require(full[m]*z**m<1,'powers do not contract')
        return sum(full[j]*z**j for j in range(m))/(1-full[m]*z**m)
    def coeff(k):
        b,i=divmod(k,m)
        return R**k*full[i]*full[m]**b
    U=[coeff(n) for n in range(N+1)]
    V=[terminal[n]*R**n if n<m else terminal[m]*R**m*coeff(n-m) for n in range(N+1)]
    require(all(0<v<=u for u,v in zip(U,V)) and sum(U)<=phi(R),'kernel')
    return U,V,phi


def bounds(folder,norms):
    a,b=a_data(R,N)
    ret=[0,R/12,*[v/8 for v in a[2:]]]
    alpha=R/12+(b-a[1])/8
    full,low,phi=transfer(*power_data(folder/'power.txt'))
    v=column_data(folder)
    first=R/9*(Q(9,4)*Q(8,5)+9*(3+Q(13,7)))
    require(v[0]==1 and first<=v[1],'leading column')
    v[1]=first
    c=[0,0,Q(71,420)*R**2]
    u=[1,first]
    back=u.copy()
    diff=[0,0]
    source=[0,0]
    ell=[0]
    high=[0]
    h=[0]
    d=[0]
    for n in range(1,N+1):
        if n>=3:
            cap=3*(ret[1]*back[n-1]+conv(ret,u,n,2)+a[n]/12)
            c.append(0 if n%2 else cap)
        ell.append(a[n]/16+2*conv(a,ell,n))
        high.append((a[n]/64 if n>=2 else 0)+conv(ret,ell,n)+2*conv(a,high,n))
        h.append(0 if n%2 else 32*(high[n]+conv(u,high,n))+conv(u,ell,n))
        swap=conv(h,c,n)+conv(h,d,n)
        if n in norms:
            d.append(norms[n][0]*R**n)
            c[n]=min(c[n],d[n]+swap)
        else:
            d.append(c[n]+swap)
        require(d[n]<=c[n]+swap,('magnetic conversion',n))
        if n==1:
            continue
        forcing=Q(2,3)*conv(c,u,n)
        source.append(5*a[n]+Q(9,2)*conv(a,u,n,2)+forcing)
        if n<=5:
            diff.append(full[1]*diff[-1]+Q(9,2)*conv(a,diff,n,2)+forcing)
            u.append(v[n]+diff[n])
            back.append(u[n])
        else:
            def restart(kernel):
                return kernel[n-5]*u[5]+sum(kernel[j]*source[n-j] for j in range(n-5))
            u.append(restart(full))
            back.append(restart(low))
    # The paid prefix is the exact prefix of a scalar majorant, not of a physical series.
    paid=3*sum(ret[i]*u[j] for i in range(1,N+1) for j in range(N+1-i))
    c_next=sum(c)+3*alpha*(1+X)-paid
    src_next=(b-a[1])*(5+Q(9,2)*X)+Q(2,3)*C*X-sum(source[2:6])
    u_next=sum(u[1:5])+phi(R)*(u[5]+src_next)
    print('radius head x C cut',R,N,X,C,CUT)
    print('vacuum alpha first kernel',*(upper(z) for z in (b,alpha,first,phi(R))))
    print('graph head x C next x C',*(upper(z) for z in (sum(u)-1,sum(c),u_next,c_next)))
    require(sum(c)<=C and sum(u)-1<=X and c_next<=C and u_next<=X,'graph')
    el=b/16/(1-2*b)
    hi=((b-a[1])/64+alpha*el)/(1-2*b)
    H=32*hi*(1+X)+el*X
    require(sum(h)<=H<1,'magnetic Gram')
    M=C*(1+H)/(1-H)
    require(sum(d)<=M,'magnetic total')
    eta=1/(1-Q(2,3)*(CUT-3))
    loss=eta*phi(eta*R)*(Q(9,2)*(b-a[1])+2*X*alpha)
    print('Gram H magnetic M high exclusion',*(upper(z) for z in (H,M,loss)))
    require(3+C<CUT and loss<1,'high complement')
    return c,d,M


def compare(q,ac,norms,d,M):
    t=q/R
    s=ac/R
    require(0<t<=s<1 and (N+2)**2*t<=(N+1)**2,'far terms')
    flat=42*(sum(d[n]*s**n for n in range(4,N+1))+(M-sum(d))*s**(N+1))/ac**2
    terms=[norms[n][1]*q**n if n in norms else d[n]*t**n*Q(n*n,4) for n in range(4,N+1)]
    known=sum(terms[:max(norms)-3])
    middle=sum(terms)-known
    far=(M-sum(d))*t**(N+1)*Q((N+1)**2,4)
    print('absence of flat branches',ac,upper(flat))
    print('dispersion',q,'direct middle far sum',
          *(upper(Q(21,2)*w/q**2) for w in (known,middle,far,sum(terms)+far)))
    return flat<1 and Q(21,2)*(sum(terms)+far)<q**2


def floor_decimal(z,places):
    scale=10**places
    return upper(Q((z.numerator*scale)//z.denominator,scale),places)


def intervals(r,c,energy):
    last=max(energy)
    print('r partial (floor) absolute tail (ceiling) lower upper')
    for q in sorted({v for v in (Q(1,100),Q(1,20),Q(129,2000),Q(2,25),Q(1,10),r) if v<=r}):
        m=sum(w*q**n for n,w in energy.items())
        t=q/R
        error=sum(c[n]*t**n for n in range(last+2,N+1))+(C-sum(c))*t**(N+1)
        print(q,floor_decimal(m,18),upper(error,20),floor_decimal(m-error,16),upper(m+error,16))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rho',type=Q,default=Q(1017,10000))
    parser.add_argument('--ac',type=Q,default=Q(613,5000))
    args=parser.parse_args()
    norms,energy=spatial_data(ROOT)
    c,d,M=bounds(ROOT,norms)
    require(compare(args.rho,args.ac,norms,d,M),'insufficient comparison bound')
    intervals(args.rho,c,energy)
