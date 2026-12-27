"""A separate coefficient verifier with no imports from the main programs.
All finite coefficients omit R^n. The renewal is solved as a delay equation.
The norms and the two column tables remain shared mathematical inputs.
"""
from fractions import Fraction as F
from pathlib import Path
from csv import DictReader

base=Path(__file__).resolve().parent
zero=F(0)


def ok(statement,label):
    if not statement:
        raise ArithmeticError(label)


def coefficients(top):
    with (base/'spatial_norms.csv').open() as f:
        norm={int(r['n']):(F(r['norm']),F(r['offsite_squared'])) for r in DictReader(f)}
    powers=[[F(x) for x in row.split()[1:]] for row in
            (base/'power.txt').read_text().splitlines()[2:15]]
    marked=[F(line.split()[-1]) for line in (base/'slices.txt').read_text().splitlines()]
    # Use the exact first-order column instead of its rounded upper bound.
    marked[1]=F(184,35)
    q=[zero,F(4,3),F(161,117),F('2.609'),F('5.835'),F('14.186'),F('36.46')]
    for k in range(7,top+1):
        q.append(sum(q[i]*q[-i] for i in range(1,k)))
    # Accumulate right sides by propagating completed columns forward.
    l,t,s,j,d,b,u,y,g=[[zero]*(top+1) for _ in range(9)]
    u[0]=y[0]=F(1)
    for k in range(1,top+1):
        l[k]+=q[k]/16
        if k>=2:
            t[k]+=q[k]/64
        if k%2==0:
            j[k]+=32*t[k]
            s[k]+=q[k]/4
            if k==2:
                s[k]=F(71,420)
            exchange=sum(j[i]*(s[k-i]+d[k-i]) for i in range(1,k))
            if k in norm:
                d[k]=norm[k][0]
                s[k]=min(s[k],d[k]+exchange)
                ok(d[k]<=s[k]+exchange,('magnetic bound',k))
            else:
                d[k]=s[k]+exchange
        else:
            j[k]=s[k]=zero
        folded=F(2,3)*sum(u[i]*s[k-i] for i in range(1,k))
        if k<=5:
            b[k]=F(24,5)*b[k-1]+folded
            b[k]+=F(9,2)*sum(q[i]*b[k-i] for i in range(2,k))
            u[k]=y[k]=marked[k]+b[k]
            if k==5:
                g[k]=u[k]
        else:
            g[k]=5*q[k]+folded+F(9,2)*sum(q[i]*u[k-i] for i in range(2,k))
            for kind,target in enumerate((u,y)):
                target[k]=sum(powers[h][kind]*g[k-h] for h in range(min(12,k-4)))
                if k>=17:
                    target[k]+=powers[12][kind]*u[k-12]
            ok(0<=y[k]<=u[k],('terminal',k))
        for i in range(1,top+1-k):
            l[k+i]+=2*q[i]*l[k]
            t[k+i]+=2*q[i]*t[k]
            if i==1:
                t[k+i]+=l[k]/12
                s[k+i]+=y[k]/4
            else:
                t[k+i]+=l[k]*q[i]/8
                s[k+i]+=3*u[k]*q[i]/8
            j[k+i]+=(32*t[k]+l[k])*u[i] if i<=k else 0
            if i<k:
                j[k+i]+=(32*t[i]+l[i])*u[k]
    return norm,powers,q,s,j,d,u,g


def main():
    n=76
    norm,power,a,c,h,d,u,g=coefficients(n)
    r=F(3,20)
    x,C=F('2.8'),F('0.025')
    # A deliberately looser vacuum majorant. Verify it against the residual.
    B=F('0.244912')
    def val(seq,lo=0,hi=n,at=r):
        return sum(seq[k]*at**k for k in range(lo,hi+1))
    A=val(a,1,6)
    trunc=sum(a[k]*a[i]*r**(k+i) for k in range(1,7) for i in range(1,7) if k+i<=6)
    ok(val(a)<=B<F(1,2) and B**2-trunc<=B-A,'vacuum supersolution')
    q=B-r*F(4,3)
    beta=r/12+q/8
    def kernel(z):
        denom=1-power[-1][0]*z**12
        ok(denom>0,'block-series denominator')
        return sum(z**i*p[0] for i,p in enumerate(power[:-1]))/denom
    # Tail of the return product, split according to degree of the graph column.
    tail=beta*(x-val(u,1))
    for k in range(n+1):
        allowance=beta
        if k<n:
            allowance-=r/12+val(a,2,n-k)/8
        ok(allowance>=0,'partial convolution')
        tail+=allowance*u[k]*r**k
    ok(val(c)+3*tail<=C,'return')
    tail=5*(B-val(a,1,5))+F(9,2)*q*(x-val(u,1,3))
    for k in range(1,4):
        tail+=F(9,2)*u[k]*r**k*(B-val(a,1,5-k))
    tail+=F(2,3)*C*(x-val(u,1,3))
    for k in range(1,4):
        tail+=F(2,3)*u[k]*r**k*(C-val(c,1,5-k))
    ok(val(u,1)<=x and val(u,1,4)+kernel(r)*(g[5]*r**5+tail)<=x,'column')
    el=B/(16-32*B)
    H=x*el+(1+x)*(q/2+32*beta*el)/(1-2*B)
    D=C*(1+H)/(1-H)
    ok(val(h)<=H<1 and val(d)<=D,'Gram')
    cutoff=F(76,25)
    eta=F(3,2)/(F(9,2)-cutoff)
    ok(cutoff>3+C and eta*kernel(eta*r)*(q*F(9,2)+2*x*beta)<1,'elimination')
    print('unscaled order',n,'vacuum',B,'renewal and complement verified')
    for endpoint,dispersion in ((F(1017,10000),True),(F(613,5000),False)):
        t=endpoint/r
        k=n+1
        # The envelope is scaled at r. Individual coefficients above are unscaled.
        remainder=(D-val(d))*t**k
        if dispersion:
            ok((k+1)**2*t<=k*k,'distance weight')
            loss=remainder*k*k/4
            loss+=sum((norm[j][1]*endpoint**j if j in norm else d[j]*endpoint**j*j*j/4)
                      for j in range(4,n+1))
            loss*=F(21,2)/endpoint**2
        else:
            loss=(val(d,4,n,endpoint)+remainder)*42/endpoint**2
        ok(loss<1,'low spectrum')
        print('endpoint',endpoint,'ratio times 10^9 ceiling',-(-10**9*loss//1))
    with (base/'scalar.csv').open() as f:
        spectral={int(row['order']):F(row['gap']) for row in DictReader(f)}
    rows=(base/'refined.txt').read_text().splitlines()[7:]
    ok(len(rows)==6,'reported intervals')
    for row in rows:
        v,m,e,lo,hi=map(F,row.split())
        y=sum(z*v**k for k,z in spectral.items())
        err=val(c,14,n,v)+(C-val(c))*(v/r)**(n+1)
        ok(y>=m and y-m<F(1,10**18) and 0<=err<=e,'scalar central value')
        ok(lo<=y-err<=y+err<=hi and hi-lo<2*err+F(2,10**16),'outward rounding')
    print('checked scalar enclosures',len(rows))


if __name__=='__main__':
    main()
