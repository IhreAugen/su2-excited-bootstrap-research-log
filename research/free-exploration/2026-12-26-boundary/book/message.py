"""Infinite-tail verification by a contraction in the coefficient graph norm."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import json
import sys


def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def e4(m):
    i,j,k=m
    return sum(b*d*(d+2) for b,d in [(1,i+j),(3,i+k),(3,j+k)])


def shift(m,i,j):
    v=list(m)
    v[i]-=1
    v[j]-=1
    if i!=j:
        v[3-i-j]+=1
    return tuple(v)


def add(out,v,lo,hi):
    if v!=(0,0,0):
        a,b=out.get(v,(0,0))
        out[v]=(a+lo,b+hi)


def image(rows,D):
    """Interval numerator of the Duhamel update multiplied by 4*D^2."""
    # Direct contractions count the slow z once, fast x,y three times.
    pos=[(i,j,(4,4,6)[i] if i==j else (1 if i+j==1 else 3)) for i,j in product(range(3),repeat=2)]
    out={}
    add(out,(1,0,0),0,4*D*D)
    add(out,(0,1,0),0,4*D*D)
    for index,(a,l,u) in enumerate(rows):
        for i,j,c in pos:
            v=c*a[i]*(a[j]-(i==j))
            if v:
                add(out,shift(a,i,j),D*l*v,D*u*v)
        for it,(b,t,w) in enumerate(rows[:index+1]):
            m=tuple(x+y for x,y in zip(a,b))
            mult=1 if it==index else 2
            low=min(l*w,t*u)*mult
            high=max(l*t,u*w)*mult
            h=0
            for i,j,c in pos:
                v=c*a[i]*b[j]
                if v:
                    h+=v
                    add(out,shift(m,i,j),low*v,high*v)
            add(out,m,-high*h,-low*h)
    return out


def up(x,scale=10**12):
    return Q((x*scale).__ceil__(),scale)


def verify(filename):
    data=json.loads(Path(filename).read_text())
    rows=[((i,j,k),l,u) for i,j,k,l,u in data['rows']]
    D=data['D']
    box={v:(l,h) for v,l,h in rows}
    check(D>0 and len(rows)==len(box),'keys')
    for v,l,h in rows:
        check(min(v)>=0 and sum(v)>0 and l<=0<=h and
              all(type(z) is int for z in [*v,l,h,D]),'box')
    R=Q(9,8)
    nums=image(rows,D)
    res=Q(0)
    for m,(a,b) in nums.items():
        l,h=box.get(m,(0,0))
        # The time integral lies between 0 and the stationary ratio.
        e=max(0,l*D*e4(m)-a,b-h*D*e4(m))
        res+=R**sum(m)*e/(4*D**2)
    rho=up(res*9)
    # Only the first moments are needed to bound the derivative of the map.
    M=[sum(R**sum(p)*(sum(p)-p[i])*max(-l,h)/D for p,l,h in rows)+rho/3
       for i in (2,1,0)]
    check(all(e4((int(i==0),int(i==1),int(i==2)))>=12 for i in range(3)),'minimal energy')
    c=max((M[0]+3*M[1])/4,(M[0]+3*M[2])/4,(M[1]+M[2])/2)
    check((1+1/R)*c/2<=Q(3,4)/R,'contraction')
    check(res+rho/R<=rho,'mapping radius')
    print('candidate',len(rows),'residual <=',up(res),'radius',rho)
    print('moment bounds',*[up(x) for x in M],'c <=',up(c),'contraction',1/R)
    return {m:(Q(l,D),Q(h,D)) for m,(l,h) in box.items()},rho


if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('coefficients.json'))
