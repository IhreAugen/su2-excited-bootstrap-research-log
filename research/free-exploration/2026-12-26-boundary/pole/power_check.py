"""Check the certificate as inequalities without calling its update code.
Use the two quantile couplings, all ordered faces and unrounded rational
energy multipliers throughout. A witness can be tested independently.
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm,prod
from pathlib import Path
from functools import lru_cache


def require(ok,message):
    if not ok:
        raise ArithmeticError(message)


@lru_cache(None)
def pair(a,b):
    # Count common/separate lower interval intersections for a uniform quantile.
    m=lcm(2*a+2,2*b+2)
    down=a*(m//(2*a+2))
    other=b*(m//(2*b+2))
    laws=[]
    for flip in (False,True):
        d={}
        for x in range(m):
            k=a-1 if x<down else a+1
            y=m-1-x if flip else x
            j=b-1 if y<other else b+1
            v=k*(k+2)+j*(j+2)
            d[v]=d.get(v,0)+1
        laws.append(d)
    return m,laws


def joint(a,b,c,d):
    x,l=pair(a,b)
    y,r=pair(c,d)
    plans=[]
    for m,n in product(l,r):
        rows={}
        for i,j in product(m,n):
            rows[i+j]=rows.get(i+j,0)+m[i]*n[j]
        require(sum(rows.values())==x*y,'joint probability')
        plans.append(tuple(rows.items()))
    return x*y,tuple(set(plans))


def check(path):
    lines=path.read_text().splitlines()
    tags=lines[0].split()
    scale=int(tags[-1])
    rows=[r.split() for r in lines[2:] if r.startswith('U ')]
    limits={int(r[1]):list(map(int,r[2:])) for r in rows}
    states=[18,*range(24,97)]
    require(sorted(limits)==states and len(rows)==len(states),'energies')
    require(all(len(v)==26 and v[0]==scale and v[1]==scale*int(k in (18,24,26,32))
                for k,v in limits.items()),'initial state')
    for j in range(13):
        k,x,y=map(Q,lines[j+2].split())
        require(k==j and [x,y]==[Q(max(v[2*j+h] for v in limits.values()),scale) for h in (0,1)],
                ('reported bounds',j))
    common=lcm(*(x-12 for x in states))
    exact={x:[v*x*(common//(x-12)) for v in row] for x,row in limits.items()}
    for j in range(24):
        high=3*common*limits[96][j+2]
        require(all(8*exact[x][j]<=high for x in states if x>=60),'all high inputs')
    count=0
    best=[Q(0)]*24
    for s in product(range(9),repeat=4):
        y=sum(v*(v+2) for v in s)
        if not 0<y<96:
            continue
        numa,one=joint(*s)
        numb,two=joint(s[1],s[2],s[3],s[0])
        for u in states[:-1]:
            if u<y:
                continue
            count+=1
            def prepare(plans):
                out=[]
                for line in plans:
                    row=[]
                    for z,n in line:
                        level=u-y+z
                        if level==18 or level>=24:
                            row.append((abs(y+12-z)*n,exact[min(level,96)]))
                    out.append(row)
                return out
            a=prepare(one)
            b=prepare(two)
            den=9*y*y*common**2*numa*numb
            for j in range(24):
                def score(plans):
                    return max(sum(c*f[j] for c,f in row) for row in plans)
                # |E-E'+3|/2 in ordinary energy units, including 4 incidences per leg.
                num=64*score(a)*score(b)
                bound=den*limits[u][j+2]**2
                require(num<=bound,(s,u,j,num,bound))
                if bound and num*best[j].denominator>bound*best[j].numerator:
                    best[j]=Q(num,bound)
    print('ordered energy profiles',count,'updates',24*count,'high levels',24*37)
    print('tightest squared ratios, rounded down in parts per billion')
    for j in range(0,24,2):
        print(j//2+1,*(int(10**9*q) for q in best[j:j+2]))
    require(any(q==1 for q in best),'no saturation')


if __name__=='__main__':
    check(Path(__file__).with_name('power.txt'))
