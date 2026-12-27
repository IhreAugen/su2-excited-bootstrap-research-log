"""A positive majorant for successive elementary insertions, in units of 4E.
Produce the power table from scratch. No fitted transition coefficients.
"""
from itertools import product
from math import isqrt,prod
from fractions import Fraction as Q

SCALE=10**8
CUTOFF=96
LEVELS=(18,*range(24,CUTOFF),CUTOFF)  # last bucket includes all higher energies
STEPS=12


def require(ok,where):
    if not ok:
        raise ArithmeticError(where)


def ceil(n,d):
    return -(-n//d)


def coupling(a,b,endpoint):
    """Numerators of the two-leg law with denominator 4(a+1)(b+1)."""
    d=4*(a+1)*(b+1)
    x=2*a*(b+1)
    y=2*b*(a+1)
    z=min(x,y) if endpoint else 0
    terms=[(a+b+4,z),(a+2-b,x-z),(b+2-a,y-z),(-a-b,d-x-y+z)]
    require(sum(t for _,t in terms)==d and all(t>=0 for _,t in terms),'local marginal')
    return [(g,r) for g,r in terms if r]


def mixtures(spin,u):
    out=[]
    for e,f in product((0,1),repeat=2):
        coeff={}
        for x,r in coupling(*spin[:2],e):
            for y,s in coupling(*spin[2:],f):
                k=x+y  # four times total Gamma multiplier
                a=u+12-2*k
                if (a==18 or a>=24) and k:
                    t=min(CUTOFF,a)
                    coeff[t]=coeff.get(t,0)+abs(k)*r*s
        out.append(tuple(coeff.items()))
    return out


def profiles():
    # The ignored off-square spins are unrestricted except for their energy.
    n=0
    while n*(n+2)<CUTOFF:
        n+=1
    for s in product(range(n),repeat=4):
        if not any(s) or any(s[j:]+s[:j]<s for j in (1,2,3)):
            continue
        square=sum(x*(x+2) for x in s)
        divisor=3*square*prod(x+1 for x in s)
        for u in LEVELS[:-1]:
            if square<=u:
                yield u,divisor,mixtures(s,u),mixtures(s[1:]+s[:1],u)


def advance(weight,profile_list):
    f={u:ceil(u*weight[u],u-12) for u in LEVELS}
    nxt={u:0 for u in LEVELS}
    nxt[CUTOFF]=ceil(8*max(f[u] for u in LEVELS if u>=60),3)
    def maximum(rows):
        return max(sum(x*f[u] for u,x in line) for line in rows)
    for u,d,black,white in profile_list:
        square=maximum(black)*maximum(white)
        if (nxt[u]*d)**2<square:
            nxt[u]=1+isqrt(square-1)//d
            require((nxt[u]*d)**2>=square,'outward root')
    return nxt


def build():
    rows=list(profiles())
    full=dict.fromkeys(LEVELS,SCALE)
    low={u:SCALE*int(u in (18,24,26,32)) for u in LEVELS}
    table=[(full,low)]
    for step in range(STEPS):
        full,low=advance(full,rows),advance(low,rows)
        require(all(0<=low[u]<=full[u] for u in LEVELS),'two terminal weights')
        table.append((full,low))
    return len(rows),table


def main():
    rows,table=build()
    print('states',len(LEVELS),'profiles',rows,'scale',SCALE)
    print('j full terminal')
    for j,(a,b) in enumerate(table):
        print(j,Q(max(a.values()),SCALE),Q(max(b.values()),SCALE))
    for u in LEVELS:
        print('U',u,*(v[u] for row in table for v in row))


if __name__=='__main__':
    main()
