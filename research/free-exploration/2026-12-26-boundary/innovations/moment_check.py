"""Audit every ordinary Haar moment encountered by the two series programs.

Independent component contractions: spherical Wick pairings and quaternion
multiplication tables, with no Casimir recursion or half-trace identities.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from functools import cache
import field_series as fields


def encode(m):
    index={}
    blocks=[]
    for w in m:
        row=[]
        for a in w:
            e=abs(a)
            i=0 if e==fields.I else 1 if e==fields.J else index.setdefault(e,2+len(index))
            row.append((i,1 if a>0 else -1))
        blocks.append(tuple(row))
    return tuple(blocks)


def pairing(indices):
    if not indices:
        yield []
    else:
        for k in range(1,len(indices)):
            for p in pairing(indices[1:k]+indices[k+1:]):
                yield [(indices[0],indices[k])]+p


def term(loops):
    # Bits encode 1,i,j,k. Test the final basis exactly before returning a real part.
    total=1
    for loop in loops:
        a=0
        for b,sign in loop:
            if b:
                total*=sign
                if a and ((a,b) not in ((1,2),(2,3),(3,1))):
                    total=-total
            a^=b
        if a:
            return 0
    return total


@cache
def independent(blocks):
    slots={}
    for i,w in enumerate(blocks):
        for j,(e,s) in enumerate(w):
            if e>=2:
                slots.setdefault(e,[]).append((i,j))
    den=1
    for positions in slots.values():
        if len(positions)%2:
            return Q()
        for a in range(0,len(positions),2):
            den*=4+a
    numerator=0
    for pairs in product(*(list(pairing(group)) for group in slots.values())):
        labels={}
        for group in pairs:
            for a,b in group:
                labels[a]=labels[b]=len(labels)//2
        n=len(labels)//2
        raw=[[((e+1 if e<2 else labels[i,j]+3),s) for j,(e,s) in enumerate(row)]
             for i,row in enumerate(blocks)]
        # A half trace vanishes unless its component indices xor to 0.
        # Eliminate a leading index per independent constraint (two bits at once).
        pivot={}
        possible=True
        for row in raw:
            mask=rhs=0
            for e,s in row:
                if e<3:
                    rhs^=e
                else:
                    mask^=1<<(e-3)
            while mask and mask.bit_length()-1 in pivot:
                mm,rr=pivot[mask.bit_length()-1]
                mask^=mm
                rhs^=rr
            if mask:
                pivot[mask.bit_length()-1]=mask,rhs
            elif rhs:
                possible=False
        if not possible:
            continue
        freed=[j for j in range(n) if j not in pivot]
        x=[0,1,2]+[0]*n
        for free in product(range(4),repeat=len(freed)):
            for j,b in zip(freed,free):
                x[j+3]=b
            for j in sorted(pivot):
                bits,b=pivot[j]
                for k in range(j):
                    if bits & (1<<k):
                        b^=x[k+3]
                x[j+3]=b
            numerator+=term([[(x[j],s) for j,s in row] for row in raw])
    return Q(numerator,den)


def main():
    entries={}
    original=fields.Haar
    def collect(m):
        value=original(m)
        entries[m]=value
        return value
    fields.Haar=collect
    import plane_check as second
    for args in second.CASES:
        second.compare(*args)
    import response
    for args in second.CASES[:-2]:
        response.compute(*args)
    counts=Counter()
    for m,value in entries.items():
        result=independent(encode(m))
        if result!=value:
            raise ArithmeticError((m,result,value))
        counts[max([n for e,n in fields.degrees(m)] or [0])]+=1
    print('distinct Haar inputs',len(entries),'component calculations',independent.cache_info().currsize)
    print('maximum incidence histogram',sorted(counts.items()))


if __name__=='__main__':
    main()
