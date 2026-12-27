"""First independent-background columns of the resolvent at free energy three.
Energies in this script do not contain r. See ROOTED.md for the remainder.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'2026-12-26-gap'))
from clusters import (classes, signed_loops, norm_factor, root_up, squared_norm,
                      require, add, key, gamma, energy, spins, check_transform)


def terms(multi):
    for left in product(*(range(n+1) for n in multi)):
        if any(left):
            yield left,tuple(x-y for x,y in zip(multi,left))


def solve(loops):
    @lru_cache(None)
    def vacuum(t):
        if sum(t)==1:
            return {key(loops[t.index(1)]):Q(1,3)}
        rhs={}
        for a,b in terms(t):
            if any(b) and a<=b:
                add(rhs,gamma(vacuum(a),vacuum(b)),1 if a==b else 2)
        return {m:x/energy(m) for m,x in rhs.items() if m}

    @lru_cache(None)
    def column(i,t):
        if not any(t):
            return {key(loops[i]):Q(1)}
        rhs={}
        for a,b in terms(t):
            y=column(i,b)
            if y:
                add(rhs,gamma(vacuum(a),y),2)
        require(all(energy(m)>=3 for m in rhs if m),'free energy')
        return {m:x/(energy(m)-3) for m,x in rhs.items() if energy(m)>3}

    return column


def budget(edges,poly):
    blocks=defaultdict(dict)
    for m,v in poly.items():
        check_transform(m)
        blocks[spins(m)][m]=v
    out=Q()
    for s,part in blocks.items():
        E=energy(next(iter(part)))
        require(E>=Q(9,2) and all(energy(m)==E for m in part),'kinetic block')
        upper=root_up(norm_factor(edges,s)*squared_norm(part))
        out+=E*upper/6
    return out,len(blocks)


def run(n):
    total=[Q()]*(n+1)
    occupied=[0]*(n+1)
    shapes=members=blocks=0
    for k in range(1,n+2):
        for faces,orbit in classes(k):
            shapes+=1
            edges,loops=signed_loops(faces)
            compute=solve(loops)
            weight=Q(len(orbit),k)
            for t in product(range(1,n+3-k),repeat=k):
                order=sum(t)-1
                if order>n:
                    continue
                for i in range(k):
                    s=tuple(x-(j==i) for j,x in enumerate(t))
                    y=compute(i,s)
                    if order:
                        cap,count=budget(edges,y)
                    else:
                        require(y=={key(loops[i]):1},'initial')
                        cap,count=Q(1),1
                    blocks+=count
                    members+=1
                    total[order]+=weight*cap
                occupied[order]+=len(orbit)
        print('faces through',k,'orbits',shapes,'marked entries',members,'blocks',blocks,flush=True)
    for j,v in enumerate(total):
        upper=Q(-(-v.numerator*10**6//v.denominator),10**6)
        print('order',j,'rooted',occupied[j],'upper',upper,'decimal',f'{float(upper):.6f}')
    return total


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degree',type=int,choices=range(1,6),default=3)
    args=parser.parse_args()
    run(args.degree)
