"""Geometry by two independent lists and a reflection constraint on partial sums."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
import csv
from surfaces import Section, check
from series import SITES

ROOT = Path(__file__).resolve().parent


def meet(s,max_order=6):
    # Two lists of <=3 labels each. Match integer parity masks. Pack the
    # first list to avoid holding millions of Python tuples.
    base = len(s.masks)
    def produce(k):
        for term in combinations_with_replacement(range(base),k):
            mask = 0
            for j in term:
                mask ^= s.masks[j]
            yield mask,term

    def connected(d):
        adjacent = [[i for i,x in enumerate(d) if y&x] for y in d]
        reachable = {0}
        for _ in d:
            reachable |= {j for i in reachable for j in adjacent[i]}
        return len(reachable)==len(d)

    found = defaultdict(set)
    for k in range(4):
        pool = {}
        for state,term in produce(k):
            idx = 0
            for j in term:
                idx = idx*base+j
            old = pool.get(state)
            if old is None:
                pool[state]=idx
            elif isinstance(old,list):
                old.append(idx)
            else:
                pool[state]=[old,idx]
        for n in [2*k,2*k+1]:
            if n>max_order:
                continue
            targets = [(a,b,[s.masks[s.probes[j]] for j in (a,b)]) for a,b,d in SITES if n<=d]
            for state,t in produce(n-k):
                for a,b,m in targets:
                    row = pool.get(state^m[0]^m[1])
                    if row is None:
                        continue
                    for pack in (row if isinstance(row,list) else (row,)):
                        last = t[0] if t else base
                        if k and pack%base>last:
                            continue
                        u = []
                        for _ in range(k):
                            pack,r = divmod(pack,base)
                            u.append(r)
                        full = tuple(reversed(u))+t
                        if connected(m+[s.masks[i] for i in full]):
                            found[a,b,n].add(full)
        print('checked half-size',k,'parities',len(pool),flush=True)
        del pool
    return found


def coefficients():
    d = defaultdict(dict)
    with (ROOT/'coefficients.csv').open() as f:
        for line in csv.DictReader(f):
            index = line['geometry'],line['probe'],line['quantity']
            d[index][int(line['n'])] = Q(line['coefficient'])
    sums = defaultdict(Q)
    with (ROOT/'multisets.csv').open() as f:
        for row in csv.DictReader(f):
            pair = 'S'+row['a']+row['b']
            for bc,mult in [('flat',1),('flux',int(row['flux_sign']))]:
                for channel in ('Re','Im'):
                    sums[bc,channel,pair,int(row['n'])] += mult*Q(row[channel])
    count = 0
    for (bc,ch,key),values in d.items():
        if key.startswith('S'):
            for n,coefficient in values.items():
                check(sums[bc,ch,key,n]==coefficient,'signed sum')
                count += 1
    check(count==4*sum(1+m for a,b,m in SITES),'all orders present')
    print('verified signed sums',count)
    def convolution(x,y):
        return {k:sum(x.get(i,0)*y.get(k-i,0) for i in range(k+1)) for k in range(7)}
    for bc in ('flat','flux'):
        for channel in ('Re','Im'):
            z = lambda name:d[bc,channel,name]
            for side in ['1','2']:
                u,v = z('rho0'+side),z('S0'+side)
                lhs = convolution(convolution(u,u),convolution(z('S00'),z('S11' if side=='1' else 'S00')))
                check(lhs==convolution(v,v),'squared coefficient identity')
                check(u[2*int(side)]>0, 'root sign')
            p,q = z('rho01'),z('rho02')
            check(p[2]==Q(34,243) and q[4]==Q(1631,78732),'low-order integrals')
            check(q[4]>=p[2]**2, 'leading reflection constraint')
            x,y = sum(p.values()),sum(q.values())
            diff = x*x-y
            # If each true value is within e of the truncation then
            # (x-e)^2 <= y+e, hence e >= (x^2-y)/(1+2x) for x>0.
            print(bc,channel,'sixth-order x^2-y',f'{float(diff):.10f}')
            if diff>0:
                lower = diff/(1+2*x)
                check(0<lower<x,'missing correction')
                print('  at least one truncation error >=',Q((lower*10**9).__floor__(),10**9))
            else:
                print('  constraint passes; no error bound from this test')


if __name__=='__main__':
    coefficients()
    s = Section(3,'flat')
    flux = Section(3,'flux')
    sets = defaultdict(set)
    with (ROOT/'multisets.csv').open() as f:
        for row in csv.DictReader(f):
            a,b,n = (int(row[k]) for k in ('a','b','n'))
            term = tuple(map(int,row['faces'].split()))
            check(len(term)==n and term not in sets[a,b,n],'row')
            sets[a,b,n].add(term)
            check(prod(flux.sign[p] for p in (flux.probes[a],flux.probes[b])+term)==int(row['flux_sign']),
                  'central sign')
    verify = meet(s)
    check(sets==verify,'independent geometry')
    print('all connected even multisets recovered',sum(map(len,sets.values())))
