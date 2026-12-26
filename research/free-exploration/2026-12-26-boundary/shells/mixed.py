"""Control two different children at a shared link using a single Laplace moment."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import comb,factorial,prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pairings'))
from link import NODES,traces,require


def options(rates):
    t=sorted(rates)
    for n in range(max(1,t.count(0)),len(t)+1):
        yield n-1,1/prod(t[n:],start=Q(1))


def all_choices(sets):
    # U,V are two fixed-length interval constraints.
    u,v,w=sets[1,0],sets[0,1],sets[1,1]
    cost=1/prod(sets[0,0],start=Q(1))
    ways=[]
    if v: # integrate the noncommon V lengths at fixed U and common sum
        for j,h in options(v):
            for i,g in options(u+w):
                if i and j==0:
                    ways.append((i,cost*g*h))
    if u and w: # resolve U-W and W separately, using both lengths <= U
        for i,h in options(u):
            for j,g in options(w):
                if i+j and 0 not in v:
                    ways.append((i+j,cost*h*g*comb(i+j,i)/prod(v,start=Q(1))))
    return ways


def estimate(s,sigma,mode='short'):
    total=Counter()
    for word,gaps,columns in traces(3):
        for parent,shell,square in permutations(range(3)):
            for orders,numerator in columns.items():
                sets={(i,j):[] for i in range(2) for j in range(2)}
                for group,n in zip(gaps,orders):
                    for node in NODES[len(group)][:n+1]:
                        p=s*(square in group)+sigma*(shell in group)-Q(node,2)
                        require(p>=0,'rate')
                        sets[parent in group,shell in group].append(p)
                ways=all_choices(sets)
                require(ways,(word,parent,shell,orders,sets))
                if mode=='short':
                    j,weight=min(ways)
                else:
                    j,weight=min(ways,key=lambda pair:pair[1]/mode**pair[0])
                total[j]+=weight*abs(numerator)/2**(3+sum(orders))
    return total


if __name__=='__main__':
    for rate in (Q(3,2),Q(31,20),Q(8,5),Q(7,4)):
        for mode in ('short',Q(11,100)):
            d=estimate(Q(8,3),rate,mode)
            print(rate,mode,' '.join(f'{k}: {float(v):.8g}' for k,v in sorted(d.items())))
