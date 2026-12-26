"""Obstruction to any fixed allocation of the local Gaussian gradient form."""
from itertools import combinations,product
from pathlib import Path
from fractions import Fraction as Q
import json
from triangle_check import evaluate,outward,check


def interfaces():
    # Axes 0,1,2 with a plus and a minus leg each.
    legs=list(product(range(3),[-1,1]))
    channels=[(i,j) for i,j in combinations(legs,2) if i[0]!=j[0]]
    hits=[0]*len(channels)
    for signs in product([-1,1],repeat=3):
        x=[(s==signs[i])!=(t==signs[j]) for (i,s),(j,t) in channels]
        check(sum(x)==6,'crossing channels')
        hits=[a+b for a,b in zip(hits,x)]
    check(len(channels)==12 and hits==[4]*12,'averaged split')
    return hits


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('triangle.json').read_text())
    lo,hi=evaluate(data,include_response=True)
    check(lo>Q(5,4),'susceptibility obstruction')
    print('splits per channel',*interfaces())
    print('susceptibility',outward(lo,hi))
    print('symmetric auxiliary Poincare upper',outward(1/(1+hi),1/(1+lo)))
    print('required share at least',outward(lo/(1+lo),hi/(1+hi)))
    print('per-star inverse-budget average upper',outward(1/hi,1/lo))
    print('per-face inverse-budget average lower',Q(1))
