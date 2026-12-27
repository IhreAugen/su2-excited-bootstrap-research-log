"""Recover every rooted input from the independently enumerated paired shape list."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import argparse
import csv
import sys

bulk=Path(__file__).resolve().parents[1]/'bulk'
sys.path.insert(0,str(bulk))
from geometry_check import center,decode,move,word,require


def rows(degree):
    with (bulk/'shapes.csv').open() as f:
        for r in csv.DictReader(f):
            if r['family']!='pairs' or int(r['n'])>2*(degree+1):
                continue
            counts=Counter(map(center,decode(r['faces'])))
            require(all(n%2==0 for n in counts.values()),'unpaired')
            edges=sorted({e for p in counts for e,s in word(p)})
            endpoints=[]
            for e in edges:
                d,=[j for j in range(3) if e[j]%2]
                endpoints.extend([move(e,d,-1),move(e,d,1)])
            vertices=sorted(set(endpoints))
            encoded=[vertices.index(v) for v in endpoints]
            loops=[]
            for p,n in counts.items():
                loops.append(n//2)
                loops.extend(s*(edges.index(e)+1) for e,s in word(p))
            yield [int(r['n'])//2-1,Q(r['weight']),len(edges),len(counts),*encoded,*loops]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degree',type=int,default=5,choices=range(1,6))
    args=parser.parse_args()
    for data in rows(args.degree):
        print(*data)
