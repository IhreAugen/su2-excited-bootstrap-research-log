"""Audit all graph records, then block over outer time, never over individual layers."""
from collections import defaultdict
import csv
from gzip import open as gzopen
from math import log2, sqrt
from pathlib import Path
import statistics as st
import sys

from run import CASES
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'paths'))
from store_batches import verify
DATA=HERE/'contact_data'


def need(ok,info):
    if not ok:
        raise ArithmeticError(info)


def one(name,spec):
    L,seed,T,burn,recs,stride,hot,count=spec
    n=L*L
    with gzopen(DATA/(name+'.log.gz'),'rt') as f:
        log=f.read().splitlines()
    need(log[0]==f'links {3*L**3} faces {3*L**3} T {T} dt 0.5 r 1 seed {seed} Haar {hot}',name)
    need(log[-2].startswith(f'sweep {burn+recs*stride} ') and log[-1].startswith('extra draws '),name)
    stats=defaultdict(list)
    total=0
    with gzopen(DATA/(name+'.csv.gz'),'rt') as f:
        reader=csv.reader(f)
        header=next(reader)
        need(header=='row layer rate H alpha contacts spatial temporal innerK innerM starK pieces maxK maxM'.split(),header)
        for row in range(1,recs+1):
            for j in range(count):
                layer=(row+j*L//count)%L
                counts={}
                for b in (1,2):
                    prev=0
                    for q in range(int(log2(T))):
                        H=2**q
                        last=None
                        for a in (0.5,0.125,0.):
                            r=next(reader)
                            key=(row,layer,b,H,a)
                            need(tuple(map(float,r[:5]))==key,(name,key))
                            c,s,t,k,m,u,p,x,y=map(int,r[5:])
                            need(0<=s<=c and 0<=t<=2*c+2*n and 1<=k<=x<=n,key)
                            need(k<=m<=y<=2*c+n+1 and m<2*c+n+1,key)
                            need(0<=u<=x<=y and 1<=p<=n and x+p-1<=n<=x*p,key)
                            need((p==1)==(x==n),key)
                            values=(s,t,k,m,u,-p,x,y)
                            if last is not None:
                                need(c==prev and all(w<=z for w,z in zip(values,last)),key)
                            need(c>=prev and c>=counts.get(H,0),key)
                            last,prev,counts[H]=values,c,c
                            stats[b,H,a].append((c,s,t,k,m,u,p,x,y))
                            total+=1
        need(next(reader,None) is None,name)
    return total,stats


def summarize(values,layers):
    m=len(values)//16
    need(m*16==len(values) and m%layers==0,"block alignment")
    means=[st.mean(values[i:i+m]) for i in range(0,len(values),m)]
    return f'{st.mean(means):.7f} {st.stdev(means)/sqrt(16):.7f}'


def main():
    verify(DATA,CASES)
    total=0
    print("case b H alpha layerCount fullInner minInner fullStar fullMax",
          "meanInner seInner meanMax seMax contactExcess seExcess keepSpace keepTime")
    for name,spec in CASES.items():
        size,data=one(name,spec)
        if name in ('tiny','pilot'):
            continue
        total+=size
        L=spec[0]
        n=L**2
        for (b,H,a),rows in data.items():
            c,s,t,k,m,u,p,x,y=zip(*rows)
            def ms(v):
                return summarize(v,spec[-1])
            print(name,b,H,a,len(rows),k.count(n),min(k),u.count(n),x.count(n),
                  ms([v/n for v in k]),ms([v/n for v in x]),
                  ms([v/(4*H*n)-b for v in c]),
                  f'{sum(s)/sum(c):.7f}',f'{sum(t)/(2*sum(c)+2*n*len(c)):.7f}')
    print("production rows",total)


if __name__=='__main__':
    main()
