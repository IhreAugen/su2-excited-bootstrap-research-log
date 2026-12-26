"""Recount the stored faces, ordered distances, weights and rational sums."""
from collections import Counter
import csv
from fractions import Fraction as Q
import gzip
from pathlib import Path

ROOT=Path(__file__).resolve().parent/'fourteen'


def need(ok,where):
    if not ok:
        raise ValueError(where)


def key(r):
    return (r['family'],int(r['group']))


def run(root):
    counts=Counter()
    mass=Counter()
    hist={}
    with gzip.open(root/'shapes.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            k=key(r)
            stock=hist.setdefault(k,[0]*13)
            faces=[tuple(map(int,s.split('.'))) for s in r['faces'].split()]
            need(int(r['n'])==len(faces)==14 and all(len(u)==5 and 0<=u[3]<u[4]<3 for u in faces),k)
            w=Q(r['weight'])*3
            need(w>0 and w.denominator==1 and 48%w==0,k)
            w=w.numerator
            counts[k]+=1
            mass[k]+=w
            for j in range(3):
                c=Counter(2*t[j]+(j in t[3:]) for t in faces)
                for a,n in c.items():
                    for b,m in c.items():
                        stock[abs(a-b)]+=w*n*(m-(a==b))
    energy=Counter()
    norm=Counter()
    axis=Counter()
    totals=Counter()
    with (root/'words.csv').open() as f:
        for r in csv.DictReader(f):
            k=key(r)
            name,idx=k
            need(idx==totals[name] and int(r['n'])==14 and name!='all',k)
            totals[name]+=1
            need(counts[k]==int(r['shapes']) and mass[k]==3*Q(r['weight']),k)
            p=Q(r['coefficient'])
            vals=hist.pop(k)
            need(sum(vals)==3*182*mass[k] and all(v==3*int(r['d'+str(h)]) for h,v in enumerate(vals)),k)
            for n in (name,'all'):
                energy[n]+=mass[k]*p/3
                norm[n]+=mass[k]*abs(p)/3
                for h,v in enumerate(vals):
                    axis[n,h]+=v*p/9
    need(not hist and all(sum(axis[k,h] for h in range(13))==182*energy[k] for k in energy),'pair mass')
    result=energy['all']
    with (root/'energy.csv').open() as f:
        for r in csv.DictReader(f):
            name=r['kind']
            need(int(r['n'])==14 and (energy.pop(name),norm.pop(name))==(Q(r['P']),Q(r['abs_orbit_sum'])),name)
    with (root/'axis.csv').open() as f:
        for r in csv.DictReader(f):
            need(int(r['n'])==12 and axis.pop((r['kind'],int(r['twice_separation'])))==Q(r['static']),r)
    need(not axis and not norm and not energy,'missing entries')
    print('shapes',sum(counts.values()),'translations',sum(mass.values()),'groups',sum(totals.values()))
    print('ordered marks per placement',14*13,'P14',f'{float(result):.15g}')


if __name__=='__main__':
    run(ROOT)
