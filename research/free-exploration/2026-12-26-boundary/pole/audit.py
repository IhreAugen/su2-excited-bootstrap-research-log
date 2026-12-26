"""Separate reconstruction of the scalar and spatial identities from released tables.

No calls to the word engines, space.py, collect.py or the gap certificate.
"""
import argparse
from collections import Counter,defaultdict
import csv
from fractions import Fraction as Q
import gzip
from itertools import product,permutations,combinations
from math import lcm
from pathlib import Path

HERE=Path(__file__).resolve().parent
BULK=HERE.parent/'bulk'


def need(test,where):
    if not test:
        raise ArithmeticError(where)


def data(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt') as f:
        yield from csv.DictReader(f)


def key(t):
    return int(t['n']),t['family'],int(t['group'])


def uniform(root):
    sizes=Counter()
    press={}
    ref={}
    masses=Counter()
    ids={}
    for t in data(BULK/'shapes.csv'):
        masses[key(t)]+=Q(t['weight'])
    for base in (BULK,BULK/'fourteen'):
        for i,t in enumerate(data(base/'words.csv')):
            k=key(t)
            need(k not in press,k)
            press[k]=Q(t['coefficient'])
            if base==BULK:
                ids[i]=k
            else:
                masses[k]=Q(t['weight'])
        for t in data(base/'energy.csv'):
            if t['kind']=='all':
                ref[int(t['n'])]=Q(t['P'])
    totals=Counter()
    sums=Counter()
    found=set()
    for t in data(root/'principal.csv.gz'):
        k=key(t)
        n=k[0]
        w=Q(t['weight'])
        need(k not in found and w==masses[k] and w>0,k)
        found.add(k)
        totals[n]+=press[k]*w
        sizes[n-2]+=1
        for j in range(1,8):
            value=t['pole'+str(j)]
            if 2*j<=n:
                sums[n-2,j]+=Q(value)*w
            else:
                need(not value,(k,j))
    need(set(masses)==set(press)==found and totals==ref,'bulk pressure')
    seen=set()
    with gzip.open(root/'origin.dat.gz','rt') as f:
        for ln in f:
            i,p,z0,z2,z4=ln.split()
            k=ids[int(i)]
            n=k[0]
            need(k not in seen and press[k]==Q(p) and Q(z0)==n*(n-1)*Q(p),k)
            if n==2:
                need(Q(z4)==Q(z2)/9==Q(z0)/81,'free time moments')
            seen.add(k)
    need(seen=={k for k in press if k[0]<=10},'origin coverage')
    listed={}
    for r in data(root/'sums.csv'):
        k=int(r['order']),int(r['pole'])
        need(k not in listed,k)
        listed[k]=Q(r['coefficient'])
    need(dict(sums)==listed,'principal parts')
    energy={}
    residue={}
    square={}
    for r in data(root/'scalar.csv'):
        n=int(r['order'])
        need(n==2*len(energy) and sizes[n]==int(r['groups']),n)
        energy[n]=Q(r['gap'])
        residue[n]=Q(r['residue'])
        square[n]=sum(x*energy[n-k] for k,x in energy.items())
        need(square[n]==Q(r['gap_squared']),n)
        need((sum(energy.values()),sum(residue.values()),sum(square.values()))==
             tuple(Q(r['sum_'+j]) for j in ('gap','residue','squared')),n)
    need(energy[0]==3 and residue[0]==Q(1,4) and set(energy)==set(sizes),'free limit')
    # Expand residue/(x+gap-3) as a scalar geometric series, in ascending powers of 1/x.
    current=residue
    for j in range(1,8):
        for n,x in current.items():
            need(x==sums.get((n,j),0),('scalar',n,j))
        current={n:-sum(energy[i]*current[n-i] for i in energy if 0<i<=n) for n in energy}
    need(not any(current.values()),'unexpected pole')
    print('bulk words',len(found),'zero-frequency checks',len(seen),'scalar orders',len(energy))
    return sums,energy


def orbit(row):
    i,j=int(row['start_normal']),int(row['end_normal'])
    v=tuple(int(row['d'+s]) for s in 'xyz')
    got=set()
    for p in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            w=[0]*3
            for k in range(3):
                w[p[k]]=signs[k]*v[k]
            got.add((p[i],p[j],*w))
    need(len(got)==int(row['multiplicity']),'orbit')
    return got


def distances(limit):
    # The center of a neighboring square is displaced by one transverse
    # unit to a side midpoint, then one of four units normal to that side.
    start=(0,0,0,0,0)
    d={start:0}
    active=[start]
    for n in range(limit):
        layer=[]
        for i,j,*v in active:
            for m in range(3):
                if m==j:
                    continue
                for k,u,w in product((m,j),(-1,1),(-1,1)):
                    a=v[:]
                    a[m]+=u
                    a[j if k==m else m]+=w
                    t=(i,k,*a)
                    if t not in d:
                        d[t]=n+1
                        layer.append(t)
        active=layer
    return d


def integer(matrix):
    # Integer sums, a separate common denominator for each order.
    denom=lcm(*(x.denominator for x in matrix.values()))
    result=[[],[],[]]
    for (i,j,u,v,w),x in matrix.items():
        result[i].append((j,u,v,w,x.numerator*(denom//x.denominator)))
    return denom,result


def identity(ops,n,k):
    # Verify P_k = D P_{k-1} on normal zero (other rows follow by permutations).
    terms=[(ops[i,0],ops[n-i,k-1]) for i in range(2,n+1,2) if (n-i,k-1) in ops]
    den,target=ops[n,k]
    scale=lcm(den,*(a*b for (a,_),(b,_) in terms))
    check=Counter()
    for (a,A),(b,B) in terms:
        for j,x,y,z,v in A[0]:
            c=v*(scale//(a*b))
            for h,u,w,r,t in B[j]:
                check[h,x+u,y+w,z+r]+=c*t
    for j,x,y,z,v in target[0]:
        check[j,x,y,z]-=v*(scale//den)
    need(not any(check.values()),('matrix',n,k))


def spatial(root,sums,energy):
    tables=defaultdict(dict)
    for row in data(root/'spatial.csv'):
        kind=row['type']
        n=int(row['order'])
        k=0 if kind=='D' else int(kind.removeprefix('P'))
        M=tables[n,k]
        value=Q(row['value'])
        for e in orbit(row):
            need(e not in M and value!=0,e)
            M[e]=value
    maxn=max(n for n,j in tables)
    need(set(tables)=={(0,1)}|{(n,j) for n in range(2,maxn+1,2) for j in range(n//2+2)},'matrix coverage')
    dist=distances(maxn//2)
    ops={}
    for (n,k),M in tables.items():
        if k:
            need(all(M[j,i,-x,-y,-z]==v for (i,j,x,y,z),v in M.items()),('transpose',n,k))
        row={t:c for t,c in M.items() if t[0]==0}
        need(max(dist[t] for t in row)*2<=n,'distance')
        need(sum(row.values())==(sums[n,k] if k else -energy[n]),('row',n,k))
        ops[n,k]=integer(M)
    seen=set()
    for r in data(root/'spatial_norms.csv'):
        n=int(r['n'])
        row={t:c for t,c in tables[n,0].items() if t[0]==0}
        need(n not in seen and len(row)==int(r['terms']) and
             max(dist[t] for t in row)==int(r['maxdist']) and
             sum(row.values())==Q(r['constant']) and sum(map(abs,row.values()))==Q(r['norm']) and
             sum(dist[t]**2*abs(c) for t,c in row.items())==Q(r['offsite_squared']),('norms',n))
        seen.add(n)
    need(seen==set(range(2,maxn+1,2)),'missing norm')
    cases=0
    for n in range(2,maxn+1,2):
        for k in range(2,n//2+2):
            identity(ops,n,k)
            cases+=1
    print('spatial matrices',len(tables),'exact convolution identities',cases,'highest order',maxn)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=HERE)
    args=parser.parse_args()
    spatial(args.root,*uniform(args.root))
