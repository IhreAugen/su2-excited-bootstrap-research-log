"""Lift pairs of marked face words to translation-invariant spatial matrices."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product,permutations
from functools import cache
from pathlib import Path
import csv
import gzip
import argparse
import sys

BASE=Path(__file__).resolve().parents[1]/'bulk'
sys.path.insert(0,str(BASE))
from geometry_check import word,decode,center,touch,require


@cache
def variants(w):
    return tuple(v[i:]+v[:i] for v in (w,tuple(-j for j in w[::-1])) for i in range(4))


def identify(faces,words):
    """One explicit correspondence, in order of first occurrence of each word."""
    raw=Counter(faces)
    used=Counter(x for f in faces for x,s in word(f))
    names=Counter(words)
    labels=Counter(abs(k) for w in words for k in w)
    unique=tuple(names)

    def search(j,remaining,assignment):
        if not remaining:
            return ()
        w=unique[j]
        for f in sorted(remaining):
            if raw[f]!=names[w]:
                continue
            for candidate in variants(w):
                new=assignment.copy()
                for (link,s),i in zip(word(f),candidate):
                    if labels[abs(i)]!=used[link] or new.setdefault(abs(i),(link,s*(1 if i>0 else -1)))!=(link,s*(1 if i>0 else -1)):
                        break
                else:
                    if len(set(e for e,sign in new.values()))!=len(new):
                        continue
                    suffix=search(j+1,remaining-{f},new)
                    if suffix is not None:
                        return (f,)+suffix
        return None

    image=search(0,set(raw),{})
    require(image is not None,(faces,words))
    return image


def axis(f):
    i,=[j for j,t in enumerate(f) if not t%2]
    return i


def invert(pair):
    i,j,v=pair
    return j,i,tuple(-z for z in v)


def key(a,b):
    return axis(a),axis(b),tuple(y-x for x,y in zip(a,b))


@cache
def images(pair):
    i,j,v=pair
    return tuple(sorted({(p.index(i),p.index(j),tuple(s[k]*v[p[k]] for k in range(3)))
                         for p in permutations(range(3)) for s in product((-1,1),repeat=3)}))


def read(path):
    return gzip.open(path,'rt') if path.suffix=='.gz' else path.open()


def batches(nmax):
    """Family and label stay separate: order fourteen restarts each index."""
    for prefix in ('','fourteen'):
        if prefix and nmax<14:
            continue
        with (BASE/prefix/'words.csv').open() as f:
            for j,r in enumerate(csv.DictReader(f)):
                n=int(r['n'])
                if n<=nmax:
                    tag=n,r['family'],int(r['group'])
                    key=('14-'+tag[1],tag[2]) if prefix else ('through12',j)
                    yield key,tag,decode(r['signed_words'])


def load(path,nmax,more):
    rows={}
    unique={}
    batch={'through12':path}
    for label,tag,words in batches(nmax):
        require(label not in rows and tag not in unique,tag)
        rows[label]=tag
        unique[tag]=words
        if tag[0]==14:
            p=more/(label[0]+'.out')
            batch[label[0]]=p if p.exists() else p.with_suffix('.out.gz')
    table={}
    for name,file in batch.items():
        with read(file) as f:
            for line in f:
                i,*r=line.split()
                tag=rows[name,int(i)]
                n=tag[0]
                width=2+n//2
                require(len(r)%width==0 and tag not in table,tag)
                picked={}
                for j in range(0,len(r),width):
                    a,b=map(int,r[j:j+2])
                    coeff=tuple(map(Q,r[j+2:j+width]))
                    require(0<=a<=b and (a,b) not in picked,(tag,a,b))
                    picked[a,b]=coeff
                counts=list(Counter(unique[tag]).values())
                require(set(picked)=={(a,b) for a in range(len(counts)) for b in range(a,len(counts))
                                      if a!=b or counts[a]>1},tag)
                table[tag]=picked
    require(set(table)==set(unique),'pair completeness')
    return rows,unique,table


def shapes(nmax):
    for file in (BASE/'shapes.csv',BASE/'fourteen'/'shapes.csv.gz'):
        if nmax<14 and file.suffix=='.gz':
            break
        with read(file) as f:
            yield from csv.DictReader(f)


def fold(unique,table,nmax):
    # Group integer geometric multiplicities before multiplying by fractions.
    weights=Counter()
    for r in shapes(nmax):
        n=int(r['n'])
        if n>nmax:
            continue
        tag=n,r['family'],int(r['group'])
        placement=identify(tuple(map(center,decode(r['faces']))),unique[tag])
        count=3*Q(r['weight'])
        require(count.denominator==1,tag)
        for a,b in table[tag]:
            pair=key(placement[a],placement[b])
            first=images(pair)[0]
            weights[tag,(a,b),first]+=int(count)
            if a!=b:
                weights[tag,(a,b),images(invert(pair))[0]]+=int(count)
    matrices=defaultdict(Counter)
    for (tag,selected,typ),amount in weights.items():
        for j,value in enumerate(table[tag][selected],1):
            matrices[tag[0]-2,j][typ]+=value*amount/len(images(typ))
    return {k:{pair:x for ty,x in values.items() if x for pair in images(ty)} for k,values in matrices.items()}


def multiply(a,b):
    out=Counter()
    index=defaultdict(list)
    for (i,j,v),y in b.items():
        index[i].append((j,v,y))
    for (i,u,v),x in a.items():
        for j,w,y in index[u]:
            out[i,j,tuple(t+s for t,s in zip(v,w))]+=x*y
    return {key:z for key,z in out.items() if z}


def difference(a,b):
    out=Counter(a)
    out.subtract(b)
    return {key:z for key,z in out.items() if z}


def distance(nmax):
    root=(0,1,1)
    d={root:0}
    frontier={root}
    lookup={}
    for h in range(nmax+1):
        for v in frontier:
            lookup[key(root,v)]=h
        fresh={t for v in frontier for t in touch(v) if t not in d}
        d.update({v:h+1 for v in fresh})
        frontier=fresh
    return lookup


def run(path,whole,nmax,dest,more=None):
    rows,unique,tab=load(path,nmax,more)
    if whole.name.endswith(('.csv.gz','.csv')):
        with read(whole) as f:
            ref={}
            for r in csv.DictReader(f):
                t=int(r['n']),r['family'],int(r['group'])
                if t[0]<=nmax:
                    require(t not in ref,t)
                    ref[t]=tuple(Q(r['pole'+str(j)]) for j in range(1,t[0]//2+1))
    else:
        require(nmax<=12,'use principal.csv.gz for order fourteen')
        with read(whole) as f:
            ref={rows['through12',int(t[0])]:tuple(map(Q,t[2:])) for t in map(str.split,f)}
    require(set(ref)==set(tab),'uniform coverage')
    for label,t in rows.items():
        require(len(ref[t])==t[0]//2,label)
        for j,value in enumerate(ref[t]):
            got=sum((1 if a==b else 2)*v[j] for (a,b),v in tab[t].items())
            require(got==value,(label,t,j,got,value))
    print('matched all uniform Laurent columns for',len(rows),'words')
    P=fold(unique,tab,nmax)
    identity={(i,i,(0,0,0)):Q(1,4) for i in range(3)}
    require(P[0,1]==identity,'free pole')
    for m in P.values():
        require(all(m.get(invert(k))==x for k,x in m.items()),'symmetry')
    eff={}
    for n in range(2,nmax,2):
        diff=P[n,2]
        for i in range(2,n,2):
            diff=difference(diff,multiply(eff[i],P[n-i,1]))
        eff[n]={k:4*x for k,x in diff.items()}
        for j in range(2,n//2+2):
            top=P[n,j]
            for i in range(2,n+1,2):
                top=difference(top,multiply(eff[i],P.get((n-i,j-1),{})))
            require(not top,('higher pole matrix',n,j,top))
    print('verified all higher matrix poles through',nmax//2)
    dest.mkdir(exist_ok=True,parents=True)
    dist=distance(nmax//2-1)
    with (dest/'spatial.csv').open('x') as f,(dest/'spatial_norms.csv').open('x') as t:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('order type start_normal end_normal dx dy dz multiplicity value'.split())
        table=csv.writer(t,lineterminator='\n')
        table.writerow('n terms maxdist constant norm offsite_squared'.split())
        for (n,j),m in sorted({**P,**{(n,0):c for n,c in eff.items()}}.items()):
            for (i,k,v),x in sorted(m.items()):
                orbit=images((i,k,v))
                if (i,k,v)==orbit[0]:
                    out.writerow((n,'D' if not j else 'P'+str(j),i,k,*v,len(orbit),x))
            if j==0:
                row={k:v for k,v in m.items() if k[0]==0}
                h=max(dist[k] for k in row)
                require(2*h<=n,'displacement')
                value=sum(row.values())
                norm=sum(map(abs,row.values()))
                weighted=sum(abs(x)*dist[k]**2 for k,x in row.items())
                table.writerow((n,len(row),h,value,norm,weighted))
                print('shift',n,'entries',len(row),'distance',h,'sum norm weighted',
                      *(f'{float(x):.12g}' for x in (value,norm,weighted)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('pairs','whole','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--order',type=int,choices=(4,6,8,10,12,14),default=12)
    parser.add_argument('--fourteen',type=Path)
    args=parser.parse_args()
    if args.order==14 and not args.fourteen:
        parser.error('provide --fourteen with the six additional pair files')
    run(args.pairs,args.whole,args.order,args.output,args.fourteen)
