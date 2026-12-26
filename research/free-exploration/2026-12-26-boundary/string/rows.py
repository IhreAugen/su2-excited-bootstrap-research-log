"""Enumerate the straight winding insertions on zero-field energy supports."""
import csv
from collections import Counter,defaultdict
from fractions import Fraction as Q
from pathlib import Path
import sys

BULK=Path(__file__).resolve().parents[1]/'bulk'
sys.path.insert(0,str(BULK))
from orbits import orient
from supports import geometry,check


def rooted(words,line):
    """A cyclic distinguished row with a chain of signed plaquette words."""
    counts=Counter(words)
    def finish(left,labels):
        if not left:
            return ()
        i=min((abs(labels[abs(z)]),abs(z)) for w in left for z in w if abs(z) in labels)[1]
        e=i if labels[i]>0 else -i
        items=[]
        for w in left:
            if e not in w and -e not in w:
                continue
            assign=dict(labels)
            code=[]
            for a in orient(w,e):
                s=1 if a>0 else -1
                z=assign.setdefault(abs(a),s*(len(assign)+1))
                code.append(s*z)
            items.append(((-counts[w],tuple(code)),assign,w))
        best=min(a for a,m,w in items)
        return (best,)+min(finish(left-{w},m) for a,m,w in items if a==best)
    variants=[]
    for rev in (line,tuple(-a for a in reversed(line))):
        for i,z in enumerate(rev):
            if all(z not in w and -z not in w for w in counts):
                continue  # first shared label is always 1 if we start at a touched edge
            seq=rev[i:]+rev[:i]
            variants.append(finish(set(counts),{abs(j):k if j>0 else -k for k,j in enumerate(seq,1)}))
    return len(line),tuple(w for c,w in min(variants) for _ in range(-c))


def placements(faces):
    edges,words=geometry.signed_loops(faces)
    rows=defaultdict(list)
    for e,(x,i) in enumerate(edges,1):
        rows[i,x[:i]+x[i+1:]].append((x[i],e))
    for name,items in sorted(rows.items()):
        line=[]
        unused=len(edges)
        for k,(a,e) in enumerate(items):
            line.append(e)
            if k+1==len(items) or items[k+1][0]!=a+1:
                unused+=1
                line.append(unused)
        yield name,rooted(words,tuple(line))


def generate(maximum=12):
    groups=Counter()
    known={}
    with (BULK/'shapes.csv').open() as f:
        for item in csv.DictReader(f):
            n=int(item['n'])
            if n>maximum:
                continue
            faces=[]
            for p in item['faces'].split():
                x,y,z,i,j=map(int,p.split('.'))
                faces.append(((x,y,z),i,j))
            for name,(size,words) in placements(faces):
                form=n,item['family'],size,words
                g=int(item['group'])
                check(known.setdefault(form,g)==g,'inconsistent map')
                groups[n,item['family'],g,size,words]+=Q(item['weight'])
    for i,((n,kind,g,size,words),weight) in enumerate(sorted(groups.items())):
        yield i,n,kind,g,size,words,weight


def encode(words):
    return ' '.join('.'.join(map(str,w)) for w in words)


def read(path):
    with open(path) as data:
        for i,line in enumerate(csv.DictReader(data)):
            words=tuple(tuple(map(int,w.split('.'))) for w in line['squares'].split())
            n=int(line['order'])
            check(i==int(line['id']) and n==len(words),'incorrect row')
            yield i,n,line['family'],int(line['bulk_group']),int(line['length']),words,Q(line['weight'])


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path')
    parser.add_argument('--order',type=int,default=12)
    args=parser.parse_args()
    totals=Counter()
    weights=Counter()
    with open(args.path,'x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('id order family bulk_group length squares weight'.split())
        for i,n,kind,g,size,words,weight in generate(args.order):
            totals[n,kind]+=1
            weights[n,kind]+=weight
            out.writerow([i,n,kind,g,size,encode(words),weight])
    for k,count in totals.items():
        print(*k,count,weights[k])
