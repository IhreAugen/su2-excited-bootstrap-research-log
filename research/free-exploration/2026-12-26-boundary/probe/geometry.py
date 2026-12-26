"""Construct controlled links by plaquettes, then inspect center seams separately.

All incidence statements use actual signed periodic paths and are checked by sets.
No spectral truncation or numerical operator approximation is used.
"""
from itertools import product,combinations
from collections import defaultdict,Counter


def check(ok,what):
    if not ok:
        raise ArithmeticError(what)


O=(0,0,0)


def move(x,i,k=1,L=None):
    out=tuple(a+k*(i==j) for j,a in enumerate(x))
    return tuple(v%L for v in out) if L else out


def corners(x,i,j,L):
    return [x,move(x,i,1,L),move(move(x,i,1,L),j,1,L),move(x,j,1,L)]


def edge(x,y,L):
    i,=[a for a in range(3) if x[a]!=y[a]]
    if move(x,i,1,L)==y:return x,i
    check(move(y,i,1,L)==x,'unit link')
    return y,i


def boundary(p,L):
    return {edge(x,y,L) for x,y in zip(p,p[1:]+p[:1])}


def sweep(L):
    links={(x,i) for x in product(range(L),repeat=3) for i in range(3)}
    leaves=defaultdict(set)
    faces={}
    for x in product(range(L),repeat=3):
        for i,j in combinations(range(3),2):
            p=(x,i,j)
            faces[p]=boundary(corners(*p,L),L)
            for e in faces[p]:leaves[e].add(p)
    check(all(len(leaves[e])==4 for e in links),'degree four')
    check(all(leaves[e]&leaves[f]=={p} for p,v in faces.items()
              for e,f in combinations(v,2)),'unique mixed plaquette')
    known=set()
    reached={O}
    x=O
    for a in range(3):
        known.add((x,a))
        x=move(x,a)
        reached.add(x)
    rows=Counter()
    def face(v,i,j):
        return (v,min(i,j),max(i,j))
    def add(p,how):
        old=faces[p]&known
        new=faces[p]-known
        check(len(old)>=2 if how!='cross' else len(old)==1,'source of '+how)
        if not new:return
        vertices=set(corners(*p,L))
        check(len(vertices-reached)==len(new)-1,'fresh internal vertices')
        check(all(sum(e in faces[q] for q in leaves[e])==4 for e in old),'old')
        reached.update(vertices)
        known.update(new)
        rows[how,len(new)]+=1
    # Given (000)->(100)->(110)->(111).
    for p in [face(O,0,1),face((1,0,0),1,2),face((0,1,0),0,2),
              face(O,0,2),face(O,1,2)]:add(p,'cube')
    def box(sizes):
        return {(p,a) for p in product(*(range(z) for z in sizes))
                for a in range(3) if p[a]+1<sizes[a]}
    sizes=[2,2,2]
    check(known==box(sizes),'initial cube')
    for k in [2,0,1]:
        i,j=(k+1)%3,(k+2)%3
        while sizes[k]<L:
            v=move(O,k,sizes[k]-1)
            e,f=(v,i),(v,j)
            missing=lambda b:[p for p in leaves[b] if not faces[p]<=known]
            a=face(v,i,k)
            c=face(v,j,k)
            b,=set(missing(e))-{a}
            d,=set(missing(f))-{c}
            overlap={(p,q):((faces[p]&faces[q])-known)
                     for p in [a,b] for q in [c,d]}
            check(overlap[a,c]=={(v,k)} and sum(map(len,overlap.values()))==1,
                  'unique unobserved normal')
            check((faces[b]-known)-faces[a] and (faces[d]-known)-faces[c],
                  'no forced cancellation')
            add(a,'cross')
            for s in range(sizes[i]-1):add(face(move(v,i,s),i,k),'advance')
            for s in range(sizes[i]):
                for t in range(sizes[j]-1):
                    add(face(move(move(v,i,s),j,t),j,k),'advance')
            for s in range(sizes[i]-1):
                for t in range(sizes[j]-1):
                    add(face(move(move(v,i,s),j,t+1),i,k),'complete')
            sizes[k]+=1
            check(known==box(sizes),'full box')
    check(len(reached)==L**3,'all vertices')
    check(len(known)==3*L*L*(L-1),'all interior links')
    seams=set()
    for k in range(3):
        for v in product(range(L),repeat=3):
            if v[k]!=L-1:continue
            for j in range(3):
                if j==k or v[j]==L-1:continue
                p=face(v,j,k)
                check(faces[p]-known=={(v,k),(move(v,j),k)},'two unknown transports')
                seams.add(p)
    check(len(seams)==6*L*(L-1),'all seam comparisons')
    print('L',L,'rooted steps',sorted(rows.items()),'seam pairs',len(seams))


def paths(L):
    # The first three links form the same open probe, before axis permutations.
    base=[0,1,2,0,-3]  # positive directions 0,1,2. -j-1 means direction j reversed.
    paths=[
        [0,1,2,-1,-2,-3],
        base+[-2]+[0]*(L-2),
        base+[1]*(L-1)+[0]*(L-2),
        [0,1,2]+[1]*(L-1)+[0]*(L-1)+[2]*(L-1),
    ]
    for k,word in enumerate(paths):
        p=O
        used=set()
        for step in word:
            q=move(p,step if step>=0 else -step-1,1 if step>=0 else -1)
            e=edge(tuple(x%L for x in p),tuple(x%L for x in q),L)
            check(e not in used,'single occurrence')
            used.add(e)
            p=q
        check(p==(L,)*k+(0,)*(3-k),'winding word')
    print('L',L,'path lengths for weights 0,1,2,3',list(map(len,paths)))


if __name__=='__main__':
    for n in (6,7,8,9,10,14,19):sweep(n)
    for n in (6,7,9,20,33):paths(n)
