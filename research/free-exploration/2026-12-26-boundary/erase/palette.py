"""Uniform finite-color deletions of the cubic link graph. Pure integer verification."""
from collections import Counter
from itertools import product

# Entries in lexicographic xyz parity order. Digits give positive x,y,z links.
THREE=('021','111','122','000','012','220','201','021')
FOUR=('032','102','231','301','013','123','210','320')


def check(ok,msg):
    if not ok:raise ArithmeticError(msg)


def color(table,e):
    x,a=e
    return int(table[4*(x[0]%2)+2*(x[1]%2)+x[2]%2][a])


def shift(x,i,step,L):
    return tuple((u+step*(k==i))%L for k,u in enumerate(x))


def graph(L):
    g={(x,i):set() for x in product(range(L),repeat=3) for i in range(3)}
    for x,i in g:
        for j in range(i):
            p=[(x,i),(x,j),(shift(x,i,1,L),j),(shift(x,j,1,L),i)]
            for a,b in product(p,p):
                if a!=b:g[a].add(b)
    check(all(len(v)==12 for v in g.values()),'neighbors')
    return g


def components(L,table):
    g=graph(L)
    seen=set()
    for e in g:
        if e in seen:continue
        a=[e]
        c=color(table,e)
        seen.add(e)
        for x in a:
            for q in sorted(g[x]):
                if q not in seen and color(table,q)==c:
                    a.append(q)
                    seen.add(q)
        yield a


def local_edges(table,words):
    R=len(words[0])//2
    def step(x,i,s):return tuple(v+(i==j)*s for j,v in enumerate(x))
    def c(e):
        x,i=e
        p=tuple(w[t+R] for w,t in zip(words,x))
        return color(table,(p,i))
    origin=(0,0,0)
    def explore(e):
        hue=c(e)
        reach=[e]
        known=set(reach)
        for x,i in reach:
            # Reconstruct adjacent links in the infinite grid without periodic labels.
            check(max(map(abs,x))<R,'hit window edge')
            for j in range(3):
                if i==j:continue
                for s in [-1,1]:
                    base=step(x,j,min(0,s))
                    for v in [(step(x,j,s),i),(base,j),(step(base,i,1),j)]:
                        if v not in known and c(v)==hue:
                            known.add(v)
                            reach.append(v)
        radius=max(abs(u) for x,i in reach for u in x)
        return len(reach),radius
    return [explore((origin,i)) for i in range(3)]


def verify(table,radius):
    # For L>=2R+1 every coordinate word in a rooted neighborhood has at most
    # one equal-neighbor pair. At odd L the only possible such pair is 00.
    signs=set()
    for f in [0,1]:
        for repeat in range(-1,2*radius):
            word=[f]
            for j in range(2*radius):
                word.append(word[-1] if j==repeat else 1-word[-1])
            if repeat==-1 or word[repeat]==0:
                signs.add(tuple(word))
    count=Counter()
    for words in product(sorted(signs),repeat=3):
        count.update(local_edges(table,words))
    print('R',radius,'word count',len(signs),'rooted size/radius histogram',sorted(count.items()))
    return max(n for n,r in count)


def direct():
    for L in [6,7,8,9,11,13,16,17,21]:
        for m,table in [(3,THREE),(4,FOUR)]:
            sizes=Counter(len(x) for x in components(L,table))
            check(sum(k*n for k,n in sizes.items())==3*L**3,'coverage')
            cap=(4 if m==3 else 1) if L%2==0 else (16 if m==3 else 4)
            check(max(sizes)==cap,'direct size')
            print('L',L,'colors',m,'sizes',sorted(sizes.items()))


if __name__=='__main__':
    direct()
    check(verify(THREE,3)==16,'three colors')
    check(verify(FOUR,2)==4,'four colors')
