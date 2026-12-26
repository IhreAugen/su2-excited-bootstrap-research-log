"""Open doubled complexes by four-point link moments and renewal in continuous time.

Read only geometry when computing. A second pass can compare against the
two exact bulk algorithms. Each doubled face carries a square-zero variable.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache,cache
from itertools import combinations,permutations,product
from math import factorial
from pathlib import Path
import argparse,csv
from geometry import scan


def require(ok,note):
    if not ok:
        raise ArithmeticError(note)


@cache
def normal(n,links):
    # Relabel within equal incident color counts. These permutations preserve
    # the vertex-degree invariant, without identifying any new graph.
    groups={}
    for v in range(n):
        d=tuple(sorted(c for i,j,c in links if v in (i,j)))
        groups.setdefault(d,[]).append(v)
    best=None
    for blocks in product(*(permutations(groups[k]) for k in sorted(groups))):
        order=sum(blocks,())
        mapping=dict(zip(order,range(n)))
        candidate=tuple(sorted((min(mapping[i],mapping[j]),max(mapping[i],mapping[j]),c)
                               for i,j,c in links))
        if best is None or candidate<best:
            best=candidate
    return best


def insert(dest,key,a,b):
    if not b:
        return
    v=dest.get(key)
    if v is None:
        dest[key]=a if b==1 else tuple(x*b for x in a)
    else:
        dest[key]=tuple(y+b*x for x,y in zip(a,v))


@lru_cache(80000)
def piece(n,links,order):
    """Taylor coefficients of a single piece with at least one live mode at each gap."""
    neighbors=[[] for _ in range(n)]
    endpoint=[]
    for e,(i,j,c) in enumerate(links):
        neighbors[i].append((1<<j,1<<e,c))
        neighbors[j].append((1<<i,1<<e,c))
        endpoint.append((1<<i)|(1<<j))
    full=(1<<n)-1
    @cache
    def data(active,done):
        fresh=full^active^done
        cost=6*active.bit_count()
        moves=[]
        for e,(i,j,c) in enumerate(links):
            u,v=1<<i,1<<j
            if active&endpoint[e]==endpoint[e]:
                cost-=3
            if (u&done and v&fresh) or (v&done and u&fresh):
                if c==1:
                    return 0,()
                if c==2:
                    cost+=4
        for i in range(n):
            p=1<<i
            if fresh&p:
                choices=[(0,Q(1,4))]
                for q,edge,c in neighbors[i]:
                    if q&active:
                        choices=[(y|fl,z*d) for y,z in choices
                                 for fl,d in ((0,Q(1,4)),(edge,(Q(3,4),-Q(1,4),Q(1,12))[c]))]
                for mask,x in choices:
                    moves.append((active|p,done,-1,mask,x))
            elif active&p:
                mask=-1
                x=Q(1)
                for q,edge,c in neighbors[i]:
                    mask&=~edge
                    if q&fresh and c==2:
                        x/=3
                moves.append((active^p,done|p,mask,0,x))
        return cost,tuple(moves)

    state={(0,0,0):(Q(1),)+(Q(0),)*order}
    for step in range(2*n):
        dst={}
        for (active,done,minus),a in state.items():
            rho,moves=data(active,done)
            if step:
                lam=rho+4*minus.bit_count()
                if lam==0:
                    continue
                require(lam>0,'nonpositive internal rate')
                # Divide by z+lam/2 by coefficient recursion, keeping order+1 terms.
                b=Q()
                out=[]
                for x in a:
                    b=(x-b)*2/lam
                    out.append(b)
                a=tuple(out)
            for u,v,keep,plus,weight in moves:
                insert(dst,(u,v,(minus&keep)|plus),a,weight)
        state=dst
    result=state.get((0,full,0),(Q(0),)*(order+1))
    data.cache_clear()
    return result


def partitions(mask):
    if not mask:
        yield ()
        return
    first=mask&-mask
    y=left=mask^first
    while True:
        for rest in partitions(left^y):
            yield (y|first,)+rest
        if not y:
            break
        y=(y-1)&left


def product_coefficient(parts,k):
    c=[1]+[0]*k
    for p in parts:
        c=[sum(c[i]*p[j-i] for i in range(j+1)) for j in range(k+1)]
    return c[k]


def compute(g,total_order=6):
    n,edges,rings=g
    full=(1<<n)-1
    require(total_order>=n,'degree')
    @cache
    def sum_pieces(mask):
        ids=[i for i in range(n) if mask>>i&1]
        loc={v:i for i,v in enumerate(ids)}
        valid={k:(loc[i],loc[j]) for k,(i,j) in enumerate(edges) if i in loc and j in loc}
        cycles=[c for c in rings if all(i in valid for i in c)]
        k=total_order-len(ids)
        plain=None
        result=[Q()]*(k+1)
        for flag in range(1<<len(cycles)):
            hits=Counter(e for i,c in enumerate(cycles) if flag>>i&1 for e in c)
            links=tuple((a,b,hits[l]) for l,(a,b) in valid.items())
            value=piece(len(ids),normal(len(ids),links),k)
            if flag==0:
                plain=value
            result=[x+y*3**flag.bit_count() for x,y in zip(result,value)]
        return plain,tuple(result)
    Y=[Q(),Q()]
    for pi in partitions(full):
        k=len(pi)-1
        for j in range(2):
            Y[j]+=factorial(k)*product_coefficient([sum_pieces(part)[j] for part in pi],k)
    sum_pieces.cache_clear()
    return tuple(Y)


def calculate(shape,path,order):
    items=scan(shape)
    with path.open('x') as f:
        print('n,group,scalar,complete',file=f)
        for (n,i),row in sorted(items.items()):
            _,g=row[0]
            a,b=compute(g,order)
            require(b>=a>0 and (b>a)==bool(g[-1]),(n,i,g,a,b))
            print(n,i,a,b,file=f,sep=',',flush=True)
    print('shapes examined',sum(map(len,items.values())),'distinct words',len(items))
    print('cached colored components',piece.cache_info())


def compare(shape,path,words):
    items=scan(shape)
    with words.open() as f:
        expected={(int(r['n']),int(r['group'])):Q(r['coefficient']) for r in csv.DictReader(f)
                  if r['family']=='pairs'}
    with path.open() as f:
        ys={(int(r['n']),int(r['group'])):(Q(r['scalar']),Q(r['complete'])) for r in csv.DictReader(f)}
    require(set(ys)==set(items),'missing shape')
    sectors=Counter()
    for key,row in items.items():
        a,b=ys[key]
        require(b==expected[key],(key,b,expected[key]))
        for x,g in row:
            require((b>a)==bool(g[-1]),(key,g))
            sectors[key[0],0]+=x*a
            sectors[key[0],1]+=x*(b-a)
    print('exact matches',len(ys))
    for n in sorted({k[0] for k in ys}):
        a,b=sectors[n,0],sectors[n,1]
        print(n,'scalar',f'{float(a):.12g}','corners',f'{float(b):.12g}','fraction',f'{float(b/(a+b)):.8f}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    base=Path(__file__).resolve().parent.parent/'bulk'
    parser.add_argument('output',type=Path)
    parser.add_argument('--shapes',type=Path,default=base/'shapes.csv')
    parser.add_argument('--compare',type=Path)
    parser.add_argument('--order',type=int,default=6)
    a=parser.parse_args()
    if a.compare:
        compare(a.shapes,a.output,a.compare)
    else:
        calculate(a.shapes,a.output,a.order)
