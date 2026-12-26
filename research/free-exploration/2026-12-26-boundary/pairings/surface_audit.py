"""Count independent completions by deleting whole cycles of a final link."""
from itertools import combinations, product
from surface import fill,EDGES


def graph(mask):
    # Index the rays by their actual unit vectors.
    hits={}
    pairs=[]
    for j in range(3):
        for k in range(j+1,3):
            for a,b in product(range(2),repeat=2):
                p=tuple((-1)**a*(axis==j) for axis in range(3))
                q=tuple((-1)**b*(axis==k) for axis in range(3))
                hit=EDGES.index((2*j+a,2*k+b))
                if mask&(1<<hit):
                    pairs.append((p,q,hit))
                    hits[p]=hits.get(p,0)+1
                    hits[q]=hits.get(q,0)+1
    return hits,pairs


def components(pairs):
    root={p:p for p,q,k in pairs}|{q:q for p,q,k in pairs}
    for i,j,k in pairs:
        a,b=root[i],root[j]
        root={x:(a if y==b else y) for x,y in root.items()}
    masks={}
    for i,j,k in pairs:
        masks[root[i]]=masks.get(root[i],0)|(1<<k)
    return tuple(masks.values())


if __name__=='__main__':
    final=[]
    pieces=[]
    for m in range(1,4096):
        d,e=graph(m)
        if set(d.values())=={2}:
            final.append((m,components(e)))
        elif max(d.values())<=2:
            pieces.append(m)
    count=0
    for x in pieces:
        targets={m for m,cycles in final if (m&x)==x and all(x&y for y in cycles)}
        if targets!=set(fill(x)):
            raise ArithmeticError(x)
        count+=len(targets)
    print('final',len(final),'partial',len(pieces),'completions',count)
