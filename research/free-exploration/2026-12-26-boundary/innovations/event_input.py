"""Exact test columns for the Poisson-event conditional response sampler."""
from collections import Counter
from fractions import Fraction as Q
from math import sqrt
from field_series import (I,Layer,make_source,op,inner,lam,directed_response,
                          ordinary,add,edges,scaled,plus)
from response import series
from shape import box,check


def build(n,profile,probe,bc='flat',depth=2):
    layer=Layer(n,profile,bc,depth)
    v,square=make_source(layer,probe)
    # The fourth order stationary columns are used only as variational functions.
    record={}
    directed_response(layer,v,square,record=record)
    f,y,_,_=series(record)
    d={m:s for m,s in record['y'].items()}
    candidates=[('f',record['f']),('D',d)]+[
        ('K'+str(k),{m:s for m,s in y.items() if lam(m)==k})
        for k in sorted(set(map(lam,y)))]
    basis=[]
    selected=[]
    for label,col in candidates:
        # Include a candidate iff it increases the Haar rank.
        h=col
        for a,b in basis:
            h=plus(h,scaled(a,-inner(a,h)/b))
        r=inner(h,h)
        if r:
            basis.append((h,r))
            selected.append((label,col))
    return layer,v,square,selected


def make(n,profile,probe,bc='flat',depth=2,summary=False):
    return encode(build(n,profile,probe,bc,depth),n,bc,5,summary)


def encode(info,n,bc,length,summary=False):
    l,v,sq,columns=info
    norm=sqrt(sq)
    ne,faces,_,_=box(n,bc,length)
    rows=[[ne,len(faces),len(l.X),len(columns)]]
    rows.extend([s,len(w),*w] for s,w in faces)
    rows.extend([e,l.sign[e],v.get(e,0)/norm] for e in sorted(l.X))
    for name,col in columns:
        out={}
        for k,c in col.items():
            add(out,ordinary(k),c)
        rows.append([len(out)])
        if summary:
            print(name,len(out),inner(col,col)/sq,inner(col,op(col,lambda d:d))/sq)
        for m,c in sorted(out.items()):
            check(not (edges(m)&l.X),'hidden test')
            check(sum(abs(e)==I for w in m for e in w)==1,'pin')
            row=[float(c)/norm,len(m)]
            for word in m:
                row.extend([len(word),*word])
            rows.append(row)
    local=[' '.join(map(str,row)) for row in rows]
    return ('\n'.join(local)+'\n').encode(),[k for k,c in columns]


if __name__=='__main__':
    import sys
    if '--summary' in sys.argv:
        for args in [(3,'alternating','cycle3'),(3,'flat','cycle3'),(4,'alternating','corner')]:
            make(*args,summary=True)
    else:
        sys.stdout.buffer.write(make(int(sys.argv[1]),*sys.argv[2:])[0])
