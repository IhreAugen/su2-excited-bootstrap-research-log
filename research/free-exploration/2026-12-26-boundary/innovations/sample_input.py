"""Generate a tilted half-strip geometry and exact first two test columns."""
from math import sqrt
from fractions import Fraction as Q
from field_series import (I,Layer,make_source,directed_response,ordinary,add,edges)
from shape import box,check


def make(n,profile,probe,boundary='flat',alpha=Q(3,2)):
    layer=Layer(n,profile,boundary)
    ne,faces,_,_=box(n,boundary)
    v,square=make_source(layer,probe)
    norm=sqrt(square)
    data=[[ne,len(faces),len(layer.X)]]
    for e in sorted(layer.X):
        data.append([e,layer.sign[e],v.get(e,0)/norm])
    data.extend([s,len(w),*w] for s,w in faces)
    record={}
    directed_response(layer,v,square,record=record,alpha=alpha)
    for k in ('f','y'):
        out={}
        for m,c in record[k].items():
            add(out,ordinary(m),c)
        data.append([len(out)])
        for m,c in sorted(out.items()):
            check(not (edges(m)&layer.X),'column in hidden variables')
            w=[float(c)/norm,len(m)]
            for word in m:
                check(all(abs(e)<=ne or abs(e)==I for e in word),'pin')
                w.extend([len(word),*word])
            data.append(w)
    return ''.join(' '.join(map(str,x))+'\n' for x in data)


if __name__=='__main__':
    import sys
    print(make(int(sys.argv[1]),*sys.argv[2:]),end='')
