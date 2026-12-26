"""Check the zero coupling row of the event experiment by Cartesian moments."""
from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt
from event_input import build,plus,ordinary,inner,op,lam,add,check
from field_series import signature,I,J,edges
from moment_check import encode,independent


def gradients(word,basis):
    ans=defaultdict(list)
    for k,w in enumerate(word):
        for j,x in enumerate(w):
            if abs(x)>=I:continue
            # Left insertion; d(U^{-1}) = U^{-1} (-i).
            v=w[:j]+((basis,x) if x>0 else (x,-basis))+w[j+1:]
            ans[abs(x)].append(word[:k]+(v,)+word[k+1:])
    return ans


def fields(col):
    terms={}
    for m,z in col.items():
        add(terms,ordinary(m),z)
    grp=defaultdict(list)
    for m,v in terms.items():
        grp[signature(m)].append((m,v,gradients(m,I),gradients(m,J)))
    return grp


def cartesian(f,g):
    val,d=Q(),Q()
    for key in f.keys() & g.keys():
        for m,c,i,j in f[key]:
            for n,a,k,l in g[key]:
                val+=a*c*independent(encode(m+n))
                for weight,x,y in [(1,i,k),(2,j,l)]:
                    for e in x.keys() & y.keys():
                        d+=weight*c*a*sum(independent(encode(u+v)) for u in x[e] for v in y[e])
    return val,d


def exact():
    _,_,den,cols=build(3,'alternating','cycle3')
    raw=[fields(x) for _,x in cols]
    n=len(cols)
    out=[[[Q() for _ in raw] for _ in raw] for k in range(2)]
    print('terms',*[sum(map(len,x.values())) for x in raw])
    for i,(_,f) in enumerate(cols):
        for j,(_,g) in enumerate(cols[:i+1]):
            pair=cartesian(raw[i],raw[j])
            check(pair==(inner(f,g),inner(f,op(g,lambda x:x))),'Cartesian pair')
            for k,x in enumerate(pair):
                out[k][i][j]=out[k][j][i]=x/den
    print('independent Cartesian moments',independent.cache_info().currsize)
    for tag,mat in zip(('Haar','gradient'),out):
        print(tag)
        for row in mat:print(*row)
    check(out[1][0][0]==Q(16,243),'first gradient')
    return out


def empirical(ex):
    import numpy as np
    from event_analysis import form,HERE
    with np.load(HERE/'event_batches.npz',allow_pickle=False) as r:
        samples=[form(x,8) for x in r['zero']]
    for idx,test in [(2,ex[0]),(1,ex[1])]:
        a=np.asarray([s[idx] for s in samples])
        err=a.mean(0)-np.array(test,float)
        se=np.std(a,axis=0,ddof=1)/np.sqrt(len(a))
        z=np.abs(err)/(se+1.e-13)
        print('empirical',idx,'max abs difference %.8g max |z| %.6f'%(np.max(np.abs(err)),z.max()),
              'locations >2SE',np.count_nonzero(np.triu(z)>2))


if __name__=='__main__':
    import sys
    ans=exact()
    if '--numerical' in sys.argv:empirical(ans)
