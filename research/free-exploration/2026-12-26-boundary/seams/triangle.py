"""Fixed-time conditional cumulants of the three faces meeting at a cube corner."""
from fractions import Fraction as Q
from itertools import product,permutations
from functools import cache
from math import prod
from random import Random

D=range(4)
V=range(3)


def check(x,where):
    if not x:
        raise ArithmeticError(where)


def mul(a,b):
    if a==0 or b==0:
        return a+b,1
    if a==b:
        return 0,-1
    return 6-a-b,1 if (a-b)%3==2 else -1


def neg(a):
    return 1 if not a else -1


# Direct coordinate moments: W_i = Re(U_i X_i conjugate(U_{i+1})).
# Each X_i is a prescribed basis quaternion on the two outer sides.
@cache
def raw_slots(x):
    return tuple((a,*mul(a,x)) for a in D)


@cache
def heat_link(indices,X):
    if not indices:
        return Q(1)
    if len(indices)%2:
        return Q()
    (s,a),(t,b)=indices[:2]
    if len(indices)==2:
        return X**(3*(t-s))/4 if a==b else Q()
    (u,c),(v,d)=indices[2:]
    A=int(a==b and c==d)
    B=int(a==c and b==d)+int(a==d and b==c)
    return X**(3*(t-s+v-u))*(3*A+(2*B-A)*X**(8*(u-t)))/48


def direct(ts,values,X):
    counts=[tuple(j for j,p in enumerate(ts) if p==i) for i in V]

    @cache
    def moment(items):
        size=[sum(i in items for i in c) for c in counts]
        if len(set(x%2 for x in size))>1:
            return Q()
        total=Q()
        for term in product(*(raw_slots(values[j]) for j in items)):
            f=prod(s for a,b,s in term)
            for i in V:
                inds=tuple((j,a if ts[j]==i else b)
                           for j,(a,b,_) in zip(items,term)
                           if ts[j]==i or (ts[j]+1)%3==i)
                f*=heat_link(inds,X)
                if not f:
                    break
            total+=f
        return total

    @cache
    def joint(items):
        val=moment(items)
        for s in range(1,1<<len(items),2):
            if s+1==1<<len(items):
                continue
            part=tuple(a for j,a in enumerate(items) if s>>j&1)
            val-=joint(part)*moment(tuple(i for i in items if i not in part))
        return val

    return joint(tuple(range(6))),moment


def angular_slots(x,y):
    for c in D:
        a,s=mul(x,c)
        b,t=mul(a,y)
        yield b,c,s*t*neg(y)


def angular(ts,values,X,moment):
    I=[tuple(j for j,p in enumerate(ts) if p==i) for i in V]

    def link(a,b,c,d,picked):
        r,s=I[a],I[b]
        L=min(r[1],s[1])-max(r[0],s[0])
        v=X**(3*(r[1]-r[0]+s[1]-s[0]))
        h=(c!=0)+(d!=0)
        if not picked:
            return v if not h else Q()
        if L<=0:
            return v*X**(-8*L)/3 if h==2 else Q()
        q=X**(2*L)
        return v*((q**-3+3*q)/4-1,(q**-3-q)/4,(3*q**-3+q)/12)[h]

    # Two selected links or three. The center is shared by the connected component.
    normal=baseline=Q()
    for x in product(*(angular_slots(values[l],values[h]) for l,h in I)):
        if any(x[i][0]!=x[i-1][1] for i in V):
            continue
        factor=Q(prod(f for a,b,f in x),4**3)
        for col in D:
            for mask in (3,5,6,7):
                normal+=factor*prod(link(i,i-1,col,x[i][0],mask>>i&1) for i in V)
            baseline+=factor*prod(X**(3*sum(abs(t-u) for t,u in zip(I[i],I[i-1])))/4 for i in V)
    removed=[]
    for bits in ((0,i,j) for i,j in product(range(2),repeat=2)):
        a=tuple(sorted(I[i][bits[i]] for i in V))
        b=tuple(sorted(I[i][1-bits[i]] for i in V))
        removed.append(moment(a)*moment(b))
    check(baseline==removed[0],('outer tensor',ts,values))
    return normal-sum(removed),baseline


if __name__=='__main__':
    rng=Random(722814)
    keys=sorted(set(permutations((0,0,1,1,2,2))))
    for trial in range(3):
        signs=[0,0,0]
        nonzero=0
        for t in keys:
            vals=[0]*6
            if trial==1:
                # Both layers individually give nonzero moments with noncommuting outer factors.
                vals=[1+x for x in t]
            elif trial==2:
                vals=[rng.randrange(4) for j in t]
            x=(Q(3,4),Q(9,10),Q(4,5))[trial]
            ref,mom=direct(t,vals,x)
            value,base=angular(t,vals,x,mom)
            check(value==ref,(trial,t,vals,value,ref))
            signs[1+(ref>0)-(ref<0)]+=1
            nonzero+=base!=0
        print('trial',trial,'interleavings',len(keys),'negative zero positive',*signs,
              'nonzero cancellation',nonzero)
