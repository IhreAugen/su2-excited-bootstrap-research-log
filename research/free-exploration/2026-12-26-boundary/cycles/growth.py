"""Rational certificate for all open connected complexes with two events per face.

Each glued edge joins just two faces. Open chains of nontrivial corner
indices have at most five faces until closed. Select a longest such chain.
No reference pressure or computed spectral value is an input.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product,permutations
from math import comb,prod


def require(ok,label):
    if not ok:
        raise ArithmeticError(label)


a=Q(1,1000)
zeta=Q(1003,1000)
B=Q(11,250)
gamma=Q(3,4)-a
slack=Q(11155,10000)
half=(Q(1,2),Q(1,2),Q(57736,100000))
# Potential on each pending glued edge, indexed by number of colored ends.
edge=tuple(Q(k,10000) for k in (5390,8572,13537))
# Potential for one nonempty open colored chain of a given length.
path=(None,)+tuple(Q(k,10000) for k in (8417,11457,11394,10885,10480))


@cache
def activity(glue,paint):
    r=4-sum(glue)
    if r>2 or any(x and not (glue[i-1] and glue[i]) for i,x in enumerate(paint)):
        return Q()
    kinds=[paint[i]+paint[(i+1)%4] for i,u in enumerate(glue) if u]
    q=kinds.count(0)
    m=kinds.count(1)
    require(m%2==0,'even number of changes')
    v=Q(1)
    if r:
        v=sum((-1)**(i+j)*comb(q,i)*comb(m//2,j)*gamma/
              (r*(gamma-B)+Q(3,2)*i+2*j) for i in range(q+1) for j in range(m//2+1))
    require(v>0,'positive length integral')
    return zeta/(4*gamma**2)*v*slack**r*prod(half[h] for h in kinds)


def paths_to_close(length):
    # A 1 marks the unique possible completion of an existing colored path.
    # Different directions are paired with the other endpoint later.
    if length<=1:
        return ((0,0,0),)
    return ((0,)*(5-length),(1,)+(0,)*min(2,5-length))


def options(h,k):
    # Pad neither endpoint: an omitted direction cannot contribute. If
    # the number of available choices differs, use any injection.
    variants=set()
    for x,y in product(paths_to_close(h),paths_to_close(k)):
        for xx,yy in product(permutations(x),permutations(y)):
            variants.add(tuple(sorted(zip(xx,yy))))
    return sorted(variants)


def transfer(length,cap,legs,close):
    if legs==1:
        if length<5 and not close:
            yield path[length+1]/path[length]
    elif close:
        if length>=2:
            yield 3/path[length]
    else:
        for other in range(1,min(cap,4-length)+1):
            yield path[length+other+1]/(path[length]*path[other])


def corner(i,mask,labels,h,k,finish):
    if labels[i]!=1:
        return Q(1)
    legs=mask[i-1]+mask[i]
    if i<2:
        choices=transfer((h,k)[i],h,legs,finish[i])
    else:
        choices=(x for length in range(1,h+1) for close in range(2)
                 for x in transfer(length,h,legs,close))
    return max(choices,default=Q(0))


@cache
def extras(mask,labels):
    # labels[i] = -1 exactly when neither neighboring side is incoming.
    total=Q()
    for glue in product(*((1,) if t else (0,1) for t in mask)):
        for paint in product(*((t,) if t>=0 else (0,1) for t in labels)):
            w=activity(glue,paint)
            if not w:
                continue
            for i,b in enumerate(glue):
                if b:
                    c=edge[paint[i]+paint[(i+1)%4]]
                    w=w/c if mask[i] else w*c
            total+=w*path[1]**sum(x and labels[i]<0 for i,x in enumerate(paint))
    return total


@cache
def direction(h,k,finish):
    best=Q(0)
    for tail in product(range(2),repeat=3):
        mask=(1,)+tail
        choices=[(0,1) if mask[i-1] or mask[i] else (-1,) for i in (2,3)]
        for rem in product(*choices):
            labels=(int(h>0),int(k>0))+rem
            transitions=prod(corner(i,mask,labels,h,k,finish) for i in range(4))
            best=max(best,transitions*extras(mask,labels))
    return best


def step(h,k):
    return max(sum(direction(h,k,finish) for finish in variant) for variant in options(h,k))


def arithmetic():
    require(slack**6>=Q(52,27) and 3*half[2]**2>=1,'outward rounding')
    x=zeta/4
    s=3-3*B-a
    A=Q(1,4)/(s-Q(3,2))+Q(3,4)/(s+Q(1,2))-1/s
    require(3*x*A<B,'tree')
    print('event-pair weight',zeta,'time',a,'gamma',gamma,'tree',3*x*A,'vs',B)
    print('pending edge',*edge,'path',*path[1:])
    first=extras((0,)*4,(-1,)*4)
    print('initial step',first,'upper in millionths',-(-10**6*first.numerator//first.denominator))
    pairs=[(h,k) for h in range(6) for k in range(h+1)]
    count=0
    ratios=[]
    for h,k in pairs:
        t=step(h,k)
        variants=options(h,k)
        count+=len(variants)
        ratios.append(t)
        print('chain lengths',h,k,'choices',len(variants),'maximum',t,
              'upper in billionths',-(-10**9*t.numerator//t.denominator))
    print('cases',count,'max ratio',max(ratios))
    require(max(ratios)<1,'tree of possible partial maps')
    tree=x/(s-B)
    print('bare rooted tree',tree,'core plus tree',first+tree)
    y=Q(1001,1003)
    n=1
    while (n+1)*(2*n+1)*y>n*(2*n-1):
        n+=1
    value=(tree+first)*2*n*(2*n-1)*y**n
    print('two marks after translation','maximum at',n,'upper',-(-value.numerator//value.denominator))
    require(value<10**7,'marked constant')


if __name__=='__main__':
    arithmetic()
