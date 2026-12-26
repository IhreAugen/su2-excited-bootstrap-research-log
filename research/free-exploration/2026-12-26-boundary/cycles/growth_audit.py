"""Second derivation of the local certificate by enumerating paths in the octahedron.

Uses exact coordinate path lists, polynomial multiplication for the vertical
integral, and a separate maximization over previously present sides.
"""
from fractions import Fraction as Q
from itertools import product,permutations,combinations
from math import prod
from functools import cache

corners=range(4)
e0=tuple(Q(k,10000) for k in (5390,8572,13537))
u=(None,)+tuple(Q(k,10000) for k in (8417,11457,11394,10885,10480))


def check(t,detail):
    if not t:
        raise ArithmeticError(detail)


def rays():
    result={i:set() for i in range(6)}
    result[0].add((3,0))
    count=0
    # End at the first ray. List all distinct continuations which use
    # an unvisited ray or close at the far end of the same chain.
    for h in range(1,6):
        for tail in permutations(range(1,6),h):
            walk=(0,)+tail
            if any(x//2==y//2 for x,y in zip(walk,tail)):
                continue
            end=int(h>=2 and walk[-1]//2!=0)
            new=len({2,3,4,5}.difference(walk))
            result[h].add((new,end))
            count+=1
    print('octahedral paths from one ray',count,'choices',[(h,sorted(t)) for h,t in result.items()])
    return result


@cache
def local(bond,color):
    live=[i for i in corners if bond>>i&1]
    if len(live)<2:
        return Q()
    if any(color>>i&1 and not(i in live and (i-1)%4 in live) for i in corners):
        return Q()
    k=[((color>>i)&1)+((color>>((i+1)%4))&1) for i in live]
    # Let y=exp(-u/2); expand the vertical polynomial in y.
    polynomial=[1]
    for power in [3]*k.count(0)+[4]*(k.count(1)//2):
        p=polynomial
        polynomial=[i-j for i,j in zip(p+[0]*power,[0]*power+p)]
    r=4-len(live)
    g=Q(749,1000)
    x=Q(1003,4000)
    v=Q(1) if not r else sum(w*g/(r*Q(705,1000)+Q(i,2)) for i,w in enumerate(polynomial))
    return x/g**2*v*Q(11155,10000)**r*Q(1,2)**(len(k)-k.count(2))*Q(57736,100000)**k.count(2)


@cache
def moves(h,i,selected,finish):
    # selected=-1: either end of an unrestricted old chain at a remote corner.
    gains=[]
    for a in range(1,h+1):
        if selected!=-1 and a!=selected:
            continue
        if i==1:
            if a<=4 and finish!=1:
                gains.append(u[a+1]/u[a])
        else:
            if a>=2 and finish!=0:
                gains.append(3/u[a])
            if finish!=1:
                gains.extend(u[c+a+1]/u[a]/u[c] for c in range(1,h+1) if c+a+1<6)
    return max(gains,default=Q())


@cache
def angle_choices(h,k,fa,fb):
    total={}
    for color in range(16):
        if ((color&1)>0)!=(h>0) or ((color&2)>0)!=(k>0):
            continue
        for bond in range(1,16,2):
            w=local(bond,color)
            if not w:
                continue
            for mask in range(1,16,2):
                if mask&bond!=mask:
                    continue
                cost=w
                for i in corners:
                    if bond>>i&1:
                        j=(i+1)%4
                        t=e0[((color>>i)&1)+((color>>j)&1)]
                        cost=cost/t if mask>>i&1 else cost*t
                    if color>>i&1:
                        inc=((mask>>i)&1)+((mask>>((i-1)%4))&1)
                        cost*=u[1] if not inc else moves(h,inc,(h,k,-1,-1)[i],(fa,fb,-1,-1)[i])
                known=(mask|((mask<<1)&15)|(mask>>3))&color
                key=(mask,known)
                total[key]=total.get(key,Q())+cost
    return max(total.values(),default=Q())


def verify():
    shapes=rays()
    audit={}
    variants=0
    for h in range(6):
        for k in range(h+1):
            score=Q(0)
            for (a,b),(c,d) in product(shapes[h],shapes[k]):
                # Test ALL partial matchings, including the case where
                # an unrelated previous edge forbids a direction.
                for x,y,z,w in product(range(4),range(2),range(2),range(2)):
                    if x+y>a or z+w>b or x+z>c or y+w>d:
                        continue
                    val=sum(v*angle_choices(h,k,*flags) for v,flags in
                            zip((x,y,z,w),((0,0),(0,1),(1,0),(1,1))))
                    score=max(score,val)
                    variants+=1
            audit[h,k]=score
    root=Q()
    for color,bond in product(range(16),repeat=2):
        j=local(bond,color)*u[1]**color.bit_count()
        for i in corners:
            if bond>>i&1:
                j*=e0[((color>>i)&1)+((color>>((i+1)%4))&1)]
        root+=j
    print('direction matchings',variants,'root',root)
    print('independent maximum',max(audit.values()))
    import growth
    check(root==growth.extras((0,)*4,(-1,)*4),'initial')
    for pair,c in audit.items():
        check(c==growth.step(*pair) and c<1,(pair,c,growth.step(*pair)))
    print('matched initial and all',len(audit),'pairs of lengths')


if __name__=='__main__':
    verify()
