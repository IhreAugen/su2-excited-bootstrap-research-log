"""Electric energy in a rung parity sector. All blocks use exact Schur bounds."""
from fractions import Fraction as Q
from functools import cache
from itertools import product

SHIFT=Q(8194,100000)
COST={1:Q(68,100),2:Q(61,100),3:Q(545,1000),4:Q(47,100)}
BARE={1:Q(65,100),2:Q(55,100),3:Q(46,100),4:Q(36,100)}


def need(ok,where):
    if not ok:
        raise ValueError(where)


def joint(d,f):
    return Q(122-12*(d+f-2),100)


def private(s,x):
    # x is the price for an odd pair supplied by the exterior vertices.
    high=3-s
    two=2-s-Q(1,6)/high
    tests=[high,two]
    for m in (Q(1,4)/high,Q(1,6)/high,Q(1,9)/high+Q(1,6)/two):
        tests.append(Q(3,2)+x-s-m)
    need(min(tests)>0,tests)
    print('odd environment',x,'private lower',s,'minimum',min(tests))


def schur(degrees,outer,target,details=False):
    n=len(degrees)
    legs=[(k,) for k,d in enumerate(degrees) for _ in range(d-(n-1))]
    if n==2:
        legs.append((0,1))
    m=len(legs)
    terms={}

    @cache
    def block(mask,l):
        diagonal=sum(Q(j*(j+2),4) for j in l)+m*SHIFT-target
        for i,axes in enumerate(legs):
            if mask>>i&1:
                diagonal+=outer if len(axes)==1 else Q(6,5)
                continue
            child=mask|(1<<i)

            def cost(k,active):
                if k==len(axes):
                    return 1/block(child,active)
                j=axes[k]

                def at(value):
                    return cost(k+1,active[:j]+(value,)+active[j+1:])
                if active[j]==0:
                    return at(1)
                if active[j]==1:
                    return (at(0)+3*at(2))/4
                return max(at(1),at(2))
            diagonal-=Q(mask.bit_count()+1,4)*cost(0,l)
        need(diagonal>0,(degrees,target,mask,l,diagonal))
        terms[mask,l]=diagonal
        return diagonal

    for mask in range(1<<m):
        for l in product(range(3),repeat=n):
            if mask or min(l)>0:
                block(mask,l)
    p=min(terms,key=terms.get)
    if details:
        return terms
    print('degree','-'.join(map(str,degrees)),'target',target,'blocks',len(terms),
          'least at',p,'lower millionths',int(10**6*terms[p]))


def main():
    trial=Q(210373058,2567398685)
    need(trial>SHIFT,'vacuum shift')
    for s,x in ((Q(6,5),0),(Q(139,100),Q(3,10)),(Q(34,25),Q(1,4))):
        private(s,x)
    for d in COST:
        schur((d,),Q(6,5),BARE[d])
        schur((d,),Q(139,100),COST[d])
    for d in range(1,4):
        for f in range(d,4):
            t=joint(d,f)
            need(BARE[d]+BARE[f]>=t,'separated pair')
            schur((d,f),Q(34,25),t)
    try:
        schur((3,),Q(139,100),Q(548,1000))
    except ValueError as exc:
        mask,levels,value=exc.args[0][2:]
        need(value<0 and not mask and levels==(1,),'wrong negative control')
        print('failed test 3 at 137/250, block',mask,levels,'upper millionths',-int(-value*10**6))
    else:
        raise ValueError('control passed')


if __name__=='__main__':
    main()
