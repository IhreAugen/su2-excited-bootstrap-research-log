"""Projected normal currents on two separated planes: exact constants and incidence."""
from fractions import Fraction as Q
from itertools import combinations,product
from bounds import check,up,sqrt_up


def geometry(L):
    # Check the two chosen outer layers fit every possible periodic distance.
    def move(v,i,sign):
        return tuple((x+sign*(j==i))%L for j,x in enumerate(v))
    def incident(v):
        return {(v,i) for i in range(3)}|{(move(v,i,-1),i) for i in range(3)}
    for d in range(2,1+L//2):
        p,q=0,d
        ext=[(p,-1),(q,1)] if d==2 else [(p,1),(q,1)]
        hidden=[(x+t)%L for x,t in ext]
        check(len(set(hidden))==2 and not set(hidden)&{p,q},'between')
        check((hidden[0]-hidden[1])%L not in [1,L-1],'two hidden stars')
        targets={((x,y,z%L),2) for x,y in product(range(L),repeat=2)
                 for z in (p-1,p,q-1,q)}
        sets=[]
        for z in hidden:
            seen={}
            for x,y in product(range(L),repeat=2):
                v=(x,y,z)
                edges=incident(v)
                check(len(edges)==6 and len(edges&targets)==1,'five other edges')
                for e in edges:
                    if e in seen:
                        w=seen[e]
                        check(any(move(v,i,s)==w for i in (0,1) for s in (-1,1)),'neighbors')
                    seen[e]=v
            sets.append(set(seen))
        check(not sets[0]&sets[1],'overlap')
    print('L',L,'pitches',L//2-1,'layer and star checks passed')


def main():
    # Hodge lower bound on one normal line after conditioning on both tangential planes.
    for a in [Q(1),Q('.7462')]:
        s=sqrt_up(8*a)
        eta=1/(1+s)
        print('W cap',a,'Hodge eta >=',-up(-eta))
        for gain in [0,1,2]:
            d=(1-eta)*(2-Q(gain,6))
            M=4+d
            loss=d/M
            print('improved normal sides',gain,'M <=',up(M),
                  'vs any',up(sqrt_up(loss)),'both currents',up(loss))
            if a<1 and gain:check(4*loss<1,'one-quarter')
        check(4*(1-eta)*Q(5,3)<4+(1-eta)*Q(5,3),'two sides')
    for L in [6,7,8,9,10,13,16,20]:geometry(L)


if __name__=='__main__':
    main()
