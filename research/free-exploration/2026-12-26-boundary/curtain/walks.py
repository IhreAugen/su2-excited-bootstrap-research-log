"""Bound the integrated matrix inverse between two distinct designated rungs."""
from fractions import Fraction as Q
from charge import need
from itertools import product

A=Q(59,500)
G=Q(6,5)
TAU=Q(1,1000)
BETA=Q(99,1000)
XI=Q(101,100)


def chain(d,f):
    H=lambda n:2-2*BETA*n
    h=H(4)
    z=BETA/h
    scale=h/(H(d)*H(f))
    c=(d*d+6*d+f*f+6*f)*Q(1,2)
    tail=c*z**4/(1-4*z)
    direct=scale*(z+(d+f-2+min(d,f))*z**3+tail)
    rest=scale*max(4*(min(2,d,f)*z*z+tail),8*(2*min(d,f)*z**3+tail),16*tail)
    need(rest<=direct and 8*z<1,'walk tail')
    return direct,rest


def layout(L):
    # Check the walk counts by torus displacements. Removing edges can make
    # sites at distance 1 or 2 farther apart, hence the universal checks.
    root=(0,0)
    def reach(u):
        x,y=u
        return {((x+s)%L,y) for s in (-1,1)}|{(x,(y+s)%L) for s in (-1,1)}
    first=reach(root)
    count=0
    for i in product(range(L),repeat=2):
        if i==root:
            continue
        second=reach(i)
        need(len(first&second)<=2,'two-step')
        if i not in first:
            continue
        need(not first&second,'triangle')
        for s,t in product(range(8),repeat=2):
            left={i}|{x for j,x in enumerate(sorted(first-{i})) if s>>j&1}
            right={root}|{x for j,x in enumerate(sorted(second-{root})) if t>>j&1}
            if max(len(left),len(right))>3:
                continue
            d,f=len(left),len(right)
            n3=d+f-1+sum(y in reach(x) for x in left-{i} for y in right-{root})
            need(n3<=d+f-2+min(d,f),'three-step')
            count+=1
    return count


def main():
    need(A/(G-2*TAU)<BETA and XI**60<=2,'tilts')
    for d,f in product(range(1,4),repeat=2):
        adj,far=chain(d,f)
        need(adj<=chain(3,f)[0] and adj<Q(3,50),'propagator')
        print('walks',d,f,'adjacent and 2^k far upper millionths',
              *(-(-x.numerator*10**6//x.denominator) for x in (adj,far)))
    print('neighbor checks L=6..12',sum(layout(n) for n in range(6,13)))


if __name__=='__main__':
    main()
