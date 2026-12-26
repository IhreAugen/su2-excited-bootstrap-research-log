"""Periodic cofacial neighborhoods and exact two-retention probabilities."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb
from winding import check


def adjacent(n):
    incidence=defaultdict(set)
    def move(x,i):
        return tuple((y+int(j==i))%n for j,y in enumerate(x))
    for x in product(range(n),repeat=3):
        for i,j in combinations(range(3),2):
            face={(x,i),(x,j),(move(x,i),j),(move(x,j),i)}
            for edge in face:
                incidence[edge].update(face-{edge})
    return incidence


def retained(degree,h):
    # Order uniformly from largest to smallest. The first must be one of
    # the two nominated vertices. For the other one to win, all vertices
    # before it except the first must be exclusive neighbors of the first.
    size=2+2*degree-h
    ans=Q()
    for before in range(degree-h+1):
        ans+=Q(2,size)*Q(1,size-1)*Q(comb(degree-h,before),comb(size-2,before))
    return ans


def main():
    for n in (6,7,8,9):
        a=adjacent(n)
        check(len(a)==3*n**3 and all(len(t)==12 for t in a.values()),'degree')
        root=((0,0,0),0)
        near=set().union(*(a[j] for j in a[root]))-a[root]-{root}
        check(len(near)+len(a[root])<=144,'near count')
        counts=Counter(len(a[root]&a[j]) for j in near)
        check(all(a[root].isdisjoint(a[j]) for j in a
                  if j not in near|a[root]|{root}),'distant overlap')
        print('L',n,'degree',len(a[root]),'second',len(near),'overlaps',sorted(counts.items()))
    for h in range(13):
        value=retained(12,h)
        check(value==Q(2,13*(26-h)),'selection')
        print('shared',h,'probability',value)


if __name__=='__main__':
    main()
