"""Separate the polynomial with distinct crossing faces by active-endpoint parity."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product, combinations
from math import factorial, comb


def require(b, label):
    if not b:
        raise ArithmeticError(label)


def graph(w):
    # Two dangling sides at a corner are different labels, with the same mask.
    v = list(product(range(w),repeat=2))
    labels = {a:1<<i for i,a in enumerate(v)}
    rows = []
    for x,y in v:
        for u,t in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]:
            if (u,t) not in labels or (u,t)>(x,y):
                rows.append(labels[x,y]|labels.get((u,t),0))
    return rows


def test(w):
    rows = graph(w)
    require(len(rows)==2*w*(w+1),'grid')
    patterns = Counter()
    for n in range(1,5):
        for ids in combinations(range(len(rows)),n):
            mask = 0
            for j in ids:
                mask ^= rows[j]
            if mask:
                continue
            count = [sum((rows[i]>>v)&1 for i in ids) for v in range(w*w)]
            require(max(count)==2,'low degree')
            patterns[n,count.count(2)]+=1
    require(patterns[2,1]==4 and sum(v for (k,j),v in patterns.items() if k==2)==4,
            'four corners')
    print('transverse width',w,'(terms, degree-two sites): multiplicities',sorted(patterns.items()))


if __name__=='__main__':
    require(Q(2,3)**5<Q(5,36),'tail')
    bound = Q(2,27)*sum(comb(2,i)*Q(factorial(i),3**(i+1)) for i in range(3))
    require(bound==Q(34,729),'order three')
    print('three-edge bound',bound,'large n bound',(Q(2,3)**5))
    for t in (3,4,5):
        test(t)
