"""Charged full-path comparison. All inequalities use fractions; displays use decimals."""
from fractions import Fraction as Q
from itertools import combinations, product


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def exp_bounds(x):
    if x<0:
        a,b = exp_bounds(-x)
        return 1/b,1/a
    power, total = Q(1),Q(1)
    for n in range(1,25):
        power *= x/n
        total += power
    check(x<26,'tail')
    return total,total+(x/25)*power/(1-x/26)


def zero_mean_ratio(d, delay):
    # Lower bound for eta in the fundamental sector.
    x = Q(delay,d)
    low,high = exp_bounds(-x/2)
    # 1+3q^4-4q^3=(1-q)^2*(1+2q+3q^2)
    return (1-high)**2*(1+2*low+3*low**2)/(1+3*high**4)


def walk_legs():
    links = tuple(range(6))   # two opposite orientations for each axis
    faces = [(i,j) for i,j in combinations(links,2) if i//2!=j//2]
    rows = {}
    for tags in product(range(2),repeat=6):
        split = sum(tags[i]!=tags[j] for i,j in faces)
        k = sum(tags)
        rows[k] = max(rows.get(k,-1),split)
    for k,m in sorted(rows.items()):
        K = 8*6*m
        print('legs',k,'vs',6-k,'m',m,'K',K,'angle <=',Q(K,K+1))
    return max(rows.values())


def casimirs():
    # Check the Casimir centroid and the exact conditional mean after
    # separating the trivial character, up to spin 500.
    for n in range(1,1001):
        mass = sum(2*j+1 for j in range(n+1))
        check(mass==(n+1)**2,'dimension')
        weighted = sum((2*j+1)*j*(j+1) for j in range(n+1))
        check(2*weighted==mass*(mass-1),'centroid')
        remainder = sum((2*j+1)*(mass-1-2*j*(j+1)) for j in range(1,n+1))
        check(remainder==1-mass,'nonzero centroid')
    print('character square checks through n = 1000')


def show(x):
    return f'{float(x):.12g}'


if __name__=='__main__':
    m = walk_legs()
    d = 6
    K = 8*d*m
    check(m==8,'corner')
    print('Gaussian-to-physical loss',Q(1,1+K))
    print('black star auxiliary loss',Q(1,1+8*d*12))
    print('all separate links auxiliary loss',Q(1,1+8*d*12))
    for dt in (Q(1,8),Q(1,2),Q(1),Q(2),Q(4),Q(8),Q(16),Q(32),Q(64)):
        eta = zero_mean_ratio(d,dt)
        check(0<eta<1,'loss')
        print('delay',dt,'eta',show(eta),'two sides loss',show(eta/(1+K)),
              'single leg loss',show(eta/(1+8*d*4)))
    casimirs()
