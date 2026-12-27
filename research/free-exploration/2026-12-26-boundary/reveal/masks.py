"""Exact tests of mask differentiation, projected adjoints and random separators."""
from fractions import Fraction as F
from itertools import product
from math import comb


def require(a):
    if not a:
        raise ArithmeticError('mask identity')


def visible(record, mask):
    return tuple(v for j, v in enumerate(record) if not (mask >> j) & 1)


def projection(rows, key, y):
    sums = {}
    for (obs, w), val in zip(rows, y, strict=True):
        item = sums.setdefault(key(obs), [0, 0])
        item[0] += w
        item[1] += w*val
    return [F(sums[key(obs)][1], sums[key(obs)][0]) for obs, _ in rows]


def average(rows, y):
    return F(sum(w*v for (x, w), v in zip(rows, y, strict=True)), sum(w for x, w in rows))


def var(rows, y):
    return average(rows, [v*v for v in y])-average(rows, y)**2


def trajectory():
    # Each history is a pair of signs. The second sign is hidden behind time zero.
    rows = []
    for record in product(tuple(product([-1, 1], repeat=2)), repeat=3):
        (a, d), (b, e), (c, f) = record
        weight = (5+a*b+2*b*c)*(4+a*d+b*e+c*f)*(3+d*f)*(2+b*d)
        require(weight > 0)
        rows.append((record, weight))
    # Independent accumulation in power and Bernstein form.
    coeff = [F(0)]*4
    reveal = [F(0)]*4
    adjoints = 0
    for mask in range(8):
        k = mask.bit_count()
        groups = {}
        for obs, w in rows:
            groups.setdefault(visible(obs, mask), []).append((obs, w))
        losses = []
        gains = []
        for sample in groups.values():
            mass = sum(w for obs, w in sample)
            f = [a[0][0]*a[1][0]*a[2][0]+a[0][0]-2*a[2][0] for a, w in sample]
            losses.append(mass*var(sample, f))
            gsum = [0]*len(sample)
            rhs = F(0)
            for i in range(3):
                if not mask >> i & 1:
                    continue
                gi = [(i+1)*a[i][1]-a[i][0] for a, w in sample]
                mean = average(sample, gi)
                gi = [x-mean for x in gi]
                cond = projection(sample, lambda a: a[i], f)
                gains.append(mass*var(sample, cond))
                gsum = [x+y for x, y in zip(gsum, gi)]
                rhs += average(sample, [x*y for x, y in zip(cond, gi)])
            current = projection(sample, lambda a: tuple(s[0] for s in a), gsum)
            require(rhs == average(sample, [x*y for x, y in zip(f, current)]))
            adjoints += 1
        total = sum(w for a, w in rows)
        for j in range(4-k):
            factor = F((-1)**j*comb(3-k, j), total)
            coeff[k+j] += factor*sum(losses)
            reveal[k+j] += factor*sum(gains)
    require([i*v for i, v in enumerate(coeff)] == reveal)
    print('histories', len(rows), 'conditional adjoints', adjoints)
    print('mask polynomial in p', *coeff)
    print('independent projection polynomial', *reveal)


def geometry():
    # Check endpoints and periodic separations explicitly, including odd periods.
    positions = 0
    for n in range(12, 401):
        for periodic in (False, True):
            margin = (n+2)//3
            cuts = range(n//2) if periodic else range(margin, n-margin)
            require(6*len(cuts) >= n)
            for j in cuts:
                if periodic:
                    lengths = (n//2-1, n-n//2-1)
                    require(j < j+n//2 < n and sum(lengths)+2 == n)
                else:
                    lengths = (j, n-j-1)
                    require(sum(lengths)+1 == n)
                require(n <= 3*min(lengths) and 3*max(lengths) <= 2*n)
                positions += 1
    print('cyclic and open cut positions', positions)


def costs():
    # beta = 2 log(10/9)/log(3/2) < 13/25, tested without logs.
    require(F(10, 9)**50 < F(3, 2)**13)
    beta = F(13, 25)
    a = F(1, 50)
    require(beta+64*a/3 < 1 and 128*a > 2+beta)
    # e^(64/3) < 2^31 since log(2) > 2(1/3+1/81).
    require(F(64, 3) < 31*2*(F(1, 3)+F(1, 81)))
    print('exponents, upper loss and lower tail margin', beta+64*a/3, 128*a-2-beta)
    for d in (4, 12):
        pq = F(2**31, 10**12)
        require(4*d*pq < 1)
        print('degree', d, 'small-mask constant at most', 4*pq/(3*(1-4*d*pq)))


if __name__ == '__main__':
    trajectory()
    geometry()
    costs()
