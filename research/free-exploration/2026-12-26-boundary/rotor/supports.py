"""Rational supporting lines for a square sheet of O(4) rotors, all spins."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, lcm

S = F(9114, 10000)
KMAX = 7
BIG = F(9178, 10000)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def diagonal():
    # L=6. Values of 2 cos, not two independent nearest-neighbor signs.
    vals = (2, 1, -1, -2, -1, 1)
    unit = 10**10
    trace = sum(isqrt((4-x-y)*unit**2//4) for x in vals for y in vals)
    lo = F(trace, 36*unit)
    check(lo*lo > S, "diagonal floor")
    print("diagonal lower", lo, "squared floor", S)
    # Upper endpoints of 2*cos(pi k/12), used for L=24.
    def half(n):
        a = isqrt(n*unit**2)
        return (a,a+1)
    a,b = half(2)
    c,d = half(3)
    p,q = half(6)
    first = [(2*unit,2*unit), ((p+a)//2,(q+b+1)//2), (c,d),
             (a,b), (unit,unit), ((p-b)//2,(q-a+1)//2), (0,0)]
    vals = [r for _,r in first]+[-s for s,_ in first[-2::-1]]
    vals += vals[-2:0:-1]
    check(len(vals)==24,"L=24")
    trace = sum(isqrt((4*unit-x-y)*unit//4) for x in vals for y in vals)
    lo = F(trace, 24**2*unit)
    check(lo*lo > BIG, "second diagonal floor")
    print("diagonal lower",lo,"squared floor", BIG)


def bisect(row):
    """de Casteljau at one half. Rescale both lists by the same positive 2^n."""
    a, b = [], []
    while row:
        a.append(row[0] << (len(row)-1))
        b.append(row[-1] << (len(row)-1))
        row = [x+y for x, y in zip(row, row[1:])]
    return a, b[::-1]


def positive(coeff, limit=16):
    """Integer signs of the Bernstein coefficients on dyadic subintervals."""
    den = lcm(*(x.denominator for x in coeff))
    scaled = [int(x*den) for x in coeff]
    n = len(scaled)-1
    scale = factorial(n)
    p = [x*(scale//comb(n,j)) for j, x in enumerate(scaled)]
    row = [sum(comb(i,j)*p[j] for j in range(i+1)) for i in range(n+1)]
    pending = [(row,0)]
    deepest = 0
    while pending:
        a, depth = pending.pop()
        deepest = max(depth, deepest)
        if min(a) > 0:
            continue
        if a[0] <= 0 or a[-1] <= 0 or depth == limit:
            return None
        pending.extend((r,depth+1) for r in bisect(a))
    return deepest


def certify(beta, delta):
    tail = delta-1+beta*(KMAX+1)*(KMAX+3)/4
    check(tail > 1, "spin tail")
    prev, curr, depth = [], [F(1)], 0
    for j in range(KMAX+1):
        a = delta+beta*j*(j+2)/4
        b = 1-1/tail if j == KMAX else 1
        nxt = [a*x for x in curr]+[F(0)]
        for i, x in enumerate(curr):
            nxt[i+1] += b*x
        for i, x in enumerate(prev):
            nxt[i+1] -= x
        level = positive(nxt)
        if level is None:
            return None
        depth = max(level, depth)
        prev, curr = curr, nxt
    return depth


def candidates(first=12, last=114):
    """Search uses only the upper certificates. A rejection proves nothing."""
    for k in range(first, last+1):
        beta = F(k,100)/S
        lo, hi = 0, 100000
        while hi-lo > 1:
            mid = (lo+hi)//2
            if certify(beta, F(mid,10**5)) is None:
                lo = mid
            else:
                hi = mid
        d = F(hi,10**5)
        depth = certify(beta, d)
        check(depth is not None, "support")
        yield k, hi, depth


def read_table(path):
    data = {}
    for line in path.read_text().splitlines():
        if line.startswith("line "):
            _, k, d, _ = line.split()
            k, d = int(k), F(int(d), 10**5)
            check(k not in data and certify(F(k,100)/S,d) is not None, "saved support")
            data[k] = d
    check(sorted(data) == list(range(12,115)), "slope range")
    return data


if __name__ == "__main__":
    diagonal()
    print("units: slope times 50, delta times 100000, deepest dyadic split")
    for row in candidates():
        print("line", *row)
