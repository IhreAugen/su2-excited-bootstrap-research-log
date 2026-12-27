"""Rational certificate for unit-time conditional smoothing in ENDPOINT.md."""
from fractions import Fraction as F
from math import factorial


def require(ok):
    if not ok:
        raise ArithmeticError('endpoint estimate')


def exponent(x, degree=24):
    """Taylor majorant after reduction to [0,1]."""
    parts = int(x)+1
    w = x/parts
    lower = sum(w**j/factorial(j) for j in range(degree+1))
    upper = lower+w**(degree+1)/factorial(degree+1)/(1-w/(degree+2))
    return lower**parts, upper**parts


def heat(t, sign, kmax=16):
    # Terms are (k+1)^2 exp(-k(k+2)t/4). Enclose every exponential
    # before doing the alternating sum, and round the interval outwards.
    scale = 10**13
    a = b = 0
    for k in range(kmax+1):
        lo, hi = exponent(t*k*(k+2)/4)
        m = (k+1)**2*scale
        x, y = m//hi, -(-m//lo)
        if sign**k == 1:
            a, b = a+x, b+y
        else:
            a, b = a-y, b-x
    # The ratio starting at kmax is at most 1/2 and decreases.
    require(2*(kmax+2)**2 <= (kmax+1)**2*exponent(t*(2*kmax+3)/4)[0])
    return F(a-y, scale), F(b+y, scale)


def half_step():
    pmin = heat(F(1), -1)
    pmax = heat(F(1, 2), 1)
    require(pmin[0] > F('0.0088') and pmax[1] < 12)
    cap = F('7.25')
    require(12 < F('0.0088')*exponent(cap)[0])
    # For each power k, integral over 0 < u < t < 1 of (t-u)^k.
    mean = sum(F(a, (k+1)*(k+2)) for a, k in [(64, 2), (16, 1)])
    require(mean == 8)
    require((27-2*cap-mean)**2 > F(9, 4)*mean and 27 > 2*cap+mean)
    print('p1 antipode', *pmin)
    print('p1/2 diagonal', *pmax)
    print('log ratio <', cap, 'mean centered path norm squared <=', mean,
          'negative log contraction gain < 27')


def rearrangement():
    # Worst allocation of residual variance checked with indivisible
    # unit atoms, including ties and partially occupied quantiles.
    from itertools import product
    values, counts = [8, 1, 15, 8, 0], [3, 5, 2, 1, 4]
    support = sorted((x for x, c in zip(values, counts) for _ in range(c)), reverse=True)
    best = [0]*(len(support)+1)
    for use in product(*(range(c+1) for c in counts)):
        gain = sum(x*y for x, y in zip(use, values))
        best[sum(use)] = max(best[sum(use)], gain)
    require(all(z == sum(support[:k]) for k, z in enumerate(best)))
    print('finite quantile test', best)


if __name__ == '__main__':
    half_step()
    rearrangement()
