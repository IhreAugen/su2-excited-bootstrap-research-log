"""Recheck the obstruction from explicit boxes using Arb, without rates.py.

The unshifted weight is recovered by inversion. The improved exponent
is certified by maximizing a quotient via binary entropy.
"""

from math import prod
from functools import cache
from flint import arb as R, fmpq as Q, ctx

ctx.prec = 512
TIMES = [Q(0)] + [Q(k, 4) for k in range(8, 97)]
START = Q(1, 100)


def require(test, *args):
    if not test:
        raise ArithmeticError(args)


def lower(a):
    scale = 10**11
    z = (a * scale).lower().floor().unique_fmpz()
    require(z is not None, "floor")
    return Q(z, scale)


def phi(x):
    return (-R(x)).exp().log1p()


def moment(m, p, n):
    return n * (R(m) / n) ** R(p)


def value(m, p, q, n):
    return q * moment(m, p, n).log1p() - moment(m, p * q, n).log1p()


@cache
def price(p, q, n, t, v, fixed):
    c = v * t
    if R(c) >= (p - 1) * R(2).log():
        return None
    require(0 < R(c) < (p - 1) * R(2).log(), "price range")

    # Invert the unshifted test on the full unit interval.
    left, right = Q(0), Q(1)
    for _ in range(51):
        mid = (left + right) / 2
        h = value(mid, Q(1), p, 1)
        if h < c:
            left = mid
        else:
            require(h > c, "inversion")
            right = mid
    cost = value(left, p, q, 1)
    if p <= 2:
        root = R(c / p).exp()
        m = root - 1
        for _ in range(8):
            m = root * (1 + moment(m, p, n)) ** R(1 / p) - 1
        test = p - 1 - m ** R(p) - (p * q - 1) * (1 + m ** R(p)) ** 2 * m ** R(p * q - p)
        if not fixed or not test < 0:
            cost = cost.min(value(m, p, q, n))
    require(cost > 0, "positive cost")
    return lower(cost / t)


def entropy(t):
    z = (-R(t)).exp()
    return z.log1p() + t * z / (1 + z)


def comparison(y, b, q, d):
    """Sufficient for q phi(y t)+dt >= phi(b t) at every t > 0."""
    if y == b:
        return True

    def slope(u):
        return q * entropy(y * u) - entropy(b * u)

    lo, hi = Q(0), Q(1)
    while slope(hi) > 0:
        hi *= 2
        require(hi < 10**6, "entropy bracket")
    require(slope(hi) < 0, "entropy endpoint")
    for _ in range(33):
        v = (lo + hi) / 2
        e = slope(v)
        if e > 0:
            lo = v
        else:
            require(e < 0, "entropy")
            hi = v
    return phi(b * lo) < q * phi(y * hi) + d * lo


def next_rate(y, q, costs):
    upper = y
    for _ in range(32):
        req = []
        for i, z in enumerate(costs):
            if z is not None:
                req.append(
                    z
                    if i + 1 == len(TIMES)
                    else z + lower(phi(upper * TIMES[i + 1]) / TIMES[i + 1])
                )
        d = min(req)
        if comparison(y, Q(0), q, d):
            return Q(0), d
        l, h = 0, 10**7
        while h > l + 1:
            mid = (l + h) // 2
            a = Q(mid, 10**7)
            if a >= y or comparison(y, a, q, d):
                h = mid
            else:
                l = mid
        if Q(h, 10**7) >= upper:
            return upper, d
        upper = Q(h, 10**7)
    return upper, d


def axis(sides, fixed, start=START):
    boxes = [(3, 3, 3)]
    lower_energy = [start]
    cols = [[start] * len(TIMES)]
    y = Q(1)
    for size in sides[1:]:
        for _ in range(3):
            old = boxes[-1]
            new = (*old[1:], size)
            q = Q(prod(new), prod(old))
            # Search allowed predecessors in the actual list of boxes.
            sources = {2: -1}
            for i, box in enumerate(boxes):
                if max(box) <= old[0] and min(box) < old[0]:
                    sources[min(box)] = i
            row = [Q(0)]
            for j, t in enumerate(TIMES[1:], 1):
                opts = []
                for z, last in sources.items():
                    v = Q(0)
                    for i in range(last + 1, len(boxes)):
                        a = lower_energy[i]
                        if cols[i][j] is not None:
                            a = min(a, cols[i][j])
                        v += a * Q(prod(old), prod(boxes[i]))
                    w = price(
                        Q(old[0], z),
                        q,
                        6 if len(boxes) == 1 else 3,
                        t,
                        v,
                        fixed or size < sides[-1],
                    )
                    if w is not None:
                        opts.append(w)
                row.append(min(opts) if opts else None)
            y, d = next_rate(y, q, row)
            k = len(boxes)
            print(k, d, y, flush=True)
            if y == 0:
                return
            boxes.append(new)
            cols.append(row)
            lower_energy.append(d)
    raise ArithmeticError(("inconclusive", sides))


if __name__ == "__main__":
    for sides in [(3, 4, 7), (3, 4, 6, 7), (3, 4, 5, 7), (3, 4, 5, 6)]:
        print("fixed" if sides[-1] == 6 else "at least", sides)
        axis(sides, sides[-1] == 6)
    print("PASS independent s/x < 1/100")
