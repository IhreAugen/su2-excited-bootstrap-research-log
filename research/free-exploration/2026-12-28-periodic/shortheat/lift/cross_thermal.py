"""Arb: sorted head masses at their caps, remaining mass at the
best tail rate. Check all six physical short-box curves."""

from fractions import Fraction as Q
from itertools import product
from collections import Counter
from flint import ctx, arb
from lift_bound import (
    Z,
    T0,
    CAP,
    ANCHORS,
    TARGET,
    CUTOFF,
    LOWER,
    SHIFT,
    lifted,
    later,
    cube,
    mesh,
)
from plan import SPECS
from paritysum import job
from cross_sector_heat import rank, shifts

ctx.prec = 384


def need(x, *k):
    if not x:
        raise ArithmeticError(k)


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def check(x, y, z):
    need(ball(x) < y and y < ball(z), x, y, z)


def C(f, u):
    levels = Counter()
    for row in (Z / "smallbox" / "census.txt").read_text().splitlines():
        s, h, k, l, d = map(int, row.split())
        levels[s, h] += d
    B = ball(T0)
    rho = ball(u) - B
    rest = ball(CAP) - (ball(LOWER) * B).exp()
    value = arb(0)
    pay = Q("1.47427" if f else "1.46944")
    tail = (-ball(pay) * rho).exp()
    for s in range(8):
        ladder = []
        for spec in SPECS:
            i, cut, v = spec.split(":")
            if int(i) != s.bit_count():
                continue
            n = sum(
                c for (k, h), c in levels.items() if k == s and h <= int(cut)
            ) - int(not s)
            ladder.append((n, Q(v)))
        ladder.sort()
        w = Q(3 - 2 * s.bit_count(), 3) if f else Q(1)
        if w <= 0:
            continue
        r = ball(w) * (-ball(ladder[-1][1]) * rho).exp()
        if not (ladder[-1][1] == pay and w == 1):
            need(r < tail, "tail")
        for (k, m), (j, b) in zip(ladder, ladder[1:]):
            rate = ball(w) * (-ball(m) * rho).exp()
            if rate < tail:
                continue
            need(rate > tail, "margin")
            mass = (j - k) * (-B * ball(m)).exp()
            value += mass * rate
            rest -= mass
    need(rest > 0)
    return value + tail * rest


def A(j, plus, u):
    z = arb(0)
    for f in range(1 + plus):
        h = C(f, u)
        check(cube(u, f, False), h, cube(u, f, True))
        w = (2 * ball(u)).exp() * h + (24 * ball("0.0836548") * ball(u)).exp()
        z += (w**9).root(4)
    price = (-(ball("4.47") + ball(SHIFT[j])) * ball(u)).exp()
    y = z / (plus + 1) * price - 1
    check(lifted(u, j, plus, False), y, lifted(u, j, plus, True))
    return y


def forward(j, p, u, t, cap):
    left = cap
    earned = arb(0)
    if not p:
        row = [[0, 3, 3], [1, 1, 4]]
        for i, k in product(row[int(j > 0)], row[int(j == 2)]):
            m = Q(job(2 + i + k)[0][3], 100000)
            need(m < CUTOFF)
            rate = ball(m + SHIFT[j])
            left -= (-rate * ball(u)).exp()
            earned += (-rate * ball(t)).exp()
    need(left > 0)
    ans = earned + left * (-ball(CUTOFF + SHIFT[j]) * ball(t - u)).exp()
    check(later(u, t, j, p, False), ans, later(u, t, j, p, True))
    return ans


def main():
    rank()
    for k, d in enumerate(shifts()):
        need(int((d * 10**6).unique_fmpz()) == 10**6 * SHIFT[k])
    for u in map(Q, ["5", "5.5", "6"]):
        for j in range(3):
            print("Arb A", u, j, *(A(j, p, u).str(15) for p in range(2)))
    for p, u in enumerate(ANCHORS):
        b = mesh(p)
        for n in [b - 1, b]:
            values = [forward(j, p, u, Q(n, 1000), A(j, p, u)) for j in range(3)]
            if n == b:
                need(all(x < ball(TARGET[p]) for x in values))
            else:
                need(any(x > ball(TARGET[p]) for x in values))
            print("Arb grid", p, n, *(x.str(14) for x in values))
    print("PASS cube and nested transfers in Arb")


if __name__ == "__main__":
    main()
