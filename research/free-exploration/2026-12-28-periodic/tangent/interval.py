"""Repeat the wave recursion and check thermal margins by interval arithmetic."""

from pathlib import Path
import csv
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "variance"))
from alternative import (  # noqa: E402
    K,
    C,
    LAM,
    Q,
    x,
    P,
    arb,
    verify,
    exact,
    short_data,
    large_box,
    recover,
    thresholds,
    groups,
    floor,
    form,
    sign,
    route,
)


def thermal(R, t):
    gap, six, twelve, eighteen, six_more, floor27 = thresholds(R)
    u, v = Q(121, 100), Q(27, 20)
    verify(t >= 8 and 7 * (-3 * arb(t) * (1 - R / LAM) / 4).exp() < 1, "tail")
    verify(floor(Q(11, 20), "gt6") - v > K * (Q(177, 250) - Q(11, 20)) ** 2, "chord")
    total = arb(0)
    for q, n in groups():

        def add(mult, val):
            return mult * arb(-t * val).exp()

        if q <= 12:
            if q == 6:
                verify(n == 9, "first rank")
                total += add(n, gap)
            elif q == 9:
                verify(n == 12, "long windings")
                total += add(n, six)
            else:
                verify(n == 126 and q == 12, "four fundamental labels")
                total += add(6, six) + add(18, max(u, six)) + add(102, max(v, six))
        elif q <= 27:
            total += add(n, twelve if q <= 18 else eighteen if q <= 26 else six_more)
        else:
            e = Q(q, 4)
            s = e + K * R**2 - R * (e + C) / LAM
            verify(2 * K * R < (C + e) / LAM and s > 0, "slope")
            coeff = Q(11, 10)
            if q <= 60:
                a = floor27 if floor27 > s else s
                d = e + K * Q(17, 25) ** 2 - a
                verify(d >= 5, "root positions")
                j = q // 3
                # Expanded square and fourth moment bounds, directly on H.
                moment = 4 * q * R**2 + R**4 * Q((j + 54) * (3 * j + 182), 16)
                if s < a:
                    coeff = 1 + 2 * t * (a - s) / 3
                coeff *= Q(1, 500000) + moment / (d * d * (d + 3) ** 2)
                s = a
            total += add(n * coeff, s)
    return total


def audit(R, w, eps, short, long, levels):
    k = Q(1403, 2000)
    r = max(k, R)
    p, n, h, g = short
    gram = n.copy()
    gram[7, 7] = sum(d.get((7, 7), Q(0)) for d in levels.values())
    # Expansion of 1 + 15(1-z) + 8(1-z)^4.
    z = (x / R) ** 2
    b = P(p[:15]) + w * x**14 * (24 - 47 * z + 48 * z**2 - 32 * z**3 + 8 * z**4)
    a = [
        x**i - Q(c, 100000) * x ** (8 - i % 2)
        for i, c in enumerate([0, 2633, 4453, 4462, 9409, 18066, 48231])
    ]
    u = [
        Q(c, 100000) * x ** (8 - i % 2)
        for i, c in enumerate([0, 5462, -1631, 8713, -8431, 53435, -15269, 417611])
    ]

    def F(t):
        return form(h, t) - x * form(g, t) + b * form(gram, t)

    balance = 53 * F(a) + 3 * F(u)
    for ell, d in levels.items():
        if not ell:
            continue
        e = Q(ell, 4)
        neg = (e + C) / LAM
        if ell <= 36:
            slope = (
                50 * (Q(2, 25) + Q(7, 600) * (e - 3)) + 3 * (e + Q(227, 50) * k * k + k * neg)
            ) / 53
        else:
            slope = e + Q(223, 50) * k**2 - k * neg - (Q(1, 2) if ell <= 62 else 0)
        s = r / k * slope + (1 - r / k) * (e - Q(223, 50) * r * k)
        upper = e + Q(227, 50) * r * r + neg * r
        D = upper - s
        net = (53 * s - 3 * upper) / 50
        verify(ell >= 12 and s <= e - Q(223, 50) * r * r and min(net, D) > 0, "support")
        residue = [(b + e) * v for v in a] + [P([])]
        for j, v in enumerate(a):
            residue[j + 1] -= x * e * v
            for i in range(1, j):
                residue[i] -= x * p[j + 1 - i] * v
        # The constant row never contributes on these layers.
        residue = [v + 3 * D * y / 50 for v, y in zip(residue, u, strict=True)]
        balance -= sum(
            c * (53 * residue[i] * residue[j] / net + (3 * s + Q(159, 50) * D) * u[i] * u[j])
            for (i, j), c in d.items()
        )
    _, N, H, W = long
    a = [
        x**i - Q(c, 10**6) * x ** (8 + i % 2)
        for i, c in enumerate([0, 2125, 3225, 6371, 3000, 33915, 96834, 373689])
    ]
    size = form(N, a)
    reward = x * form(W, a) - form(H, a)
    return sum(
        [
            sign(b - Q(223, 50) * x**2, R, "lo", 2),
            sign(Q(227, 50) * x**2 - b, R, "hi", 2),
            sign(balance, R, "dual", 14),
            sign(size, R, "norm"),
            sign(reward, R, "reward", 2),
            sign((reward + (eps - 3 * b / 2) * size)(P([R, -1])), R, "bias"),
        ]
    )


def run():
    A, B = short_data(), large_box()
    layers = recover(A)
    print("R T floor_x1e12 (early late) periods cells gap")
    with (BASE / "table.csv").open() as f:
        for fields in list(csv.reader(f))[1:]:
            R, T, t, w, e, s, g = map(exact, fields)
            verify(Q(17, 25) < R <= Q(177, 250) and T >= t >= 8, "range")
            cells = audit(R, w, e, A, B, layers)
            start, speed, count = route(s)
            early = (1 + arb(-start * t / T).exp()).log() - t * e - 3 * thermal(R, t) / 2
            late = 2 * (s - T * e) - 3 * thermal(R, 2 * T) / 2
            verify(
                early > 0
                and (
                    (g > 0 and g * T == speed and g <= Q(75, 1136) and late > 0)
                    or (g == 0 and late < 0)
                ),
                "propagation",
            )
            print(
                R,
                T,
                *[(v * 10**12).floor().unique_fmpz() for v in (early, late)],
                count,
                cells,
                g,
                flush=True,
            )


if __name__ == "__main__":
    run()
