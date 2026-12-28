"""Second computation using FLINT by electric layer, power series and Arb."""

from functools import cache
from pathlib import Path
import csv
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent), str(ROOT.parent / "shear")]
from shear.alternate import groups, route  # noqa: E402
from alternate_check import (  # noqa: E402
    Q,
    P,
    x,
    arb,
    exact,
    short_data,
    large_box,
    recover,
    ladders,
    form,
    sign,
    verify,
    floor,
)

RMAX = Q(1403, 2000)
K = Q(4469, 1000)
C = 54 * Q(901013, 10**7)
LAM = Q(207, 200)
THETA = Q(3, 53)


@cache
def thresholds(R):
    def interpolate(replacement):
        grid = [(t, replacement if 10 * t == 7 else v) for t, v in ladders()["gt12"]]
        values = []
        for (a, u), (b, v) in zip(grid, grid[1:]):
            if R <= a:
                break
            m = (v - u) / (b - a)
            g = u + (x - a) * (m + K * (x - b))
            verify(g(a) == u and g(b) == v, "parabolic endpoints")
            c = min(R, b)
            values.extend([u, g(c)])
            turn = (a + b - m / K) / 2
            if a < turn < c:
                values.append(g(turn))
        return min(values)

    return [floor(R, k) for k in ("gap", "gt6", "gt12")] + [
        interpolate(Q(87, 50)),
        interpolate(Q(93, 50)),
        floor(R, "gt27"),
    ]


def heat(R, t):
    limits = thresholds(R)
    data = groups()
    total = arb(0)
    verify(
        t >= 8 and 2 * R * K * LAM < C + Q(35, 4) and (-3 * arb(t) * (1 - R / LAM) / 4).exp() * 7 < 1,
        "trace",
    )
    for j, n in data:
        weight = Q(1)
        if j < 35:
            val = limits[sum(j > i for i in (6, 12, 18, 26, 27))]
        else:
            h = Q(j, 4)
            mean = h + C
            val = h - R * mean / LAM + K * R**2
            if j <= 60:
                shift = h - R * mean / (2 * LAM)
                verify((2 - arb(t) * (shift - val)).exp() < Q(1, 100000), "decay")
                weight = Q(1, 100000) + Q(3 * (18 + j // 3), 4) * (LAM / mean) ** 2
        total += n * weight * arb(-val * t).exp()
    return total


def check_thermal(R, w, T, e, s, g):
    start, rate, n = route(s)
    verify(T >= w >= 8, "times")
    a = (1 + arb(-start * w / T).exp()).log() - w * e - 3 * heat(R, w) / 2
    b = 2 * (s - T * e) - 3 * heat(R, 2 * T) / 2
    verify(a > 0 and ((b > 0 and g * T == rate and g > 0) or (b < 0 and not g)), "costs")
    return [(v * 10**12).floor().unique_fmpz() for v in (a, b)] + [n]


def short(R, loss, eps, A, B, layers):
    p, N, H, W = A
    norm = N.copy()
    norm[7, 7] = sum(u.get((7, 7), Q(0)) for u in layers.values())
    b = P(p[:15]) + loss * x**14 * (16 - 15 * (x / R) ** 2)
    v = [
        x**i - Q(h, 100000) * x ** (8 - i % 2)
        for i, h in enumerate([0, 2633, 4453, 4462, 9409, 18066, 48231])
    ]
    y = [
        Q(k, 100000) * x ** (8 - i % 2)
        for i, k in enumerate([0, 5462, -1631, 8713, -8431, 53435, -15269, 417611])
    ]
    # Multiply the completed quadratic form by 53. Work directly in each spectral block.
    f = 53 * (form(H, v) - x * form(W, v) + b * form(norm, v)) + 3 * (
        form(H, y) - x * form(W, y) + b * form(norm, y)
    )
    for n, d in layers.items():
        if not n:
            continue
        h = Q(n, 4)
        neg = (h + C) * RMAX / LAM
        d0 = h + Q(227, 50) * RMAX**2 + neg
        if n <= 36:
            rest = Q(2, 25) + Q(7, 600) * (h - 3)
            support = (50 * rest + 3 * d0) / 53
        else:
            support = h + Q(223, 50) * RMAX**2 - neg - (Q(1, 2) if n <= 62 else Q(0))
        diff = d0 - support
        net = (53 * support - 3 * d0) / 50
        verify(n >= 12 and net > 0 and diff > 0 and support <= h - Q(223, 50) * RMAX**2, "levels")
        r = [(b + h) * z for z in v] + [P([])]
        for i in range(7):
            r[i + 1] -= x * v[i] * h
            for j in range(2, i + 1):
                r[i + 1 - j] -= x * v[i] * p[j]
        # In the scaled form, the two cross terms carry the same positive sign.
        for i in range(8):
            r[i] += Q(3, 50) * diff * y[i]
        f -= sum(
            z * (53 * r[i] * r[j] / net + (3 * support + Q(159, 50) * diff) * y[i] * y[j])
            for (i, j), z in d.items()
        )
    _, G, E, M = B
    c = [0, 2125, 3225, 6371, 3000, 33915, 96834, 373689]
    a = [x**i - Q(h, 10**6) * x ** (8 + i % 2) for i, h in enumerate(c)]
    size = form(G, a)
    val = x * form(M, a) - form(E, a)
    return [
        sign(b - Q(223, 50) * x * x, R, "lower", 2),
        sign(Q(227, 50) * x * x - b, R, "upper", 2),
        sign(f, R, "square", 14),
        sign(size, R, "norm"),
        sign(val, R, "reward", 2),
        sign((2 * val + (2 * eps - 3 * b) * size)(P([R, -1])), R, "bias"),
    ]


def run(path):
    A, B = short_data(), large_box()
    layers = recover(A)
    print("R T floor_x1e12 (early late) periods cells gap")
    with path.open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(exact, line)
            verify(Q(1, 2) <= R <= RMAX, "interval")
            checks = short(R, w, e, A, B, layers)
            print(R, T, *check_thermal(R, u, T, e, s, g), sum(checks), g, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "table.csv")
