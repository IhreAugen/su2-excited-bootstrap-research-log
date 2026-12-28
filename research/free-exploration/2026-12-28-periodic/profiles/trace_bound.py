"""From exact positive rows to heat bounds, including both parities above the cut."""

from functools import cache
from rows import THIS, BASE, LOWER, STAR, START, Q, need, targets
from trace37 import census, previous, RHO, M, up
import sys

sys.path.insert(0, str(THIS.parent / "tiers"))
from graded import data  # noqa: E402
from combined import Poly, r, bilinear  # noqa: E402


@cache
def grid():
    series = {"gap": [], "gt12": [], "gt27": [], "ramp": []}
    low = previous(Q(1, 2))
    series["gap"].append((Q(1, 2), min(low["first"], low["other"]) + (LOWER - BASE) / 4))
    for x, key, y in targets():
        points = series[key]
        if not points:
            need(x == START, "first", key)
            if key == "ramp":
                need(0 < y < 1 - x <= 1 - BASE * x * x / 3, "initial neutral")
            else:
                need(Q(int(key[2:]) + 1, 4) - LOWER * x * x >= y, "initial mass")
        else:
            a, b = points[-1]
            need(
                a < x and b - y >= (BASE / 3 if key == "ramp" else LOWER) * (x - a) ** 2,
                "decrease",
                key,
                x,
            )
        points.append((x, y))
    last = series["gap"][-1][0]
    need(
        series["gap"][1][0] == START and series["gt12"][-1][0] == series["gt27"][-1][0] == last,
        "coverage",
    )
    # Sixth-order vector. N77 and W77 are not used here.
    (_, N, H, W), _ = data()
    v = [Poly([0] * j + [1]) for j in range(7)]
    trial = (r * bilinear(W, v, v) - bilinear(H, v, v) - LOWER * r * r * bilinear(N, v, v)).drop(2)
    need(min(trial.bernstein(last)) > 0, "Rayleigh")
    return series


def lower(R, key):
    points = grid()[key]
    need(START <= R <= points[-1][0], "domain")
    if R == points[0][0]:
        return points[0][1]
    for (a, x), (b, y) in zip(points, points[1:]):
        if R <= b:
            return ((b - R) * x + (R - a) * y) / (b - a) - (BASE / 3 if key == "ramp" else LOWER) * (
                R - a
            ) * (b - R)
    raise ArithmeticError("outside")


def support(R, q):
    return (lower(R, "ramp") * min(q, 37) + (1 - R) * max(0, q - 37)) / 4


@cache
def counts():
    (a, b, c), hidden, coeff, majorant = census()
    cut = 0
    rest = [0, 0]
    for j in range(1, 13):
        rest[j % 2] += coeff[j]
    for line in (THIS.parent / "filters" / "census.txt").read_text().splitlines():
        _, q, j, _, d = map(int, line.split())
        need((q - j) % 2 == 0, "energy parity")
        rest[j % 2] -= d
        if q > 27:
            cut += d
    need(sum(rest) == hidden and min(rest) >= 0 and 0 < cut < c, "counts")
    return (a + b, c - cut, cut, rest[1], rest[0]), coeff, majorant


def floors(R):
    R = Q(R)
    p = [lower(R, k) for k in ("gap", "gt12", "gt27")]
    rate = 1 - R
    need(2 * LOWER * R <= STAR + Q(37, 4), "star monotonicity")
    p += [rate * q / 4 + LOWER * R * R - STAR * R for q in (37, 38, 39)]
    need(p[0] > 0 and p == sorted(p), "min-max", R)
    return tuple(p)


def tail(R, T):
    T, R = Q(T), Q(R)
    numbers, c, D = counts()
    beta = floors(R)
    m = [n * up(a * T) for n, a in zip(numbers, beta[:-1], strict=True)]
    x = up(3 * T * (1 - R) / 4)
    need(T > 0 and 0 < x <= RHO, "tail")
    series = sum(c[i] * x ** (i - 13) for i in range(13, M)) + D * x ** (M - 13) / RHO**M
    return tuple(m + [up(beta[-1] * T) * series])


if __name__ == "__main__":
    print("multiplicities", *counts()[0])
    print("R T floors (all gt12 gt27 q37 q38 q39) ceil_tail_x1e12")
    for R, T in zip(
        [R for R, _ in grid()["gap"][1:]], [16, 19, 24, 31, 45, 67, 100, 20000], strict=True
    ):
        total = sum(tail(R, T))
        print(R, T, *floors(R), -(-total * 10**12 // 1), flush=True)
