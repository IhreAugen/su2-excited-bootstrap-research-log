"""Choose rational parameters, followed by separate verification."""

from estimate import Q, polys, prove, tail, paths, need
import argparse
from functools import cache


def up(x, k):
    return Q(-(-x * k // 1), k)


@cache
def budgets():
    return [(Q(p["budget"]), Q(p["gap"])) for p in paths()]


def cost_bound(R, tst):
    b = tst[-1].bernstein(R)
    c = (tst[-1] + tst[3]).bernstein(R)
    need(len(b) == len(c) and all(v > w for w, v in zip(b, c, strict=True)), "degree elevation")
    eps = up(max(-u / (v - u) for u, v in zip(b, c, strict=True)), 10**9) + Q(1, 10**9)
    prove(tst, R, eps)
    return eps


def pen(R, fn):
    u = Q(1, 2)
    z = fn(R, u)[2](R)
    x = Q(1)
    for _ in range(5):
        y = fn(R, x)[2](R)
        if not y:
            break
        x = up(x - y * (x - u) / (y - z), 10**9)
    x = up(x * Q("1.0002"), 10**6)
    return x


def choose(R, eps, low, high):
    options = []
    for i in range(low, high + 1):
        T = Q(i, 10)
        d = T * eps + Q(3, 2) * sum(tail(R, T))
        g, s = max([(g / T, s) for s, g in budgets() if s > d] + [(Q(0), Q(0))])
        options.append((-g, d, T, s))
    a, d, T, s = min(options)
    return T, s, -a, d


def suggest(R, fn=polys):
    x = pen(R, fn)
    eps = cost_bound(R, fn(R, x))
    T, s, g, d = choose(R, eps, 100, 220)
    return [R, T, x, eps, s, g, d]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("values", nargs="*")
    args = parser.parse_args()
    for q in args.values or [
        ".45",
        ".47",
        ".4735",
        ".48",
        ".49",
        ".5",
        ".505",
        ".507",
        ".51",
        ".515",
        ".52",
        ".525",
        ".526",
        ".527",
        ".528",
        ".529",
        ".53",
        ".531",
        ".535",
    ]:
        out = suggest(Q(q))
        print(*(str(float(y)) for y in out[:5]), out[5], -(-out[6] * 10**12 // 1), flush=True)


if __name__ == "__main__":
    main()
