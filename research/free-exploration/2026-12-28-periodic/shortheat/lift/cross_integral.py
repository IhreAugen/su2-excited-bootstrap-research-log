"""Second contraction using 14 Haar nodes and ball matrix exponentials."""

from math import prod
from face_check import check_profiles
from ring_columns import TIME, rows, HERE
from flint import ctx, arb
from ring import orbit, check
from cross_cube import contract, transform


def anchor():
    ctx.prec = 192
    hist = check_profiles()
    t = arb(TIME) / 100000
    check(0 < t and t * t < 3, "time")
    data = {}
    with (HERE / "kernel.txt").open() as ref:
        for line, other in zip(rows(), ref, strict=True):
            check(line == other.strip(), "charge")
            a, b, c, d, n, A, B, P = map(int, line.split())
            for key in orbit((a, b, c, d)):
                check(key not in data, "disjoint")
                data[key] = ((A + P + 1) // 2, B)
    bounds = contract([transform(data, t, i) for i in range(2)])
    r, d = bounds[0, 0].root(6), bounds[3, 0].root(6)
    for (p, k), w in bounds.items():
        if (p, k) in [(0, 0), (3, 0)]:
            continue
        m = 2 * p + k
        check(w > 0 and w < r ** (6 - m) * d**m, "mixed")
    costs = [(r + arb(j) * d / 36).root(4) for j in [18, 10, 6, 4, 2, 1, 0]]
    price = (-2 * t).exp()
    total = arb(0)
    for key, n in hist.items():
        *e, h = key
        k = 24 - sum(e)
        even = prod(a**b for a, b in zip(costs, e, strict=True))
        total += n * even * ((arb(2) / 3) ** h * d ** (4 * k)).root(16)
    print("root bounds", r.root(4).str(13), d.root(4).str(13))
    print("shifted trace", (price * total).str(15))
    check(price * total < arb("71.56"), "C anchor")
    return price * total


if __name__ == "__main__":
    anchor()
