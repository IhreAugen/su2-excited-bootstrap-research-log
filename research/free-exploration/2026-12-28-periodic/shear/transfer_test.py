"""Small exact transfers on a classical torus, adversarial paths and rounding checks."""

from itertools import product
from fractions import Fraction as Q
from copy import deepcopy
from rational import check, demand, book, power, SCALE


def row(n, horizontal, vertical):
    spins = list(product((0, 1), repeat=n))
    shift = [spins.index(s[n // 2 :] + s[: n // 2]) for s in spins]
    table = []
    for x in spins:
        d = horizontal ** sum(a == b for a, b in zip(x, x[1:] + x[:1]))
        table.append([d * vertical ** sum(a == b for a, b in zip(x, y)) for y in spins])
    return table, shift


def square(a, b):
    cols = list(zip(*b))
    return [[sum(u * v for u, v in zip(x, y)) for y in cols] for x in a]


def moment(matrix, perm):
    return sum(v[p] for v, p in zip(matrix, perm))


def double(a, h, v):
    # Four time layers. In the second description the time length is exactly two.
    k, flip = row(4, v, h)
    power = k
    for _ in range(a - 1):
        power = square(power, k)
    j = moment(power, flip)
    t, move = row(2 * a, h, v)
    twisted = standard = 0
    for i, p in enumerate(move):
        twisted += sum(x * t[q][p] for q, x in enumerate(t[i]))
        standard += sum(x * t[q][i] for q, x in enumerate(t[i]))
    doubled = moment(square(power, power), range(len(k)))
    demand(0 < j == twisted < standard and standard**2 + j**2 >= 2 * doubled, "change of cuts")
    return j, standard, doubled


def obstruction():
    # Two temporal slices allow a real frequency with half-turn eigenvalue -1.
    # For K=[[2,1],[1,2]], K^2 has weights 9 and 1. No odd partner exists.
    k = [[2, 1], [1, 2]]
    x = square(k, k)
    f = [1, 0]
    y = square(x, x)
    odd = (moment(x, [0, 1]) - moment(x, f)) // 2
    odd_square = (moment(y, [0, 1]) - moment(y, f)) // 2
    demand(odd == odd_square == 1 and 2 * odd_square > odd**2, "two slices")
    print("unpaired counterexample", odd, odd_square)


def negative(label, data):
    try:
        check(data)
    except (ArithmeticError, KeyError):
        print("rejected", label)
        return
    raise ArithmeticError(label)


def run():
    for a in (2, 3, 4, 5):
        print("width twisted untwisted double", a, *double(a, 2, 3))
    obstruction()
    r = book()[-1]
    check(r)
    bad = deepcopy(r)
    bad["space"][0][-1] = bad["space"][0][1]
    negative("unavailable half-time", bad)
    bad = deepcopy(r)
    for row in bad["space"]:
        del row[5:]
    negative("remove half-shift", bad)
    bad = deepcopy(r)
    bad["energy"][0][3] = "0.000000000001"
    negative("energy", bad)
    bad = deepcopy(r)
    bad["gap"] = "1"
    negative("exponent", bad)
    # Compare powers against integer cross-products, without logarithms.
    n = 0
    for q in (2, 3, 7, 19, 43):
        for p in (q + 1, 2 * q, 3 * q - 1):
            for x in (Q(1), Q(1, 2), Q(7, 31), Q(8, 17), Q(11, 10**22), Q(1, SCALE)):
                low, high = power(x, Q(p, q))
                demand(low**q <= x**p <= high**q, "rounded powers")
                n += 1
    print("direct cross-products", n)


if __name__ == "__main__":
    run()
