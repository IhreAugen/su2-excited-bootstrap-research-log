"""Integrate the connected, fully wrapped order-2L graph (a single labelled cycle).

Each interval has two endpoints, each overlap carries one of three exponential
terms of f. Integrate the gaps between endpoints before multiplying by L/4**L.
No reference numbers or files are read.
"""

import argparse
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, prod

SLOPE2 = (3, -1, 0)
MULT4 = (1, 3, -4)


def cycle(size):
    if size < 3:
        raise ValueError(size)
    # status of vertex i: absent = 0, active = 1, closed = 2.
    # bond i joins i and i+1. Off means at least one of the two is inactive.
    off = 3

    @cache
    def integrate(status, mode):
        k = status.count(1)
        if not k:
            return F(status.count(2) == size)
        rate2 = 6 * k - sum(SLOPE2[c] for c in mode if c != off)
        if rate2 < 3 * k:
            raise ArithmeticError((rate2, status, mode))
        result = F()
        for i, st in enumerate(status):
            left, right = (i - 1) % size, (i + 1) % size
            if st == 2:
                continue
            states = status[:i] + (st + 1,) + status[i + 1 :]
            if st == 1:
                if not status[left] or not status[right]:
                    continue
                new = list(mode)
                new[left] = new[i] = off
                result += integrate(states, tuple(new))
            else:
                edges = [e for e, j in ((left, left), (i, right)) if status[j] == 1]
                if status[left] == 2 or status[right] == 2:
                    raise ArithmeticError("a completed interval had an unseen neighbor")
                for choice in product(range(3), repeat=len(edges)):
                    new = list(mode)
                    for e, c in zip(edges, choice, strict=True):
                        new[e] = c
                    w = F(prod(MULT4[c] for c in choice), 4 ** len(choice))
                    result += w * integrate(states, tuple(new))
        return 2 * result / rate2

    volume = integrate((1,) + (0,) * (size - 1), (off,) * size)
    states = integrate.cache_info().currsize
    integrate.cache_clear()
    return F(size, 4**size) * volume, states


def estimate(L):
    """Rayleigh test exp(u) and an integrated trace bound."""

    # integral exp(-4z) f''(z) dz = 9/40 + 1/24 = 4/15
    # R_w=1/[15(4+w^2/4)^2].  R_0=1/240.
    def moment(n):
        return F(comb(2 * n - 2, n - 1), 4 ** (n - 1))

    return 2 * moment(2 * L) / 240**L, F(3, 2) * moment(L) / 126**L


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("L", nargs="*", type=int, default=[3, 4, 5, 6])
    print("L states B_L exact   (2/L) B_L decimal   B_L^(1/L) decimal   lower   upper")
    for L in parser.parse_args().L:
        value, states = cycle(L)
        lower, upper = estimate(L)
        if not 0 < lower <= value <= upper:
            raise ArithmeticError((L, value, lower, upper))
        print(
            L,
            states,
            value,
            "%.12e" % (2 * value / L),
            "%.11f" % (float(value) ** (1 / L)),
            lower,
            upper,
            flush=True,
        )
