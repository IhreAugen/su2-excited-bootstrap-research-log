"""A rational approximation to the single-face wavefunction in character coordinates."""

from fractions import Fraction as F
from math import ceil
from pathlib import Path
from functools import cache
import json
import argparse


def guard(ok, where):
    if not ok:
        raise ArithmeticError(where)


def profile(depth, p):
    """Backward recurrence of the compressed Jacobi problem, psi[0]=1."""
    x = F()
    ratios = []
    for j in range(depth, 0, -1):
        x = 1 / (2 * (j * (j + 2) + p) - x)
        ratios.append(x)
    u = [F(1)]
    for y in ratios[::-1]:
        u.append(y * u[-1])
    return u


def trial(depth=8):
    a, b = F(0), F(1)
    for _ in range(88):
        p = (a + b) / 2
        if profile(depth, p)[1] > 2 * p:
            a = p
        else:
            b = p
    # Round every coefficient onto an explicit rational grid for the independent proof.
    grid = 10**22
    return tuple(F(round(grid * u), grid) for u in profile(depth, b))


def square(a):
    """Product decomposition chi_i chi_j = sum_{|i-j|:2:i+j} chi_n."""
    b = [F() for _ in range(2 * len(a) - 1)]
    for i, u in enumerate(a):
        for j, v in enumerate(a):
            for n in range(abs(i - j), i + j + 1, 2):
                b[n] += u * v
    return tuple(b)


def residual(a):
    """Pointwise upper bound on the local ratio error."""
    p = a[1] / 2
    gap = a[0] - sum((i + 1) * u for i, u in enumerate(a) if i)
    guard(gap > 0 and min(a) > 0, "trial positivity")
    u = (*a, F(), F())
    q = sum(
        (i + 1) * abs((i * (i + 2) + p) * x - (u[i - 1] + u[i + 1]) / 2) for i, x in enumerate(u[:-1])
    )
    return p, q / gap


@cache
def weight():
    a = trial()
    v = square(a)
    return tuple(u / v[0] for u in v)


def area(w, n):
    return sum((u / (i + 1)) ** n for i, u in enumerate(w))


def patch(w, A, size):
    """Expectation of a contractible fundamental loop enclosing a disk of the given area."""
    t = [x / (i + 1) for i, x in enumerate(w)]
    b = [(i + 1) * x**size for i, x in enumerate(t)] + [F()]
    return sum((b[i - 1] + b[i + 1]) * x ** (A - size) / (i + 1) for i, x in enumerate(t)) / area(w, A)


def pairs(w, A):
    """Two-point Gram entries of plaquette characters on a periodic plane."""
    t = [x / (i + 1) for i, x in enumerate(w)]
    v = list(w) + [F(), F()]
    u = [v[i + 1] + v[i - 1] for i in range(len(w) + 1)]
    v = u + [F()]
    inv = 1 / area(w, A)
    diag = inv * sum((v[i + 1] + v[i - 1]) * x ** (A - 1) / (i + 1) for i, x in enumerate(t))
    off = inv * sum((u[i] / (i + 1)) ** 2 * x ** (A - 2) for i, x in enumerate(t))
    return diag, off


def out(name, x, d=15):
    k = 10**d
    print(name, "x", k, "in", k * x // 1, ceil(k * x))


def data():
    return dict(basis="chi_(n/2)", grid=10**22, integers=[int(x * 10**22) for x in trial()])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    if args.save:
        with args.save.open("x") as f:
            print(json.dumps(data(), indent=2), file=f)
    a = trial()
    e, d = residual(a)
    w = weight()
    out("Jacobi parameter", e, 20)
    out("local residual", d, 20)
    out("one-face lower", e - d)
    out("first Fourier multiplier", w[1] / 2)
    out("two-dimensional norm of the layer", area(w, 16))
    out("squared layer integral", area(square(w), 16))
    for k in range(1, 5):
        out("disk area %d" % k, patch(w, 16, k))
    diag, off = pairs(w, 16)
    out("one plaquette squared", diag)
    out("two distinct plaquettes", off)
