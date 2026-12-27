"""One-link conditional bounds. Only the rational wave coefficients are input."""

from fractions import Fraction as F
from math import ceil, comb, factorial
import json
from pathlib import Path

TRIAL = Path(__file__).resolve().parents[1] / "face" / "trial.json"


def require(test, message):
    if not test:
        raise ValueError(message)


def scale(p, a):
    return [x * a for x in p]


def add(p, q):
    return [
        (p[i] if i < len(p) else F()) + (q[i] if i < len(q) else F())
        for i in range(max(len(p), len(q)))
    ]


def sub(p, q):
    return add(p, scale(q, -1))


def mul(p, q):
    a = [F()] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i + j] += x * y
    return a


def wave():
    a = json.loads(TRIAL.read_text())
    require(a["basis"] == "chi_(n/2)" and a["grid"] == 10**22, "basis")
    w = [F()]
    c0, c1 = [F()], [F(1)]
    for z in a["integers"]:
        w = add(w, scale(c1, F(z, a["grid"])))
        c0, c1 = c1, sub(mul([0, 2], c1), c0)
    return w


def bernstein(p, left, right):
    """All Bernstein coefficients on [left,right] (in increasing index order)."""
    d = len(p) - 1
    v = [
        sum(p[i] * comb(i, j) * left ** (i - j) for i in range(j, d + 1)) * (right - left) ** j
        for j in range(d + 1)
    ]
    return [sum(v[j] * F(comb(i, j), comb(d, j)) for j in range(i + 1)) for i in range(d + 1)]


def positive(p, name):
    lowest = min(min(bernstein(p, F(i, 8), F(i + 1, 8))) for i in range(-8, 8))
    require(lowest > 0, (name, lowest))
    print("Bernstein", name, "degree", len(p) - 1, "lower x 1e10", 10**10 * lowest // 1)


def shape():
    phi = wave()
    d = [i * z for i, z in enumerate(phi) if i]
    positive(phi, "phi")
    positive(d, "derivative")
    positive(sub(scale(phi, F(361, 500)), scale(d, 2)), "score")
    # |(3 log(phi)'-.99) sqrt(1-x^2)| <=.046
    error = sub(scale(d, 3), scale(phi, F(99, 100)))
    positive(sub(scale(mul(phi, phi), F(46, 1000) ** 2), mul([1, 0, -1], mul(error, error))), "slope")
    b = F(331, 1000)
    exp_poly = [b**j / factorial(j) for j in range(11)]
    rem = b**11 / factorial(11) / (1 - b / 12)
    positive(sub(phi, scale(add(exp_poly, [rem]), F(976, 1000))), "lower envelope")
    positive(sub(scale(sub(exp_poly, [rem]), F(990, 1000)), phi), "upper envelope")
    require(F(990, 976) ** 8 < F(1121, 1000), "density")
    return 8 * b


def fisher(radius, show=True):
    """Haar tilted by exp(radius*x) on S^3. Positive series with geometric tails."""

    def Z(h):
        return [radius ** (2 * i) / 4**i / factorial(i) / factorial(i + 1) for i in range(h)]

    def bounds(v):
        # Ratios for both Z and Z^2 decrease in i.
        ratio = v[-1] / v[-2]
        require(ratio < 1, "series")
        return sum(v), sum(v) + v[-1] * ratio / (1 - ratio)

    z = Z(16)
    c = [
        F(comb(2 * i + 2, i + 1), 4**i * factorial(i) * factorial(i + 2)) * radius ** (2 * i)
        for i in range(len(z))
    ]
    require(c == mul(z, z)[: len(c)], "second series")
    lo, hi = bounds(z)
    t = sum(x / F(2 * (i + 2)) for i, x in enumerate(z))
    y = sum(x * F(3, 2 * (i + 2) * (i + 3)) for i, x in enumerate(c))
    tlo = t / hi
    tmax = (t + (hi - lo) / 4) / lo
    rho = y / bounds(c)[1]
    if show:
        print(
            "endpoint lambda",
            radius,
            "transverse, radial lower x 1e10",
            10**10 * tlo // 1,
            10**10 * rho // 1,
        )
        print("tilted mean upper x 1e10", ceil(10**10 * radius * tmax))
    return tlo, rho, radius * tmax


def validate():
    t, rho, m = fisher(shape())
    ratio = F(1121, 1000)
    require(t / ratio > F(176, 1000) and rho / ratio > F(112, 1000), "covariance below")
    require(ratio / 4 < F(281, 1000) and m + (ratio - 1) / 2 < F(59, 100), "covariance and mean above")
    print("principal bounds: mean .59, covariance .112 .. .281, all but one >= .176")


if __name__ == "__main__":
    validate()
