"""Principal coefficient in the one-extra-pair correction to the winding belt."""

from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import sys
import argparse

from symbols import Laplace
from chambers import guard

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "bulk"))
import front  # noqa: E402


def triple(v, w):
    # <Kv, g Kv> with g = K1; input v already has its next K applied.
    out = Q()
    for p, (a, b) in v.items():
        for q, (c, d) in v.items():
            if q < p:
                continue
            for t, (e, f) in w.items():
                r = Q(1, 3 + p + q + t)
                terms = (
                    a * c * e,
                    (a * d + b * c) * e + a * c * f,
                    b * d * e + (a * d + b * c) * f,
                    b * d * f,
                )
                out += (1 if p == q else 2) * sum(
                    z * factorial(i) * r ** (i + 1) for i, z in enumerate(terms)
                )
    return out / 4


def curvature(v):
    """<v,Rv> where K_omega=K_0-omega^2 R+O(omega^4).
    The two Gram factors use linear and cubic truncated powers."""

    def moment(j, p, a, b):
        r = 3 + p
        c = Q(factorial(j), 4 * r ** (j + 1))
        return c * (a + (j + 1) * b / r), c * b

    ans = Q()
    for p, w in v.items():
        a, b = moment(1, p, *w)
        for q, u in v.items():
            c, d = moment(3, q, *u)
            for k, f in ((Q(3, 2), Q(9, 16)), (-Q(1, 2), Q(3, 16))):
                z = 6 + p + q - k
                ans += f * (a * c / z + (a * d + b * c) / z**2 + 2 * b * d / z**3)
    return ans / 12


def ceil_root(x):
    unit = 10**28
    return Q(1 + isqrt(x.numerator * unit**2 // x.denominator), unit)


def interval(label, a, b, n=12):
    scale = 10**n
    print(label, "times", scale, "in", a * scale // 1, -((-b * scale) // 1), flush=True)
    guard(a <= b, label)


def ratio(z, w, x, y):
    t = (z / x, w / x, z / y, w / y)
    return min(t), max(t)


def calculate(depth):
    v = {Q(): (Q(1), Q())}
    g = front.step(v)
    for _ in range(depth):
        v = front.step(v)
    mu = list(front.moments(2 * depth + 2))
    u, t, z = mu[2 * depth :]
    x, h = front.enclosure(mu, depth)
    y = Q(1, 126) - x
    var = z / u - x * x
    eps = ceil_root(var) / (x - y)
    norm2 = u / 4
    print("depth", depth, "trial modes", len(v), flush=True)
    interval("eigenvalue", x, h, 20)
    interval("sin angle", 0, eps, 19)
    rho = curvature(v) / norm2
    guard(Q(40, 9 * 126**2 * 144) < Q(1, 600) ** 2, "Gram norm")
    interval("curvature ratio", *ratio(rho - 4 * eps / 600, rho + 4 * eps / 600, x, h))
    D = Laplace("self")
    C = Laplace("side")
    nextv = front.step(v)
    forms = {
        "same": (D.form(v) / norm2, D.norm, 2),
        "adjacent": (6 * triple(nextv, g) / norm2, 6 * Q(1, 126) * Q(1, 84) * Q(2, 3) ** 3, 2),
        "transverse": (C.form(v) / norm2, C.norm, 1),
    }
    lower = upper = 0
    for name, (value, norm, power) in forms.items():
        error = 4 * eps * norm
        low, high = ratio(value - error, value + error, x**power, h**power)
        interval(name, low, high)
        lower += low
        upper += high
    interval("total", lower, upper)
    return lower, upper


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", nargs="?", type=int, default=12)
    calculate(parser.parse_args().depth)
