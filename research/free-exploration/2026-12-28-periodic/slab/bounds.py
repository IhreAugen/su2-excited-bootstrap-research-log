"""Rational polynomial comparison of the two untruncated boxes."""

from fractions import Fraction as Q
import sys
from sumgrams import BASE, guard, cube
from forms import Poly, mon, r

sys.path[:0] = [str(BASE.parent / "projections"), str(BASE.parent / "thin")]
from certificate import START, targets  # noqa: E402
from graph import FLOOR  # noqa: E402
from thermal import tail  # noqa: E402

ADJUST = {
    4: ["0", ".09", ".4", ".28", "1.25"],
    5: ["0", ".06", ".05", ".19", ".19", ".89"],
    6: ["0", "0", "0", "0", ".1", ".36", ".43"],
}


def trial(d, coeffs):
    # Every correction is of order >= d+1. Match its parity to the column.
    return [mon(i) - Q(c) * mon(d + 1 + (1 - (d - i) % 2)) for i, c in enumerate(coeffs)]


def bilinear(M, x, y):
    return sum(a * b * M[i, j] for i, a in enumerate(x) if any(a) for j, b in enumerate(y) if any(b))


def estimate(data, k, R, pen, params=None):
    p, N, h, w = data
    m = 2 * k + 2
    guard(len(p) > m and pen > 0, "pressure order")
    b = Poly(p[: m + 1]) + pen * mon(m) * (3 - 2 * r * r / (R * R))
    a = trial(k, params or ADJUST[k])
    f = bilinear(h, a, a) - r * bilinear(w, a, a) + b * bilinear(N, a, a)
    a.append(Poly(0))
    y = [Poly(0)] + [a[i] - r * a[i - 1] for i in range(1, k + 2)]
    z = [Poly(0)] + [
        b * a[i] - r * sum(p[j] * a[i + j - 1] for j in range(2, k + 2 - i)) for i in range(1, k + 2)
    ]
    _, t, c = targets(max(R, START))
    g = [b0 - c * a0 / t for a0, b0 in zip(y, z)]
    dual = (bilinear(h, y, y) + 2 * bilinear(N, y, z) - c * bilinear(N, y, y) / t) / t
    dual += bilinear(N, g, g) / (3 * t + c)
    return b, (f - dual).drop(m)


def comparison(data, k, R, pen, eps, params=None):
    b, margin = estimate(data, k, R, pen, params)
    p, N, h, w = cube()
    u = trial(6, ADJUST[6])
    n = bilinear(N, u, u)
    e = bilinear(h, u, u) - r * bilinear(w, u, u)
    return [(b - FLOOR * r * r).drop(2), margin, n, (-e).drop(2), n * (eps - Q(3, 2) * b) - e]


def check_energy(data, k, R, pen, eps, params=None):
    hull = comparison(data, k, R, pen, eps, params)
    bounds = [min(f.bernstein(R)) for f in hull]
    for name, x in zip(("floor", "pivot", "norm", "trial", "deviation"), bounds, strict=True):
        guard(x > 0, (name, float(x)))
    return bounds


def pedestal(data, k, R, params=None):
    # This is a separate Rayleigh lower bound on the magnitude of the ground energy.
    p, N, h, w = data
    u = trial(k, params or [0] * (k + 1))
    e = bilinear(h, u, u) - r * bilinear(w, u, u) + FLOOR * r * r * bilinear(N, u, u)
    f = min((-e).drop(2).bernstein(R))
    guard(f > 0, "trial energy floor")
    return f


def cap(R, T, eps):
    lo, hi = tail(max(R, START), T)
    return Q(3, 2) * T * eps + Q(9, 4) * (lo + hi)
