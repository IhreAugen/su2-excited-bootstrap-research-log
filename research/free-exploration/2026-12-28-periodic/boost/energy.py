"""Two finite trials for a pressure comparison. The parameter cut is 13 or 14."""

from pathlib import Path
from fractions import Fraction as Q
import sys

HERE = Path(__file__).resolve().parent
OVERLAP = HERE.parent / "overlap"
sys.path.insert(0, str(OVERLAP))
from assemble import matrices, power  # noqa: E402
from forms import Poly, mon, r, large  # noqa: E402
from inputs import guard  # noqa: E402

LAM = Q(3, 5)
PRICE = Q(38212, 10**6)
FLOOR = Q(168, 25)
SIX = Q(4, 5)


def shifted(R):
    """A_R=h-R W+b0 >= k h-d from the star comparison."""
    b0 = FLOOR * R**2
    return b0, 1 - R / LAM, 81 * R * PRICE / LAM - b0


def sesqui(M, u, v):
    return sum(x * y * M[i, j] for i, x in enumerate(u) if any(x) for j, y in enumerate(v) if any(y))


def norm_bound(p, logs, cut):
    g = power(logs, cut)
    h, w = matrices(p, g, 7)
    if cut == 13:
        line = g[1, 7] ** 2 / g[1, 1]
        g[7, 7] = line + Q(2, 9) * (h[7, 7] - 3 * line)
    return g, h, w


def estimate(values, R, loss, cut):
    p, logs = values[3]
    g, h, w = norm_bound(p, logs, cut)
    b0, k, d = shifted(R)
    guard(3 * k > d > 0 and b0 < 3 * (1 - k) + d, "support")
    b = Poly(p) + loss * (2 - r * r / (R * R)) * mon(14)
    a = [mon(i) for i in range(7)]
    a[6] *= 1 - SIX * r * r
    n = sesqui(g, a, a)
    energy = sesqui(h, a, a) - r * sesqui(w, a, a)
    pivot = energy + b * n
    y = [Poly(0)]
    z = [Poly(0)]
    for i in range(1, 8):
        ai = a[i] if i <= 6 else Poly(0)
        y.append(ai - r * a[i - 1])
        z.append(b * ai - r * sum(p[j] * a[i + j - 1] for j in range(2, 8 - i)))
    # Complete the square around h*y+z=(k h-d)*y/k+t.
    t = [zi + d * yi / k for yi, zi in zip(y, z)]
    base = sesqui(h, y, y) / k + (2 * sesqui(g, y, z) + d * sesqui(g, y, y) / k) / k
    first = sum(x * g[i, 1] for i, x in enumerate(t))
    low = first * first / g[1, 1]
    high = sesqui(g, t, t) - low
    dual = base + low / (3 * k - d) + high / (Q(9, 2) * k - d)
    return b, (pivot - dual).drop(14)


def verify(values, R, loss, a7, eps, cut=13):
    guard(cut in (13, 14) and 0 < R < LAM and loss > 0 and eps > 0, "energy range")
    b, test = estimate(values, R, loss, cut)
    N, U = large(values, a7, cut)
    hull = [(b - FLOOR * r * r).drop(2), test, N, (-U).drop(2), N * (eps - b) - Q(81, 192) * U]
    worst = [min(g.bernstein(R)) for g in hull]
    for i, (key, w) in enumerate(zip(("floor", "dual", "norm", "trial", "comparison"), worst)):
        guard(w > 0, (key, float(w)))
    return worst
