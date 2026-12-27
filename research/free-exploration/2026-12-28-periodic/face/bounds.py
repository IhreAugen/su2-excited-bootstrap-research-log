"""Rayleigh quotient of the three-dimensional trial, including all layer sectors."""

from fractions import Fraction as F
from math import isqrt, ceil
from local import guard, out, weight, area, pairs, patch, square, residual, trial
from masks import cycles


def root(v):
    guard(v >= 0, v)
    n = 10**28
    return F(1 + isqrt((n * n * v) // 1), n)


def label_table(w, hist):
    """Use edge parity, total order capped at eight, and three moments of the electric energy."""
    scale = 10**40
    one = [[], []]
    for n, u in enumerate(w):
        # d^(3/2) (u/d)^2 = u^2/sqrt(d). Positive rounding for each edge weight.
        b = ceil(scale * u * u * root(F(1, n + 1)))
        one[n % 2].append((n, n * (n + 2), b))

    def append(row, parity):
        ans = [[0] * 3 for _ in row]
        for i, (q, m, v) in enumerate(row):
            if not q:
                continue
            for n, e, b in one[parity]:
                z = ans[min(8, i + n)]
                z[0] += q * b
                z[1] += (m + e * q) * b
                z[2] += (v + e * (2 * m + e * q)) * b
        return ans

    initial = [[1, 0, 0]] + [[0, 0, 0] for _ in range(8)]
    both = [0] * 3
    for j, c in hist.items():
        row = initial
        for i in range(32):
            row = append(row, i < j)
        for k, u in enumerate(row[-1]):
            both[k] += c * u
    return tuple(F(x, scale**32) for x in both)


def estimate(show):
    w = weight()
    t = w[1] / 2
    guard(t < F(1, 6), "contraction")
    for i, g in enumerate(w):
        u = g / (i + 1)
        guard(0 <= u <= t**i and (i + 2) * i * u <= 3 * i * t**i, ("Fourier bound", i))
    s, z = cycles(4)
    guard((s[4], s[6], z[4], z[6]) == (24, 128, 16, 32), "small cycles")

    # Perron component and the leading two shells of w_layer in L^2(Haar).
    A = 16
    norm = area(square(w), A) / area(w, A) ** 2
    u4 = z[4] * patch(w, A, 1) ** 2
    u6 = z[6] * patch(w, A, 2) ** 2
    u8 = norm - 1 - u4 - u6
    guard(u8 > 0, "remaining weight")
    a4 = u4 * t**4
    a6 = u6 * t**6
    a8 = u8 * t**8
    a = a4 + a6
    a_hi = a + a8
    d = 12 * a4 + 18 * a6
    d_hi = d + 24 * a8

    # Hilbert-Schmidt norms: use the exact minimal-order diagonal <=4.
    h80, _, h82 = label_table(w, s)
    h6 = 4 * s[6] * t**12
    h4 = 4 * s[4] * t**8
    h = root(norm * (h80 + h6 + h4))
    k = root(norm * (h82 + 18**2 * h6 + 12**2 * h4))
    g = root(norm * (h80 + h6))
    j = root(norm * (h82 + 18**2 * h6))

    # Vector norms for the cross terms. Winding lines have zero one-point function.
    diag, off = pairs(w, A)
    b4 = a4 * t**4 * (diag + (A - 1) * off)
    x4 = root(b4)
    y = root(g * (a6 + a8))
    z0 = root(j * (18 * a6 + 24 * a8))
    x = x4 + y
    dx = 12 * x4 + z0
    cross = 12 * x4 * y + z0 * x

    lower_Z = (1 + a) ** 4
    upper_Z = 1 + 4 * a_hi + 4 * x * x + 2 * a_hi**2 + 4 * h * x * x + h**4
    lower_D = d * (1 + a) + 2 * (12 * b4 - cross) - 2 * dx * h * x
    upper_D = d_hi * (1 + a_hi) + 2 * (12 * b4 + cross) + 2 * dx * h * x + k * x * x + k * h**3
    guard(0 < lower_D < upper_D and lower_Z <= upper_Z, "ordering")

    # Factor 2/3 for the orientation and 1/4 for the local heat derivative.
    p, error = residual(trial())
    gain = (lower_D / (8 * A * upper_Z), upper_D / (8 * A * lower_Z))
    lo = p - error + gain[0]
    hi = p + error + gain[1]
    if show:
        for tag, v in (
            ("weight norm squared", norm),
            ("shell 4 mass", u4),
            ("shell 6 mass", u6),
            ("remaining mass", u8),
            ("HS tail moment 0", h80),
            ("HS tail moment 2", h82),
            ("HS R", h),
            ("HS D", k),
            ("HS R without 4", g),
            ("HS D without 4", j),
            ("norm R4 times 1 squared", b4),
            ("mixed term error", cross),
        ):
            out(tag, v)
        for tag, (bot, top) in (
            ("layer partition", (lower_Z, upper_Z)),
            ("differentiated trace", (lower_D, upper_D)),
            ("gain", gain),
            ("trial pressure", (lo, hi)),
        ):
            print(tag, "x 1e14 in", bot * 10**14 // 1, ceil(top * 10**14))
        out("direct monotonic lower", p - error + F(12, 8 * A) * a / (1 + a))
    return lo, hi


if __name__ == "__main__":
    estimate(True)
