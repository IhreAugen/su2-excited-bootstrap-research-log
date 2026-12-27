"""Exact polynomials for finite trial states, their residuals and the two-box comparison.
All indices >= 1 refer to the Haar-orthogonal, neutral, physical subspace.
"""

from fractions import Fraction as Q
from math import comb
from assemble import matrices, power
from inputs import guard


class Poly(tuple):
    """Increasing powers of the physical coupling r. Negative powers never used."""

    def __new__(cls, data):
        a = [Q(x) for x in data] if isinstance(data, (tuple, list)) else [Q(data)]
        while len(a) > 1 and not a[-1]:
            a.pop()
        return tuple.__new__(cls, a or [Q()])

    def __add__(self, other):
        y = Poly(other)
        z = [Q(0)] * max(len(self), len(y))
        for p in (self, y):
            for i, c in enumerate(p):
                z[i] += c
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly([-x for x in self])

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = Poly(other)
        z = [Q(0)] * (len(self) + len(y) - 1)
        for i, x in enumerate(self):
            if x:
                for j, v in enumerate(y):
                    if v:
                        z[i + j] += x * v
        return Poly(z)

    __rmul__ = __mul__

    def __truediv__(self, c):
        return self * (1 / Q(c))

    def __call__(self, c):
        ans = Q(0)
        for y in reversed(self):
            ans = ans * c + y
        return ans

    def drop(self, order):
        guard(not any(self[:order]), ("vanishing", order, self[:order]))
        return Poly(self[order:])

    def derivative(self):
        return Poly([i * c for i, c in enumerate(self) if i])

    def bernstein(self, right):
        """Range hull over the entire interval [0,right]."""
        n = len(self) - 1
        t = [v * Q(right) ** i / comb(n, i) for i, v in enumerate(self)]
        return [sum(t[j] * comb(k, j) for j in range(k + 1)) for k in range(n + 1)]


def mon(n):
    return Poly([0] * n + [1])


r = mon(1)


def pencil(N, h, w, k, coefficients=None):
    """Return the total norm and unshifted energy of sum a_i r^i psi_i."""
    a = coefficients if coefficients is not None else [Q(1)] * (k + 1)
    t = [Q()] * (2 * k + 1)
    u = [Q()] * (2 * k + 2)
    for i in range(k + 1):
        for j in range(k + 1):
            c = a[i] * a[j]
            t[i + j] += c * N[i, j]
            u[i + j] += c * h[i, j]
            u[i + j + 1] -= c * w[i, j]
    return Poly(t), Poly(u)


def large(values, coefficient, cut=13):
    """Upper-bound the norm on L=4 and return the exact unshifted energy."""
    p, logs = values[4]
    N = power(logs, cut)
    h, w = matrices(p, N, 7)
    guard(not any(p[1::2]) and not any(x for (i, j), x in N.items() if (i + j) % 2), "odd order")
    if cut < 14:
        first = N[1, 7] ** 2 / N[1, 1]
        N[7, 7] = first + (h[7, 7] - 3 * first) * Q(2, 9)
    w[7, 7] = Q(0)
    return pencil(N, h, w, 7, [Q(1)] * 7 + [coefficient])


def upper(values, loss, kinetic, shift, cut=13):
    """L=3. Test the constant Schur complement, using a sixth-order vector."""
    p, logs = values[3]
    N = power(logs, cut)
    h, w = matrices(p, N, 7)
    norm, energy = pencil(N, h, w, 6)
    high = Poly(p) + mon(14) * loss
    pivot = energy + high * norm
    # Q(G+high)Phi=-r^7 h psi_7 + sum c_i psi_i.
    c = {i: mon(i) * (high - Poly(p[: 8 - i])) for i in range(1, 7)}
    a = mon(14) * h[7, 7]
    b = sum(c[i] * N[7, i] for i in c)
    d = sum(c[i] * c[j] * N[i, j] for i in c for j in c)
    residual = a - 2 * mon(7) * b + d / 3
    compare = kinetic + (high - shift) / 3
    return high, (compare * pivot - residual).drop(14), compare
