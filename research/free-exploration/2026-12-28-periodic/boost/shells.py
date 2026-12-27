"""Endpoint gap by graph subspaces on the line and plaquette shells."""

from energy import Q, shifted, guard
from bridge import exp_upper

# Keys are four times electric energy. For V the key is a floor.
LINE = {15: Q(3, 4), 21: Q(69, 4), 23: Q(9, 4)}
LINE2 = {15: Q(3), 21: Q(30), 27: Q(567, 2), 33: Q(1974, 4) + Q(81, 16)}
FACE = {18: Q(3, 2), 24: Q(34), 26: Q(9, 2), 32: Q(1, 4)}
FACE2 = {18: Q(15), 24: Q(198), 30: Q(828), 36: 3 * Q(1914, 4) + 45 + Q(1, 16)}


def graph(R, mu, alpha, line):
    b, k, d = shifted(R)
    u, v, e0 = (LINE, LINE2, 9) if line else (FACE, FACE2, 12)

    def E(j):
        return Q(j, 4) + b - mu

    def D(j):
        return Q(j, 4) * k - d - mu

    guard(0 < mu < Q(9, 4) - b and alpha >= 0 and D(min(u)) > 0 and 0 < k < 1 and d > 0, "graph range")
    value = E(e0)
    for j, w in u.items():
        loss = 2 * alpha * R - alpha * alpha * E(j) + (R - alpha * E(j)) ** 2 / D(j)
        guard(loss >= 0, "norm orientation")
        value -= loss * w
    value -= alpha**2 * R**2 * sum(w / D(j) for j, w in v.items())
    if line:
        value -= 3 * R * alpha**2 + 6 * R * alpha * max(abs(R - alpha * E(j)) / D(j) for j in (15, 23))
    return value


def verify(R, mu, alpha, delta):
    _, k, d = shifted(R)
    nu = Q(15, 4) * k - d
    quantities = graph(R, mu, alpha, True), graph(R, mu, delta, False), nu - mu
    guard(min(quantities) > 0, ("excitation", list(map(float, quantities))))
    return quantities


def trace(R, mu, T, eps):
    """Keep levels through s=5, then count cyclically nonbacktracking walks."""
    _, k, d = shifted(R)
    nu = Q(15, 4) * k - d
    guard(T > 0 and mu > 0 and nu >= mu, "thermal")
    x = exp_upper(Q(3, 4) * T * k)
    guard(5 * x < 1, "high heat")
    H = 324 + 506250 * x / (1 - 5 * x)
    z = 27 + 81 * x + x * x * H
    guard(x**3 * z < 1, "multiwalk")
    tail = H + x * z * z / (1 - x**3 * z)
    low = 108 * exp_upper(mu * T)
    high = exp_upper(nu * T) * tail
    return low, high, Q(256, 81) * (T * eps + low + high)
