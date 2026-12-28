"""Select rational rank-two trial vectors at supplied floor parameters. Only for discovery."""

from fractions import Fraction as Q
from functools import cache
from math import ceil, floor
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

from pressure import data, IDS, projected, ORDER, test, need


@cache
def floating():
    p, N, H, W, C = data()

    def matrix(m):
        return np.array([[float(m[i, j]) for j in IDS] for i in IDS])

    z = {}
    for (i, j, q), v in projected(p, C).items():
        if q not in z:
            z[q] = np.zeros((8, 8))
        z[q][i, j] = float(v)
    return np.array(list(map(float, p))), matrix(N), matrix(H), matrix(W), z


def fit(key, b):
    lam, a, g = map(float, key)
    p, N, H, W, D = floating()
    loss = np.zeros((6, 6))
    applied = np.eye(8, 7) - lam * np.eye(8, 7, k=-1)
    constant = 24 * b * np.eye(8, 7)
    for i in range(1, 7):
        for j in range(i + 1, 7):
            constant[i, j] -= lam * p[j + 1 - i]
    for q, C in D.items():
        h = q / 4
        S = 24 * (b - a) + g * max(0, h - 11)
        F = (h * applied + constant)[:, 1:]
        loss += F.T @ C @ F / S
    H0 = H - lam * W + 24 * b * N
    reduced = H0[1:7, 1:7] - np.outer(H0[0, 1:7], H0[0, 1:7]) / (24 * b) - loss
    u = np.r_[1.0, -la.solve(reduced[1:, 1:], reduced[1:, 0])]
    return u @ reduced @ u, u


def trial(key):
    lam, a, _ = map(float, key)
    p, N, H, W, D = floating()
    e, V = la.eigh(H - lam * W, N)
    v = V[:, 0] / V[0, 0]
    root = brentq(lambda z: fit(key, z)[0], max(a + 1e-9, -e[0] / 24), max(0.21, a + 0.035))
    b = Q(ceil(root * 10**7 + 2), 10**7)
    low = Q(floor(-e[0] / 24 * 10**7 - 1), 10**7)

    def rational(x):
        return [Q(round(float(y) * 10**7), 10**7) for y in x]

    u = [Q(0)] + rational(fit(key, float(b))[1]) + [Q(0)]
    v = rational(v)
    need(len(u) == len(v) == ORDER + 1, "size")
    test(key, low, b, u, v)
    return low, b, u, v


def output(keys):
    print("lambda,floor,gain,lower,upper,u1,u2,u3,u4,u5,u6,v1,v2,v3,v4,v5,v6,v7")
    for key in keys:
        lo, hi, u, v = trial(key)
        print(*key, lo, hi, *u[1:7], *v[1:], sep=",", flush=True)


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        keys = [tuple(map(Q, line.split()[:3])) for line in open(sys.argv[1])]
    else:
        from support22 import parameters

        keys = list(parameters())
    output(keys)
