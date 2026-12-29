"""Floating point proposal only. Freeze rational vectors before the sign tests."""

from pathlib import Path
import sys
import json
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from forms8 import spec, diagonal, inputs, terminal


def arrays(values):
    (p, N, h, w) = values
    k = len(p) // 2

    def table(data):
        return np.array([[float(data[i, j]) for j in range(k)] for i in range(k)])

    return np.array(p, float), table(N), table(h), table(w)


def ritz(R, box):
    p, n, h, w = arrays(box)
    e, c = eigh(R * w - h, n)
    return e[-1], c[:, -1] / c[0, -1]


def short(path, degree, sign):
    R, _, beta, *_ = spec(path)
    R, beta = float(R), float(beta)
    alpha = beta / (1 + beta)
    n = degree
    A, layer, B = inputs(n, sign)
    p, N, h, w = arrays(A)
    labels = sorted({q for i, j, q in layer if q})
    energy = np.array(labels) / 4
    support, D, L = np.array([diagonal(path, q) for q in labels], float).T
    M = np.zeros((len(labels), n, n))
    index = {q: j for j, q in enumerate(labels)}
    for (i, j, q), v in layer.items():
        if q:
            M[index[q], i - 1, j - 1] = float(v)
    # Optimize the quadratic sufficient condition at fixed b. First coordinate is one.
    I = np.eye(n + 1)
    k = np.arange(n + 1)
    action = np.triu(p[1 + k[None, :] - k[:, None]], 1)

    if json.loads(path.read_bytes()).get("last_layer", False):
        data = terminal(n, sign)
        ids = np.array([index[j] for j in data], int)
        Wq = np.array(list(data.values()), float)
        weights = 1 / (beta * support[ids] * D[ids] * L[ids] * M[ids, -1, -1])
        last = M[ids, -1, :]
    else:
        ids = None

    def best(b):
        F = h + b * N - R * w
        E = np.zeros((2 * n, 2 * n))
        E[:n, :n] = F[:-1, :-1]
        E[n:, n:] = alpha * F[1:, 1:] - np.einsum("k,kij->ij", alpha * support + beta * D, M)
        Z = energy[:, None, None] * (I - R * np.eye(n + 1, k=-1)) + b * I - R * action
        Y = np.concatenate((Z[:, 1:, :-1], (beta * D)[:, None, None] * np.eye(n)), axis=2)
        E -= np.einsum("kij,kil->jl", Y, (M @ Y) / L[:, None, None])
        if ids is not None:
            J = (energy[ids] + b - support[ids])[:, None] * last - R * Wq[:, 1:]
            Zp = np.einsum("ki,kij->kj", last, Z[ids, 1:, :-1])
            c = (beta * D[ids])[:, None]
            num = np.column_stack(
                (-c * Zp, (alpha * L[ids])[:, None] * J - c * support[ids, None] * last)
            )
            E += num.T @ (weights[:, None] * num)
        v = np.r_[1.0, np.linalg.solve(E[1:, 1:], -E[1:, 0])]
        return E[0] @ v, v

    ref = ritz(R, A)[0]
    z = brentq(lambda b: best(b)[0], ref - 1.0e-8, ref + 0.05)
    return z, np.polynomial.polynomial.polyval(R, p), best(z)[1], ritz(R, B)


def design(path, n, margin):
    var, aux, prices, delta = [], [], [], []

    def encode(row):
        return [round(float(c) * 1.0e8) for c in row]

    for j in range(3):
        value, ref, c, (b, d) = short(path, n, j)
        price = int(np.ceil(1.0e9 * (value - ref))) + margin
        bound = int(np.ceil(1.0e9 * (1.5 * (ref + price * 1.0e-9) - b))) + margin
        var.append(encode(c[:n]))
        aux.append(encode(c[n:]))
        prices.append(price)
        delta.append(bound)
        print("candidate", j, price, bound, flush=True)
    return dict(degree=n, offset_1e9=prices, delta_1e9=delta, vB=encode(d), vA=var, uA=aux)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    proposal = design(path, int(sys.argv[2]), int(sys.argv[3]))
    with Path(sys.argv[4]).open("x") as f:
        print(json.dumps(proposal, indent=2), file=f)
