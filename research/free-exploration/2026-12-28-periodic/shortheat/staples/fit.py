"""Explore an operator-valued Schur bound on high levels of A."""

import cvxpy as cp
import numpy as np
import sys
import json
from pathlib import Path


def col(x):
    return cp.reshape(x, (x.size, 1), order="C")


def corner(K, a, t):
    return cp.bmat([[K, col(a)], [col(a).T, cp.reshape(t, (1, 1), order="C")]])


def sym(n):
    return cp.Variable((n, n), symmetric=True)


def fixed(Q=46, use_cap=True, k0=2, lam=1.19, b=0.120682, way="equal"):
    n = 6

    qc = Q + np.arange(n) * 2
    e = qc / 4

    def N(q):
        return (q / 4 + 54 * b) / lam

    NB = N(qc)
    eye = np.eye(n)
    J = np.ones((n, n))
    C = np.array([1 / 6, 1 / 6, 1 / 6, 2 / 9, 2 / 7, 2 / 7])

    A = cp.Variable((n, n))
    z = cp.Variable(n)
    H = sym(n)
    S = cp.Variable()
    L = [H >> 0]
    B = 0
    charge = 0
    Us = []
    Vs = []
    for i in range(max(n - 5, 1)):
        m = min(n, 6)
        P = eye[:, i : i + m]
        U, V = sym(m), cp.Constant(np.zeros((m, m)))
        Us.append(U)
        Vs.append(V)
        B += P @ (U - V) @ P.T
        charge += P @ cp.multiply(qc[i : i + m] * C[:m], cp.diag(U + V))
        L.append(U >> 0)
    L.append(B + A + A.T == k0 * J)
    if use_cap:
        G = sym(n)
        L.append(G >> 0)
        Y = cp.Constant(np.zeros((n, n)))
        # Only the upper bound is needed.
        T = 97 + 2.4 * e
        charge += cp.multiply(T, cp.diag(G)) / 100
    mt = np.array([(k + colno) / 2 for k in e for colno in e]).reshape(n, n)
    cost = cp.diag(H) + z + cp.multiply(1 / NB, charge)
    gain = 1.25 + (k0 - 1) * C * qc / NB - cost
    L.append(gain >= S)
    qs = list(range(Q % 2, 92, 2))

    for k in qs:
        K = H
        if use_cap:
            K = (
                K
                + N(k) / 100 * cp.multiply(k / 4 - mt, G - Y)
                + N(k) * (2 / 27) / 100 * G
            )
        if k < Q:
            L.append(K >> 0)
        elif k >= Q + 2 * n:
            L.append(K - J >> 0)
        else:
            i = (k - Q) // 2
            L.append(corner(K, A[i, :], z[i]) >> 0)
    if way == "equal":
        obj = S
    else:
        weights = np.array([10, 7, 6, 2, 1, 0.2])
        L.append(S >= 0.006)
        obj = weights @ gain
    pr = cp.Problem(cp.Maximize(obj), L)
    pr.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    print(
        Q,
        use_cap,
        k0,
        way,
        pr.status,
        "improve",
        gain.value.round(6),
        "base",
        (1.25 - C * qc / NB - gain.value).round(5),
        flush=True,
    )
    return dict(A=A.value, H=H.value, G=G.value, z=z.value)


def rounded(a):
    s = 10**10
    w = {k: np.rint(s * t).astype(np.int64) for k, t in a.items()}
    diag = np.eye(6, dtype=np.int64)
    w["H"] += 1000000 * diag
    w["G"] += 30000 * diag
    w["z"] += 1000000
    w["A"] -= 100000 * diag
    return {k: v.tolist() for k, v in w.items()}


if __name__ == "__main__":
    group = {str(q): rounded(fixed(q, True, 2, way="weight")) for q in (45, 46)}
    with Path(sys.argv[1]).open("x") as f:
        json.dump(group, f, indent=2)
        f.write("\n")
