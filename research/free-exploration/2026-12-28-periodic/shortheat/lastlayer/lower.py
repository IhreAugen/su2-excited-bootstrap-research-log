"""Rational trial scores and a Temple bound for the *compressed* Ritz value."""

from fractions import Fraction as Q
from math import floor
from trialdata import compute, HERE
import json

TICKS = 10**9
GOALS = {"A0": 4472520401, "A1": 4471404914, "A2": 4470303763, "B0": 6698060876}
COVER = {"A0": 4472633, "A1": 4471504, "A2": 4470395}
GAPLINE = Q(39611, 10000)
PREC = 10**20


def need(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def apply(mat, x):
    return [sum(mat[i, j] * v for j, v in enumerate(x)) for i in range(9)]


def check_upper(label, rows, data, x, upper):
    # Temple bound in span(psi_0,...,psi_7) + span(P_q psi_8).
    N, H, W, _, _, _ = data
    a, b, c = (apply(m, x) for m in (N, H, W))
    norm = dot(x, a)
    value = (dot(x, c) - dot(x, b)) / norm
    need(GAPLINE < value < upper and norm > 0, "location")
    # Check the Gram matrix extended by a bound for the residual.
    c2 = (upper - value) * (value - GAPLINE) * norm
    v = [c[i] - b[i] - value * a[i] for i in range(8)]
    gram = [[N[i, j] for j in range(8)] + [v[i]] for i in range(8)]
    gram.append(v + [c2])
    mat = [[floor(PREC * t) for t in line] for line in gram]
    for q, g, d in rows:
        r = dot(x, d) - (Q(q, 4) + value) * dot(x, g)
        col = g[:8] + [r]
        for i in range(9):
            for j in range(i + 1):
                amt = floor(PREC * col[i] * col[j] / g[-1])
                mat[i][j] -= amt
                if i != j:
                    mat[j][i] -= amt
    # Sum of at most (1+number of layers) entrywise errors per slot.
    # Subtract the row-norm bound before testing Sylvester's criterion.
    for i in range(9):
        mat[i][i] -= 9 * (1 + len(rows))
    last = 1
    for i in range(9):
        k = mat[i][i]
        need(k > 0, "pivot", label, i)
        for r in range(i + 1, 9):
            for t in range(i + 1, 9):
                a, remainder = divmod(k * mat[r][t] - mat[r][i] * mat[i][t], last)
                need(remainder == 0)
                mat[r][t] = a
        last = k
    print(
        label,
        "Ritz floor x1e12",
        floor(value * 10**12),
        "terminal cap x1e6",
        int(upper * 10**6),
        "minor bits",
        last.bit_length(),
    )


def verify(label, book):
    data = compute(label[0], int(label[1]))
    N, H, W, M, D, size = data
    x, v, ell = ([Q(a, 10**10) for a in col] for col in book[label])
    need(len(x) == len(v) == len(ell) == 9 and v[0] == 1)
    rows = []
    need(set(D) == {q for (i, j, q), z in M.items() if i == j == 8 and z})
    for q in sorted(D):
        m = [M.get((8, i, q), Q()) for i in range(9)]
        need(q > 0 and m[-1] > 0)
        rows.append((q, m, D[q]))
    if label in COVER:
        check_upper(label, rows, data, x, Q(COVER[label], 10**6))
    b = Q(GOALS[label], TICKS)
    lam = Q("1.19")
    cost = size * Q(".120682")
    g, u, k = (dot(v, apply(m, v)) for m in (N, H, W))
    a, d, f = (dot(ell, apply(m, ell)) for m in (N, H, W))
    score = k - u - b * g - (f + (d + cost * a) / lam)
    result = floor(score * PREC)
    for q, g, w in rows:
        e = Q(q, 4)
        L = (e + cost) / lam
        r = dot(v, w) - (b + e) * dot(v, g)
        t = dot(ell, w) + L * dot(ell, g)
        result += floor(PREC * (r + t) ** 2 / ((e + b + L) * g[8]))
    need(result > 0, label, result)
    print(
        label,
        "levels",
        len(rows),
        "lower x1e9",
        GOALS[label],
        "positive form x1e20",
        result,
        flush=True,
    )


if __name__ == "__main__":
    book = json.loads((HERE / "trial.json").read_text())
    for name in GOALS:
        verify(name, book)
