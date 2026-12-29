"""Recover finite Hamiltonian and electric-layer forms from connected tables."""

from collections import defaultdict
from functools import cache
import sys

from fractions import Fraction as Q
from pathlib import Path

D = Path(__file__).resolve().parents[1]


def need(ok, *message):
    if not ok:
        raise ArithmeticError(message)


sys.path.insert(0, str(D / "twist"))
from pressure import signed, exp_power, rank, matrices  # noqa: E402


@cache
def connected(source, n, sign):
    need(n in (7, 8), "order")
    layers = defaultdict(Q)
    direct = {}
    changes = set()
    for degree in (15, 16, 17) if n == 8 else (15,):
        raw = D / "eighth" / ("seventeen" if degree == 17 else "sixteen")
        for line in (raw / f"{source}{degree}.txt").read_text().splitlines():
            i, j, q, x = line.split()
            i, j, q = map(int, [i, j, q])
            need(
                0 < i <= j
                and 1 <= j <= (8 if degree < 17 else 9)
                and i + j <= degree
                and Q(x)
                and (degree == 15 or i + j == degree)
                and (i, j, q) not in layers,
                "range",
            )
            layers[i, j, q] = Q(x)
        for line in (raw / f"{source}{degree}.energy").read_text().splitlines():
            k, x = line.split()
            need(
                (2 <= int(k) <= 15 if degree == 15 else int(k) == degree) and int(k) not in direct,
                "order",
            )
            direct[int(k)] = Q(x)
        if sign:
            changed = D / "eighth/sixteen"
            for line in (changed / f"changes{degree}.txt").read_text().splitlines():
                k, i, j, q, x = line.split()
                key = k, int(i), int(j), int(q)
                need(k in {"1", "2"} and key not in changes and Q(x), "winding")
                need(
                    (int(i) + int(j) <= degree if degree == 15 else int(i) + int(j) == degree),
                    "signed order",
                )
                changes.add(key)
                m = sign if k == "1" else 2 * (sign % 2)
                layers[int(i), int(j), int(q)] -= m * Q(x)
    return layers, direct


def table(source, n, sign):
    layers, direct = connected(source, n, sign)
    log = {}
    sums = defaultdict(Q)
    for (i, j, q), x in layers.items():
        need(
            1 <= i <= j <= n + 1
            and 12 <= q <= 4 * i * (i + 2)
            and not q % 2
            and (j <= n or i == n or n == 7),
            "joint",
            i,
            j,
            q,
        )
        sums[i, j] += Q(q, 4) * x
        if x and j <= n:
            log[i, j, q] = log[j, i, q] = x
    p = [Q()] * 2 + [sums[k // 2, k - k // 2] for k in range(2, 2 * n + 2)]
    need(
        all(sums[i, j] == p[i + j] for j in range(1, n + 1) for i in range(1, j + 1)), "derivatives"
    )
    if not sign:
        need(
            all(direct.get(i, 0) == x for i, x in enumerate(p)) and max(direct) == 2 * n + 1,
            "pressures",
        )
    M = exp_power(log, n)
    N = {(i, j): Q() for i in range(n + 1) for j in range(n + 1)}
    E = defaultdict(Q)
    for (i, j, q), v in M.items():
        N[i, j] += v
        E[i, j] += Q(q, 4) * v
    h, w = matrices(p, N, n)
    need(all(E[k] == v for k, v in h.items()) and rank(N, range(n + 1)) == n + 1, "electric")
    need(
        all(
            M.get((j, i, q)) == v
            and (q == 0 or 12 <= q <= 4 * min(i, j) * (min(i, j) + 2) and q % 2 == 0)
            for (i, j, q), v in M.items()
        ),
        "support",
    )
    return (p, N, h, w), M


@cache
def combined(source, sign=0, n=8):
    need((source == "A" and sign in range(3)) or (source == "B" and sign == 0), "box")
    new, M = table(source, n, sign)
    old, layers, B = signed(sign)
    if source == "A":
        need({k: v for k, v in M.items() if max(k[:2]) <= 7} == layers, "old A")
    else:
        old = B
    need(
        old[0][:16] == new[0][:16]
        and all(
            x[i, j] == y[i, j]
            for x, y in zip(new[1:], old[1:], strict=True)
            for i in range(8)
            for j in range(8)
        ),
        "old matrix",
    )
    return new, M


def inputs(n, sign):
    if n == 7:
        return signed(sign)
    need(n == 8, "degree")
    return *combined("A", sign), combined("B")[0]


@cache
def terminal(n, sign):
    """Layer by layer, return <P_q psi_n, W psi_j> for j=0,...,n.

    Use the left Euler derivative of exp(C) to obtain M[n,n+1].
    Terms C[i,n+1], i<n, multiply M[n-i,0]=0.
    """
    (p, _, _, W), M, _ = inputs(n, sign)
    C, _ = connected("A", n, sign)
    grouped = defaultdict(list)
    for (a, b, q), x in M.items():
        grouped[a, b].append((q, x))
    last = defaultdict(Q)
    for (a, b, q), x in C.items():
        for i, j in {(a, b), (b, a)}:
            if i <= n and j <= n + 1:
                for u, y in grouped[n - i, n + 1 - j]:
                    last[q + u] += i * x * y / n
    out = {}
    labels = {q for i, j, q in M if i == n} | set(last)
    for q in sorted(labels):
        m = [M.get((n, j, q), Q()) for j in range(n + 1)] + [last[q]]
        row = [
            Q(q, 4) * m[j + 1] + sum(p[l] * m[j + 1 - l] for l in range(2, j + 2))
            for j in range(n + 1)
        ]
        if m[n]:
            need(q > 0 and m[n] > 0, "terminal layer")
            out[q] = row
        else:
            need(not any(m + row), "zero layer")
    need(all(sum(row[j] for row in out.values()) == W[n, j] for j in range(n + 1)), "magnetic sum")
    return out
