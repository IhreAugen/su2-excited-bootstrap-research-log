"""Spherical Gram certificate for the diagonal part not treated face by face."""

from pathlib import Path
from fractions import Fraction as Q
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "overlap"))
from star import independent, E, bases, check, build, independent_residual, complement, exact_ldl  # noqa: E402

LAMBDA = Q(9, 10)
COST = Q(9743, 100000)


def verify():
    orbits, entries = independent()
    check(orbits == [tuple(E[i] for i in b) for b in bases(4)], "orbits")
    G, K, V, S = build(4)
    for (i, j), c in entries.items():
        check(c == tuple(m[i][j] for m in (G, K, V, S)), ("pairing", i, j))
    R = independent_residual(G, V, S)
    check(R == complement(G, V, S), "residual Gram matrix")
    tail = Q(19, 2) + 6 * COST - 6 * LAMBDA
    check(tail > 0, "high modes")
    print("lambda", LAMBDA, "q", COST, "high", tail, "pairings", 4 * len(entries), flush=True)
    exact_ldl(
        [
            [
                k / 4 + 6 * COST * g - LAMBDA * v / 2 - LAMBDA**2 * z / (4 * tail)
                for g, k, v, z in zip(*row, strict=True)
            ]
            for row in zip(G, K, V, R, strict=True)
        ]
    )


if __name__ == "__main__":
    verify()
