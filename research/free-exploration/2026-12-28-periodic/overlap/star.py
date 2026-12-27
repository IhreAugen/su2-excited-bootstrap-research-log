"""Audit both six-rotor comparisons required at L=3, including the exact rational Schur tail."""

from pathlib import Path
from fractions import Fraction as Q
import sys

BASE = Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "pressure"
sys.path.insert(0, str(BASE))
from gram import build, bases, check  # noqa: E402
from audit import independent, E, exact_ldl  # noqa: E402
from quadratic_audit import independent_residual  # noqa: E402
from verify import complement  # noqa: E402


def test():
    orbit, entries = independent()
    check(orbit == [tuple(E[i] for i in b) for b in bases(4)], "orbits")
    G, K, V, S = build(4)
    for (i, j), c in entries.items():
        check(c == tuple(m[i][j] for m in (G, K, V, S)), ("entry", i, j))
    R = independent_residual(G, V, S)
    check(R == complement(G, V, S), "high-degree Gram residual")
    print("lower triangular entries", len(entries) * 4, "full Schur complement", len(R) ** 2)
    for lam, q in [(Q(1, 2), Q(".02538")), (Q(3, 4), Q(".06376"))]:
        tail = Q(19, 2) + 6 * q - 6 * lam
        check(tail > 0, "tail")
        print("lambda", lam, "q", q, "tail", tail)
        exact_ldl(
            [
                [k / 4 + 6 * q * g - lam * v / 2 - lam**2 * u / (4 * tail) for g, k, v, u in zip(*row)]
                for row in zip(G, K, V, R)
            ]
        )


if __name__ == "__main__":
    test()
