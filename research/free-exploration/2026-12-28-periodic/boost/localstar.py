"""Check the slope used in the improved two-box proofs, with two exact energy matrices."""

from fractions import Fraction as F
import sys
from pathlib import Path

STAR = Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "pressure"
sys.path.insert(0, str(STAR))
from audit import independent, exact_ldl, E  # noqa: E402
from gram import build, bases, check  # noqa: E402
from verify import complement, positive  # noqa: E402
from quadratic_audit import independent_residual  # noqa: E402


def test(parameters):
    orbits, entries = independent()
    check(orbits == [tuple(E[i] for i in b) for b in bases(4)], "orbit equality")
    G, K, V, S = build(4)
    for (i, j), row in entries.items():
        check(row == tuple(m[i][j] for m in (G, K, V, S)), "star entries")
    U = independent_residual(G, V, S)
    check(U == complement(G, V, S), "Gram residual")
    print("star size", len(G), "matched entries", len(entries) * 4, "residual", len(G) ** 2)
    for lam, b in parameters:
        tail = F(19, 2) + 6 * b - 6 * lam
        check(tail > 0, "positive remainder")
        A = [
            [h / 4 + 6 * b * g - lam * v / 2 - lam * lam * u / (4 * tail) for g, h, v, u in zip(*row)]
            for row in zip(G, K, V, U)
        ]
        print(
            "lambda",
            lam,
            "unit cap",
            b,
            "tail",
            tail,
            "rounded min pivot floor x 1e15",
            positive(A) * 10**15 // 1,
            flush=True,
        )
        exact_ldl(A)


if __name__ == "__main__":
    test([(F(3, 5), F(".038212"))])
