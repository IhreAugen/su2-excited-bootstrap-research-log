"""Six-rotor bound. Run with -BOS, no numerical libraries."""

from pathlib import Path
import sys
from fractions import Fraction as Q

sys.path.insert(
    0, str(Path(__file__).resolve().parents[3] / "2026-12-26-boundary" / "pressure")
)
from gram import build, check, bases
from verify import positive, complement
from audit import independent, exact_ldl, E
from quadratic_audit import independent_residual


def main():
    lam = Q(19, 10)
    bound = Q(50792, 100000)
    k = Q(19, 2)
    u = Q(859, 1000)
    check(8 * k < (27 + 8 * k) * u * u and 3 * lam < k, "integrated gradient and slope")
    d = k + 6 * bound - 6 * lam * u
    check(d > 0, "high")
    G, H, V, S = build(4)
    R = complement(G, V, S)
    A = [
        [
            h / 4 + 6 * bound * g - lam * v / 2 - lam**2 * r / (4 * d)
            for g, h, v, r in zip(*row, strict=True)
        ]
        for row in zip(G, H, V, R, strict=True)
    ]
    print(
        "coupling",
        lam,
        "upper",
        bound,
        "tail",
        d,
        "min pivot >= 1e-12 x",
        positive(A) * 10**12 // 1,
        flush=True,
    )
    B, C = independent()
    check([tuple(E[i] for i in m) for m in bases(4)] == B, "orbit basis")
    check(len(C) == len(B) * (len(B) + 1) // 2, "size")
    mats = [
        [[C[max(i, j), min(i, j)][k] for j in range(len(B))] for i in range(len(B))]
        for k in range(4)
    ]
    G2, K2, T, T2 = mats
    Y = independent_residual(G2, T, T2)
    check(mats == [G, H, V, S] and Y == R, "gradient, Haar and full solve")
    # Separate normalization, top shell replaced by 19/2 - 57/5*859/1000.
    delta = Q(19, 2) - Q(57 * 859, 5000) + 6 * Q("0.50792")
    M = [
        [
            h + 24 * Q(".50792") * g - Q(19, 5) * v - Q(361, 100) * r / delta
            for g, h, v, r in zip(*row, strict=True)
        ]
        for row in zip(G2, K2, T, Y, strict=True)
    ]
    check(M == [[4 * x for x in row] for row in A], "assembly")
    print("entries matched", len(C) * 4, "Gram solve size", len(B) ** 2, flush=True)
    exact_ldl(M)


if __name__ == "__main__":
    main()
