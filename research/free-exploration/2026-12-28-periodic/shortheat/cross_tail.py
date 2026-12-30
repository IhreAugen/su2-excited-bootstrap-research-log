"""Check the high rank bound via node values and a triangular-prism transfer.
The only shared pressure inputs are the local scalar ratios and linked wave integrals.
"""

from pathlib import Path
import sys
from flint import arb, fmpq as Q, arb_mat, ctx

ctx.prec = 384
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "eighth"))
from rebuild_wave import recover


def require(x, *msg):
    if not x:
        raise ArithmeticError(msg)


def scalar():
    # Sum the two fusion branches before using Casimir and opposite-pair bounds.
    v = [Q(i, 10**5) for i in (68747, 55622, 46276, 39502, 35189, 42592)] + [Q(1), Q(1)]
    for a in range(8):
        x = sum((a + 1 + s) * (v[a] if s == 1 else 1 / v[a - 1]) for s in (-1, 1)) / (
            2 * a + 2
        )
        y = sum(s * (v[a] if s == 1 else 1 / v[a - 1]) for s in (-1, 1)) / (a + 1)
        require(y <= 0, "opposite pair")
        cas = Q(a * (a + 2), 4)
        loss = 4 * x * x + y * y * (cas + Q(a * a, 4)) - cas
        require(2000 * loss < 3781, "star", a)
    # Full positivity tests replaced here by explicit signs of the determinants:
    # negative determinant implies at least one direction strictly below zero.
    from flint import fmpq_mat

    for j in range(3):
        _, N, H, W = recover("A", j, 8)[0]
        M = fmpq_mat(
            [
                [100 * (H[k, l] - W[k, l]) + 447 * N[k, l] for l in range(9)]
                for k in range(9)
            ]
        )
        require(M.det() < 0, "A", j)
    print("PASS local spin costs and three determinant signs")


def nodes():
    # 25 Gauss nodes integrate degrees through 49, including degree 48.
    n = 25
    I = range(n)
    theta = [arb.pi() * (k + 1) / (n + 1) for k in I]
    v = [[((r + 1) * u).sin() / u.sin() for r in range(9)] for u in theta]
    w = [2 * u.sin() ** 2 / (n + 1) for u in theta]
    a = [(-arb(r * (r + 2)) / 5).exp() for r in range(9)]
    rem = 100 * (-arb(99) / 5).exp() / (1 - arb(121) / 100 * (-arb(21) / 5).exp())
    # Independent upper polynomial with a slightly larger remainder.
    require(rem < arb("0.00000026"), "tail")
    k = arb_mat(
        [
            [
                sum(a[l] * v[i][l] * v[j][l] for l in range(9)) + arb("0.00000026")
                for j in I
            ]
            for i in I
        ]
    )
    # D is the bond. A three-column tensor is contracted against three short edges.
    D = arb_mat([[k[i, j] ** 2 for j in I] for i in I])
    w0 = arb_mat(
        [
            [D[i, j] * D[j, k] * D[k, i] * w[i] * w[j] * w[k] for j in I for k in I]
            for i in I
        ]
    )
    t = w0
    for _ in range(3):
        r = D * t
        t = arb_mat([[r[k, i * n + j] for j in I for k in I] for i in I])
    z = sum(x * y for x, y in zip(t.entries(), w0.entries(), strict=True)) ** 3
    print("Gauss prism", z.str(17), "log", z.log().str(17))
    require(z.log() < arb("28.24"), "log")
    return z


def main():
    scalar()
    z = nodes()
    for n, q in [
        (100, 197),
        (105, 192),
        (110, 188),
        (115, 184),
        (117, 182),
        (120, 180),
    ]:
        t = arb(n) / 20
        d = t * (arb("4.47") - arb(54) * 3781 / 8000) + (3 * t / 4 - arb(4) / 5) * q / 4
        y = z * (-d).exp()
        require(y < arb("1e-5"), "rank", n, q)
        print("T", Q(n, 20), "q", q, "upper", y.str(14))
    print("PASS prism and rank tail for each seam")


if __name__ == "__main__":
    main()
