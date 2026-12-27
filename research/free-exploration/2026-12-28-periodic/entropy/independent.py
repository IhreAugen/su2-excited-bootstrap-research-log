"""Independent moment and logarithm calculation for the Gibbs estimate."""

import csv
import sys
from math import comb
from itertools import product
from pathlib import Path
from fractions import Fraction as F
from flint import ctx, arb, fmpq

ctx.prec = 256
BASE = Path(__file__).resolve().parent


def q(x):
    f = F(x)
    return arb(fmpq(f.numerator, f.denominator))


def check(v, k):
    if not v:
        raise ArithmeticError(k)


def coefficients():
    # Build chi_n as a polynomial in x = Tr(U), with Catalan Haar moments.
    pol = [[1], [0, 1]]
    for k in range(2, 6):
        z = [0] + pol[-1]
        for j, m in enumerate(pol[-2]):
            z[j] -= m
        pol.append(z)
    return pol


def moment():
    co = coefficients()
    h = list(map(q, ["0", "1.2", "1.8", "3.15", "5.3", "8"]))
    table = {}
    for c, t in zip(co, h):
        for i, j in product(range(len(c)), repeat=2):
            if c[i] * c[j]:
                table[i, j] = table.get((i, j), arb(0)) + (-t).exp() * (c[i] * c[j])
    data = {(0, 0): arb(1)}
    for _ in range(6):
        out = {}
        for (a, b), u in data.items():
            for (i, j), v in table.items():
                key = a + i, b + j
                out[key] = out.get(key, arb(0)) + u * v
        data = out

    def weight(k):
        return comb(k, k // 2) // (1 + k // 2) if not k % 2 else 0

    value = sum(v * weight(a) * weight(b) for (a, b), v in data.items())
    # Exact generating function for sum from k=6 of (k+1)^2 exp(-2k).
    z = arb(-2).exp()
    tail = (1 + z) / (1 - z) ** 3 - sum((k + 1) ** 2 * z**k for k in range(6))
    upper = (value.root(6) + tail).log()
    check(upper < q(".345"), "moment")
    print(
        "degree-30 Haar moments, upper log ceiling x 1e12", int((upper * 10**12).ceil().unique_fmpz())
    )
    return upper


def run(path):
    log_upper = moment()
    total = 0
    fixed = 0
    fields = list(map(q, ["0", "1.2", "1.8", "3.15", "5.3", "8", "12", "14"]))
    with path.open() as f:
        for row in list(csv.reader(f))[1:]:
            ell, t = map(int, row[:2])
            a = q("13/9" if ell == 3 else "22/15")
            seq = [arb(0), arb(0)] + list(map(q, row[4:]))
            for i in range(11, 36):
                seq.append(10 * seq[-1] / (i * (i + 2)))
            for i in range(3, 35):
                w = seq[i]
                e = a * i * (i + 2) / 4 + q(".232") + 2 * (w / (i + 1)).log() / t
                check(e * w > 2 * (seq[i - 1] + seq[i + 1]), ("tridiagonal", ell, t, i))
                if i >= 4:
                    check(e > 4, i)
                if i >= 10:
                    check(e > i * (i + 2) / q(5) + 1, i)
                total += 1
            # A tangent positive semidefinite inequality on occupations.
            y0, y1 = map(q, row[2:4])
            ratios = [y0, y1, seq[3] / seq[2], seq[4] / seq[3], q("1/5"), q(".5"), q(".5"), q(".5")]
            diag = [arb(i * (i + 2)) / 4 - u / t for i, u in enumerate(fields)]
            d = diag.copy()
            for j, r in enumerate(ratios[:-1]):
                d[j] -= (1 - q(".448") / t) * r / 2
                d[j + 1] -= (1 - q(".448") / t) / r / 2
            base = d[0].min(d[1])
            check(all(d[k] > base for k in range(2, len(d))), "low coefficients")
            p = q(".08") - q(".1568") / t
            hot = base + p - log_upper / t + sum((d[k] - base) * seq[k] ** 2 for k in [2, 3, 4])
            cold = sum(diag[k] * seq[k] ** 2 for k in [2, 3, 4]) - p - log_upper / t
            check(hot > 0 and cold > 0, "energy")
            fixed += 1
            for L in [3] if ell == 3 else [4, 6]:
                if (L, t) in ((3, 8), (4, 8), (6, 6)):
                    y = seq[7]
                    err = (
                        3
                        * L**3
                        * (
                            2 * t * seq[6] * y
                            + sum(v * v for v in seq[7:35])
                            + seq[35] ** 2 * 196 / 195
                        )
                    )
                    print("K 7", L, t, "ceiling x 1e12", int((err * 10**12).ceil().unique_fmpz()))
    print(fixed, "endpoint pairs checked,", total, "recurrences checked by direct ball logs")


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else BASE / "barriers.csv")
