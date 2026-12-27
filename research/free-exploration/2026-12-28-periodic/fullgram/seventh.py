"""Complete the two 8 x 8 generalized eigenproblems without extrapolating any coefficients."""

from fractions import Fraction as Q
from pathlib import Path
from functools import cache
import sys
import csv
import gzip
from hashlib import sha256

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent / "overlap"
sys.path[:0] = [str(ARCH), str(HERE.parent / "fifth")]
from assemble import matrices, check_gram, collect  # noqa: E402
from inputs import generate, guard  # noqa: E402


def archive():
    return gzip.decompress((ARCH / "coefficients.txt.gz").read_bytes()) + gzip.decompress(
        (HERE / "extra.txt.gz").read_bytes()
    )


def prepare(work):
    generate(work, 14)
    for name in ("marginals", "resolvent"):
        (work / (name + ".out")).write_bytes(archive())


def compare(work):
    a = (work / "marginals.out").read_bytes()
    b = (work / "resolvent.out").read_bytes()
    guard(a == b == archive(), "word archive")
    extra = (HERE / "extra.txt.gz").read_bytes()
    print("archive", len(a.splitlines()), sha256(a).hexdigest())
    print("extra", sha256(gzip.decompress(extra)).hexdigest())
    collect(work)
    guard((work / "gram.csv").read_bytes() == (HERE / "gram.csv").read_bytes(), "table")


def odd(L):
    if L == 4:
        return Q(0)
    guard(L == 3, "extent")
    with (HERE.parent / "odd3" / "pressure.csv").open() as f:
        return next(Q(row["total_pressure"]) for row in csv.DictReader(f) if row["degree"] == "15")


@cache
def cube(L):
    p = [None] * 15
    g = {}
    with (HERE / "gram.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["L"]) != L:
                continue
            i, j = int(row["left"]), int(row["right"])
            v = Q(row["total_pressure_at_sum"])
            guard(p[i + j] in (None, v) and (i, j) not in g, "table integrity")
            p[i + j] = v
            g[i, j] = g[j, i] = Q(row["overlap"])
    guard(None not in p and len(g) == 120, "triangle")
    p.append(odd(L))
    h, w = matrices(p, g, 7)
    check_gram(g, h, L, 7)
    guard(L != 4 or w[7, 7] == 0, "even cube")
    return p, g, h, w


def audit(work, L):
    from alternate import data, exact

    p, g, h, w = data(work, 14, L)
    p = p + [exact(str(odd(L)))]
    # Last magnetic antidiagonal: start at W[0,14] and advance to the other end.
    val = p[15]
    for i in range(1, 15):
        j = 14 - i
        val -= sum(p[k] * g[i - k, j + 1] for k in range(2, i + 1))
        val += sum(p[k] * g[i, j + 1 - k] for k in range(2, j + 2))
        if i == 7:
            if L == 4:
                guard(val == 0, "magnetic even")
            w[i, j] = val
    guard(val == p[15], "other end")
    for primary, dual in zip(cube(L), (p, g, h, w), strict=True):
        for key in range(len(primary)) if isinstance(primary, list) else primary:
            guard(exact(str(primary[key])) == dual[key], ("entry", key))
    print("matched", L, "orders 0 to 15, including the full seventh row")
    return p, g, h, w


def display():
    for L in [3, 4]:
        p, g, h, w = cube(L)
        print(L, "p15", p[15])
        print(L, "N77", g[7, 7])
        print(L, "h77", h[7, 7])
        print(L, "W77", w[7, 7])


if __name__ == "__main__":
    display()
