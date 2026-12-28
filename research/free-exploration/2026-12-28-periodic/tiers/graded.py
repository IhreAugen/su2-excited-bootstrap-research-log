"""Recover the graded short-box Gram matrix. No floating point operations."""

from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
from io import StringIO
import sys
import csv
import gzip
import lzma

HERE = Path(__file__).resolve().parent
EXT = HERE.parent / "longer"
sys.path[:0] = [str(HERE.parent / j) for j in ("sixth", "pairing")]
from short import reduced  # noqa: E402
from shift import exp_power, frozen, need  # noqa: E402


def geometry():
    csvs = frozen("weights.csv") + (EXT / "weights14.csv").read_bytes().split(b"\n", 1)[1]
    for j, row in enumerate(csv.DictReader(StringIO(csvs.decode("ascii")))):
        i, n, m = map(int, (row["id"], row["n"], row["multiplicity"]))
        need(i == j and 2 <= n <= 14 and m > 0, "multiplicity")
        yield n, m


def source():
    return frozen("feed.in") + gzip.decompress((EXT / "feed14.txt.gz").read_bytes())


def parse(f):
    A = defaultdict(Q)
    words = tests = fields = 0
    ref = frozen("connected") + gzip.decompress((EXT / "pressure14.txt.gz").read_bytes())
    for idx, ((n, m), line, old) in enumerate(
        zip(geometry(), f, ref.decode().splitlines(), strict=True)
    ):
        key, *cols = line.split()
        oldkey, p, *moments = old.split()
        need(key == oldkey == str(idx) and (n == 14) == (not moments), "word identity")
        words += 1
        slots = defaultdict(dict)
        for col in cols:
            left, q, z = col.split(":")
            a, e, c = int(left), int(q), Q(z)
            need(
                0 < a <= n - a <= 7 and 12 <= e <= 4 * a * (a + 2) and c and e not in slots[a],
                ("entry", idx),
            )
            slots[a][e] = c
            A[a, n - a, e] += m * c
            fields += 1
        for i in range(max(n - 7, 1), n // 2 + 1):
            v = slots[i]
            if n != 14:
                need(sum(v.values()) == Q(moments[i - 1]), ("overlap", idx, i))
            need(sum(e * c for e, c in v.items()) == 4 * Q(p), ("derivative", idx, i))
            tests += 1
    print("words pairs terms", words, tests, fields, flush=True)
    return {a: c for a, c in A.items() if c}


def generate(path):
    with lzma.open(HERE / "seven.xz", "rt") as f:
        A = parse(f)
    with Path(path).open("x") as f:
        for key, val in sorted(A.items()):
            print(*key, val, file=f)
    print("connected entries", len(A))


def rank(matrix, keys):
    """Semidefinite elimination, including the null rows."""
    d = dict(matrix)
    out = 0
    for i in keys:
        x = d[i, i]
        need(x >= 0 and (x or all(d[i, j] == 0 for j in keys if j > i)), ("pivot", i))
        if x:
            out += 1
            for j in keys:
                if j <= i:
                    continue
                for k in keys:
                    if k > i:
                        d[j, k] -= d[j, i] * d[i, k] / x
    return out


@cache
def data():
    A = {}
    for line in (HERE / "moments.txt").read_text().splitlines():
        a, b, q, v = line.split()
        i, j, e, c = int(a), int(b), int(q), Q(v)
        need(0 < i <= j <= 7 and c and (i, j, e) not in A, "log")
        A[i, j, e] = A[j, i, e] = c
    C = exp_power(A, 7)
    p, N, H, W = reduced()
    X = defaultdict(Q)
    Y = defaultdict(Q)
    for (i, j, e), v in C.items():
        need(C[j, i, e] == v and (12 <= e <= 4 * i * (i + 2) or i == j == e == 0), "support")
        X[i, j] += v
        Y[i, j] += Q(e, 4) * v
    for i in range(8):
        for j in range(8):
            if i == j == 7:
                need(X[i, j] >= N[i, j], "previous estimate")
            else:
                need(X[i, j] == N[i, j], ("gram", i, j))
            need(Y[i, j] == H[i, j], ("kinetic", i, j))
    return (p, dict(X), H, W), C


def test():
    (_, N, H, _), C = data()
    values = sorted({e for i, j, e in C})
    print("graded entries energies", len(C), len(values))
    print("N77", N[7, 7])
    print("H77", H[7, 7])
    counts = []
    for q in values:
        a = {(i, j): C.get((i, j, q), Q()) for i in range(8) for j in range(8)}
        counts.append(rank(a, range(8)))
    print("q:rank", " ".join(str(q) + ":" + str(m) for q, m in zip(values, counts, strict=True)))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(sys.argv[1])
    else:
        test()
