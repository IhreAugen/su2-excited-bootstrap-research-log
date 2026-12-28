"""Thermal Gram polynomials of the even two-period cube."""

from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
from hashlib import sha256
from io import StringIO
import csv
import gzip
import lzma
import sys

from support22 import HERE, need

BASE = HERE.parent
previous = sys.path.copy()
sys.path.insert(0, str(BASE / "tiers"))
from graded import rank, source, exp_power  # noqa: E402

sys.path.insert(0, str(BASE / "overlap"))
from assemble import matrices  # noqa: E402

sys.path[:] = previous

ORDER = 7
IDS = range(ORDER + 1)


def feed():
    return gzip.decompress((HERE / "feed.in.gz").read_bytes()).splitlines(keepends=True)


def common():
    # Compare signed words, not an index guessed from the degree.
    ref = source().splitlines(keepends=True)
    wanted = {t.split(b" ", 1)[1]: i for i, t in enumerate(feed())}
    need(len(wanted) == len(feed()), "duplicate")
    same = {}
    with lzma.open(BASE / "tiers" / "seven.xz") as f:
        for j, (cmd, line) in enumerate(zip(ref, f, strict=True)):
            i = wanted.get(cmd.split(b" ", 1)[1])
            if i is not None:
                key, _, data = line.partition(b" ")
                need(int(key) == j and i not in same, "other key")
                same[i] = data
    need(len(same) == 3057, "shared coverage")
    return same


def weights():
    raw = gzip.decompress((HERE / "weights.csv.gz").read_bytes())
    records = csv.DictReader(StringIO(raw.decode()))
    for i, r in enumerate(records):
        idx, n, m = map(int, (r["id"], r["n"], r["multiplicity"]))
        need(idx == i and 2 <= n <= 14 and n % 2 == 0 and m > 0, "row")
        yield n, m


def parse(raw, out):
    print("word sha256", sha256(raw).hexdigest())
    lines = raw.splitlines(keepends=True)
    shared = common()
    T = defaultdict(Q)
    p = defaultdict(Q)
    count = fields = 0
    for idx, ((n, m), line) in enumerate(zip(weights(), lines, strict=True)):
        key, _, data = line.partition(b" ")
        need(int(key) == idx, "order")
        if idx in shared:
            need(data == shared[idx], "other geometry", idx)
        table = defaultdict(dict)
        for field in data.decode("ascii").split():
            a, e, c = field.split(":")
            a, e, c = int(a), int(e), Q(c)
            need(
                0 < a <= n - a <= ORDER
                and 12 <= e <= 4 * a * (a + 2)
                and e % 2 == 0
                and c
                and e not in table[a],
                "term",
                idx,
            )
            table[a][e] = c
            T[a, n - a, e] += m * c
            fields += 1
        values = set()
        for i in range(max(n - ORDER, 1), n // 2 + 1):
            row = table[i]
            values.add(sum((e * y for e, y in row.items()), Q()) / 4)
            count += 1
        need(len(values) == 1, "log derivative", idx)
        p[n] += m * values.pop()
    print("words shared pairs terms", len(lines), len(shared), count, fields)
    with Path(out).open("x") as f:
        for key, c in sorted(T.items()):
            if c:
                print(*key, c, file=f)
    print("log terms", sum(bool(c) for c in T.values()))
    return p


def connected(path):
    entries = {}
    for line in Path(path).read_text().splitlines():
        i, j, q, z = line.split()
        i, j, q, z = int(i), int(j), int(q), Q(z)
        need(1 <= i <= j <= ORDER and z and (i, j, q) not in entries and (i + j) % 2 == 0, "log")
        entries[i, j, q] = entries[j, i, q] = z
    return entries


@cache
def data(path=HERE / "moments.txt"):
    A = connected(path)
    p = [None] * (2 * ORDER + 2)
    for n in [0, 1, 2 * ORDER + 1]:
        p[n] = Q()
    for i in range(1, ORDER + 1):
        for j in range(i, ORDER + 1):
            w = sum((q * z for (a, b, q), z in A.items() if (a, b) == (i, j)), Q()) / 4
            need(p[i + j] is None or p[i + j] == w, "pressure", i, j)
            p[i + j] = w
    need(p[2] == 2 and all(not p[i] for i in range(1, len(p), 2)), "parity")
    C = exp_power(A, ORDER)
    N = defaultdict(Q)
    E = defaultdict(Q)
    for (i, j, q), z in C.items():
        need(
            C[j, i, q] == z and (12 <= q <= 4 * i * (i + 2) and q % 2 == 0 or i == j == q == 0),
            "support",
        )
        N[i, j] += z
        E[i, j] += q * z / 4
    H, W = matrices(p, N, ORDER)
    need(all(H[i, j] == E[i, j] and N[i, j] == N[j, i] for i in IDS for j in IDS), "consistency")
    need(all(W[0, i] == p[i + 1] == 3 * N[1, i] for i in IDS), "plaquette")
    return p, dict(N), H, W, C


def projected(p, C):
    D = {key: v for key, v in C.items() if key[2]}
    for i in IDS:
        for j in IDS:
            key = (i, j, 12)
            D[key] = D.get(key, Q()) - p[i + 1] * p[j + 1] / 6
    return {key: v for key, v in D.items() if v}


def report(path):
    p, N, H, W, C = data(path)
    print("pressure n coefficient")
    for i, z in enumerate(p):
        if z:
            print(i, z)
    D = projected(p, C)
    need(rank(N, IDS) == len(IDS), "full rank")
    need(all(min(i, j) > 1 for i, j, _ in D), "projector")
    print("heat terms", len(C), len(D))
    for d in C, D:
        layers = sorted({q for i, j, q in d})
        print(
            "layers",
            len(layers),
            "q:rank",
            " ".join(
                f"{e}:" + str(rank({(i, j): d.get((i, j, e), Q()) for i in IDS for j in IDS}, IDS))
                for e in layers
            ),
        )
    return p


if __name__ == "__main__":
    if len(sys.argv) > 1:
        path = Path(sys.argv[2])
        p = parse(Path(sys.argv[1]).read_bytes(), path)
        c = report(path)
        need(all(c[n] == v for n, v in p.items()), "aggregated pressure")
    else:
        report(HERE / "moments.txt")
