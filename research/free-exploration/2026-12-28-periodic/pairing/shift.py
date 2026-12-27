"""Assemble the graded overlap and its inverse electric moment. Only integer arithmetic and Q."""

from fractions import Fraction as Q
from collections import defaultdict
from pathlib import Path
from io import StringIO
from functools import cache
import gzip
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "fifth"))
from inputs5 import frozen, small  # noqa: E402


def need(ok, key):
    if not ok:
        raise ArithmeticError(key)


def source(cut):
    filters = []
    for line in frozen("weights.csv").decode().splitlines()[1:]:
        key, n, m = map(int, line.split(","))
        if n > 2 * cut:
            break
        need(key == len(filters) and m > 0 and n >= 2, "geometry")
        filters.append((n, m))
    return filters


def parse(lines, k):
    A = defaultdict(Q)
    count = 0
    filters = source(k)
    old = frozen("connected").decode().splitlines()[: len(filters)]
    for idx, ((n, m), text, ref) in enumerate(zip(filters, lines, old, strict=True)):
        key, *entries = text.split()
        oldkey, pressure, *prior = ref.split()
        need(int(key) == idx == int(oldkey), ("identity", idx))
        table = defaultdict(dict)
        for field in entries:
            a, e, c = field.split(":")
            i, e, c = int(a), int(e), Q(c)
            need(
                1 <= i <= n - i <= k and c and e not in table[i] and 12 <= e <= 4 * i * (i + 2),
                ("entry", idx, i, e),
            )
            table[i][e] = c
            A[i, n - i, e] += c * m
            if 2 * i < n:
                A[n - i, i, e] += c * m
        for i in range(max(n - k, 1), n // 2 + 1):
            value = sum(table[i].values(), Q())
            energy = sum((t * v / 4 for t, v in table[i].items()), Q())
            need(value == Q(prior[i - 1]) and energy == Q(pressure), ("word moments", idx, i))
            count += 1
    return {a: c for a, c in A.items() if c}, len(filters), count


def exp_power(A, k):
    # Apply the Euler derivative in the left variable, in increasing left degree.
    C = {(0, 0, 0): Q(1)}
    for i in range(1, k + 1):
        nxt = defaultdict(Q)
        for (a, b, f), v in A.items():
            if a > i:
                continue
            for (u, j, t), w in C.items():
                if a + u == i and j + b <= k:
                    nxt[i, j + b, t + f] += a * v * w / i
        C.update((a, c) for a, c in nxt.items() if c)
    return C


def combine(k, lines):
    A, n, tests = parse(lines, k)
    C = exp_power(A, k)
    _, N, H, _ = small()
    D = {}
    for i in range(k + 1):
        for j in range(k + 1):
            row = [(e, c) for (u, v, e), c in C.items() if (u, v) == (i, j)]
            need(sum((c for e, c in row), Q()) == N[i, j], ("total", i, j))
            need(sum((e * c / 4 for e, c in row), Q()) == H[i, j], ("electric", i, j))
            need(
                all(
                    C[j, i, e] == c and (e == 0 or 12 <= e <= 4 * min(i, j) * (min(i, j) + 2))
                    for e, c in row
                ),
                "support",
            )
            D[i, j] = sum((4 * c / e for e, c in row if e), Q())
    return D, C, n, tests


def schur(G, indices):
    A = dict(G)
    for j, u in enumerate(indices):
        rest = indices[j + 1 :]
        need(A[u, u] > 0, ("pivot", u))
        for a in rest:
            for b in rest:
                A[a, b] -= A[a, u] * A[u, b] / A[u, u]


def run(lines, k):
    D, C, n, tests = combine(k, lines)
    _, N, _, _ = small()
    schur(D, list(range(1, k + 1)))
    # psi_1 has energy exactly three. On the remaining columns check for a strict gain.
    J = {a: N[a] / 3 - D[a] for a in D}
    need(all(J[1, j] == 0 for j in range(1, k + 1)), "first column")
    schur(J, list(range(2, k + 1)))
    print(k, "words", n, "pairs", tests, "graded blocks", len(C))
    print("i j inverse_electric")
    for i, j in sorted(D):
        if 1 <= i <= j:
            print(i, j, D[i, j])
    return D, C


def archive(k):
    if k not in (5, 6):
        raise ValueError(k)
    name = "tenth.txt.gz" if k == 5 else "twelfth.txt.gz"
    return gzip.decompress((HERE / name).read_bytes())


@cache
def tensor(k=5):
    return combine(k, StringIO(archive(k).decode()))[0]


if __name__ == "__main__":
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    run(StringIO(archive(k).decode()), k)
