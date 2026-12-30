"""Form a comparison row for each orbit in the selected compression.
Only the proposal command imports numerical libraries.
"""

from pathlib import Path
from fractions import Fraction as Q
import sys, gzip
from flux_buckets import meta, require

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vertex"))
UNIT = 10**9


def selected(work, s, cutoff):
    n, N, m, k, q = meta(work)
    ids = [r for r in range(n) if k[r] == s and q[r] > cutoff]
    require(
        s in range(4) and cutoff >= 0 and ids and max(q[:n]) == 60 and min(q[n:]) == 62
    )
    return n, N, m, q, ids


def diag(a, level):
    p = Q(a, 4) + 2 - level
    ell = (Q(a, 4) + 24 * Q("0.50792")) / Q("1.9")
    return (p * UNIT // 1, -(-ell * UNIT // 1), (p - ell) * UNIT // 1)


def readpairs(path):
    with gzip.open(path, "rb") as f:
        for row in f:
            a, b = map(int, row.split())
            require(a > 0 and 0 <= b <= a)
            yield a, b


def flows(work, case, s, cutoff, level):
    n, N, m, q, ids = selected(work, s, cutoff)
    D = {a: diag(a, level) for a in set(q)}
    require(0 < level < 2 and D[62][2] > 0, "outside")
    x = [0] * N
    y = [0] * N
    for i, (a, b) in zip(ids, readpairs(case / "weights.gz"), strict=True):
        x[i] = a
        y[i] = b
    base = {i: D[q[i]][0] * x[i] ** 2 - D[q[i]][1] * y[i] ** 2 for i in ids}
    with (work / f"b{s}").open("rb") as f:
        for row in f:
            i, j, w = map(int, row.split())
            if not x[i]:
                continue
            if j < n:
                base[i] -= w * (x[i] * x[j] - y[i] * y[j])
            else:
                x[j] += m[i] * w * (x[i] - y[i])
    hits = 0
    for j in range(n, N):
        if x[j]:
            v = m[j] * D[q[j]][2]
            b = 1 + x[j] // v
            require(v * b > x[j])
            x[j] = y[j] = b
            hits += 1
    with (work / f"b{s}").open("rb") as f:
        for row in f:
            i, j, w = map(int, row.split())
            if j >= n and x[i]:
                base[i] -= w * (x[i] - y[i]) * x[j]
    print(
        "sector cut level",
        s,
        cutoff,
        level,
        "rows high nonpositive",
        len(ids),
        hits,
        sum(v <= 0 for v in base.values()),
        flush=True,
    )
    return Q(1), x, y, base, None


def proposal(work, s, cutoff, level, case):
    import numpy as np
    from assign import propose

    case.mkdir(parents=True)
    with np.load(work / f"s{s}q{cutoff}.npz") as d:
        x, y = d["x"], d["y"]

    def quantize(v):
        a, b = float(v).as_integer_ratio()
        return (10**25 * a + b // 2) // b

    with (case / "weights.gz").open("xb") as out:
        payload = "".join(
            f"{quantize(u)} {quantize(v)}\n" for u, v in zip(x, y, strict=True)
        ).encode()
        out.write(gzip.compress(payload, compresslevel=6, mtime=0))
    result = propose(32, work / f"p{s}", *flows(work, case, s, cutoff, level))
    with (case / "target.gz").open("xb") as out:
        out.write(gzip.compress(result, mtime=0))


def claims(tags):
    for token in tags:
        s, k, v = token.split(":")
        yield int(s), int(k), Q(v), HERE / "cert" / f"s{s}q{k}"


def check(work, s, k, level, case):
    from exact import proof

    proof(32, work / f"p{s}", case / "target.gz", *flows(work, case, s, k, level))


if __name__ == "__main__":
    fn = {"propose": proposal, "check": check}[sys.argv[1]]
    for args in claims(sys.argv[3:]):
        fn(Path(sys.argv[2]), *args)
