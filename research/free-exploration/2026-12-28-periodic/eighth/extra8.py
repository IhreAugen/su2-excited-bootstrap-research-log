"""Aggregate the two short-box winding corrections using exact rational arithmetic."""

from collections import defaultdict
from pathlib import Path
import argparse
import gzip
from itertools import chain
from io import BytesIO
import sys
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from assemble8 import groups, require  # noqa: E402


def read(path):
    m = {}
    for line in path.read_text().splitlines():
        i, a, b = map(int, line.split())
        require(
            i >= 0 and i not in m and a >= 0 and not a % 2 and b >= 0 and a + b > 0,
            "magnetic weights",
        )
        m[i] = a, b
    return m


def stream(base, n):
    if n == 17:
        data = HERE / "seventeen"
        return gzip.open(data / "full17.heat.gz", "rb"), BytesIO(
            gzip.decompress((data / "short-weights.csv.gz").read_bytes())
        )
    if n == 16:
        a = base / "generated" / "16"
        return groups(base / "heat_b", a / "feed.in", "8"), (a / "weights.csv").open("rb")
    from inputs5 import frozen

    rows = chain(*[(base / f"eight{k}.out").open("rb") for k in [13, 14, 15]])
    old = HERE.parent / "longer"
    weights = frozen("weights.csv") + b"".join(
        (old / f"weights{k}.csv").read_bytes().partition(b"\n")[2] for k in [14, 15]
    )
    return rows, BytesIO(weights)


def calculate(base, n, folder):
    rows, weights = stream(base, n)
    require(next(weights).strip() == b"id,n,multiplicity", "header")
    split = read(folder / f"charges{n}.txt" if n != 15 else HERE.parent / "twist" / "charges.txt")
    out = [defaultdict(Q) for _ in range(2)]
    total = 0
    if n == 16:
        weights = list(weights)

        def indexed():
            for line in rows:
                i = int(line.split(None, 1)[0])
                yield i, line, weights[i]

        selected = indexed()
    else:
        selected = ((i, row, w) for i, (row, w) in enumerate(zip(rows, weights, strict=True)))
    for i, row, w in selected:
        key, d, m = map(int, w.split(b","))
        j, _, tail = row.partition(b" ")
        require(int(j) == key and (n == 15 or (d == n and key == i)) and m > 0, "row")
        total += 1
        if i not in split:
            continue
        mult = split.pop(i)
        require(sum(mult) <= m, "count")
        for token in tail.split():
            t, q, val = token.split(b":")
            x, y, e = int(t), d - int(t), int(q)
            require(0 < x <= y <= (9 if n == 17 else 8) and not e % 2 and e >= 12, "range")
            for a, L in zip(mult, out):
                if a:
                    L[x, y, e] += a * Q(val.decode())
    require(total and not split and (n != 16 or total == len(weights)), "missing")
    check = defaultdict(set)
    for j, sums in enumerate(out, 1):
        dp = defaultdict(Q)
        for (i, k, q), v in sums.items():
            dp[i, k] += q * v / 4
        for (i, k), v in dp.items():
            check[j, i + k].add(v)
        if n == 15:
            old = {}
            for line in (HERE.parent / "twist" / "changes.txt").read_text().splitlines():
                a, i, k, q, v = line.split()
                if int(a) == j:
                    old[int(i), int(k), int(q)] = Q(v)
            raw = {k: v for k, v in sums.items() if k[1] <= 7 and v}
            if dp[7, 8]:
                raw[0, 15, 0] = dp[7, 8]
            require(raw == old, "magnetic overlap with degree 7")
    require(all(len(v) == 1 for v in check.values()), "energy from columns")
    text = "".join(
        f"{j} {i} {k} {q} {v}\n"
        for j, data in enumerate(out, 1)
        for (i, k, q), v in sorted(data.items())
        if v
    )
    print("changes", n, total, len(text.splitlines()), flush=True)
    return text


def run(base, n, dest=None):
    folder = dest if dest else HERE / "sixteen"
    result = calculate(base, n, folder)
    name = folder / f"changes{n}.txt"
    if dest:
        with name.open("x") as f:
            f.write(result)
    else:
        require(name.read_text() == result, name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("n", type=int, choices=(15, 16, 17))
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.base, args.n, args.out)
