"""Sensitivity of the *same* condensed scalar rows to the gradient gain.
Keep x,y, all rounded angular credits, epsilon and b fixed. The test vector
is the same low amplitude, with orbit multiplicities. Negative weighted
mean rules out simultaneous positivity of this fixed list, nothing else.
"""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import gzip
import sys

from table import WIDTH, jobs, job, setup, need, DEN, HEIGHT, COUPLING
from multiplet.table import supports
from bands.box import select, vectors
from lift_rows import special, read
from pieces import pieces


def test(i, data, x, credit):
    unit, labels, rows, levels = data
    p, N, d = setup(i, levels)
    _, _, old = supports(job(i), COUPLING, HEIGHT, i, levels, width=WIDTH)
    need(d.keys() == old.keys() and all(d[k] >= old[k] > 0 for k in d), "monotonic")
    (_, _, _, _, rho), epsilon, _ = job(i)
    f = norm = c = 0
    mass = Counter()
    aux = Counter()
    high = Counter()
    for j, (a, b) in x.items():
        m, _, q = labels[j]
        norm += m * a * a
        mass[q] += m * a * a
        aux[q] += m * b * b
        c += credit[j] * m * a * a
        for k, h, w in rows[j]:
            if k not in x:
                continue
            u, v = x[k]
            if h:
                e = 10000 - epsilon if h < WIDTH + 13 else 10000
                high[h] += m * w * (10000 * a - e * b) * (10000 * u - e * v)
            else:
                f += m * w * (rho if special(j, k, labels) else DEN) * (a * u - b * v)
    low = (
        sum(mass[q] * p(q) - aux[q] * N(q) for q in mass)
        + Q(c, 10**6)
        - Q(f, unit * DEN)
    )

    def score(D):
        z = sum(Q(amount, unit**2 * 10**8) / D[q] for q, amount in high.items())
        return (low - z) / norm

    after, before = score(d), score(old)
    need(after > 0 and after >= before, "sign", i)
    print(
        i,
        len(x),
        before * 10**12 // 1,
        after * 10**12 // 1,
        (after - before) * 10**12 // 1,
        flush=True,
    )


def main(path, pairs, bank):
    ids = jobs(int(path.name))
    data = read(WIDTH, path)
    owners = [i for i, _, _ in pieces(32, path / "pa.txt")]
    with gzip.open(bank / "credits.gz", "rt") as f:
        gains = iter(map(int, f.read().split()))
    print("id n weighted mean before after increment (floor x1e12)")
    for i, row in vectors(pairs, ids):
        x = dict(zip(select(data[1], i), row, strict=True))
        credits = Counter()
        for j in owners:
            if j in x:
                credits[j] += next(gains)
        test(i, data, x, credits)
    need(next(gains, None) is None, "credits")
    print("PASS coupled comparison", path.name)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
