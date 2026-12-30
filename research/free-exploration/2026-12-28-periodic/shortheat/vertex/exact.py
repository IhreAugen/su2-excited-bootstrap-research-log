"""First proof, integer characteristic polynomials in invariant bracket bases."""

from polars import require, eye, penalty, site, projectors, basis
from pieces import pieces
from case import inputs
from math import lcm
from pathlib import Path
from collections import Counter
import sys
import gzip


def matrix(items, x, y, i, d, goal):
    parts = []
    coef = 1
    for j, w, k, key in items:
        r = w * (x[i] * x[j] - y[i] * y[j])
        if not r:
            continue
        require(r > 0, "nonpositive term", i, j)
        a, b = penalty(key)
        coef = lcm(coef, k * b)
        parts.append((a, r, k * b))
    T = -eye(d) * (goal * coef)
    for a, r, b in parts:
        T += a * (r * (coef // b))
    return T


def proof(cap, raw, target, lam, x, y, base, rows):
    margin = base.copy()
    n = 0
    largest = 0
    total = 0
    h = Counter()
    with gzip.open(target, "rb") as f:
        claims = iter(map(int, f.read().split()))
    for i, d, items in pieces(cap, raw):
        if i not in base:
            continue
        if base[i] > 10**4 * x[i] ** 2:
            continue
        g = next(claims)
        require(g >= 0)
        v = g * 1000 * x[i] ** 2
        T = matrix(items, x, y, i, d, v)
        c = (-T).charpoly()
        require(c.degree() == d and min(c.coeffs()) >= 0, "negative coefficient", i, d)
        n += 1
        h[d] += 1
        total += len(items)
        largest = max(d, largest)
        margin[i] += v
    require(next(claims, None) is None, "length")
    require(min(margin.values()) > 0, "margin")
    least = min((v * lam * 10**12 // (10**9 * x[i] ** 2), i) for i, v in margin.items())
    print(
        "dims",
        sorted(h.items()),
        "matrices",
        n,
        "largest",
        largest,
        "terms",
        total,
        "min",
        least,
        flush=True,
    )
    print(
        "local",
        site.cache_info().currsize,
        projectors.cache_info().currsize,
        basis.cache_info().currsize,
    )


if __name__ == "__main__":
    from tape import verify

    z = Path(__file__).resolve().parents[1]
    raw, tape, case = map(Path, sys.argv[1:])
    verify("C", tape)
    proof(32, tape, case / "target.gz", *inputs(z, raw, case))
