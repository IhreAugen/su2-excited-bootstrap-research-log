"""Orbit certificates for a two-sided remainder estimate and refined trace thresholds."""

import argparse
import gzip
import sys
from pathlib import Path
from functools import cache

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lever"))
from operator_rows import REFERENCE, UPPER, LOWER, BASE, Q, read, verify, need  # noqa: E402

MAX = Q(".7015")
BETA = Q(".06")
ALPHA = BETA / (1 + BETA)
CAP = Q("4.54")
OFFSET = Q(1, 2)
FLOORS = [(Q(".7"), 18, Q("1.74")), (Q(".7"), 26, Q("1.86"))]
CASES = [(MAX, 0, OFFSET), *FLOORS]


def sign(q):
    return MAX * (Q(q, 4) + 54 * UPPER) / REFERENCE


@cache
def support(q):
    h = Q(q, 4)
    if q <= 36:
        residual = Q(".08") + Q(".07") * (q - 12) / 24
        return (BETA * (h + CAP * MAX**2 + sign(q)) + residual) / (1 + BETA)
    return h + BASE * MAX**2 - sign(q) - (OFFSET if q <= 62 else 0)


@cache
def upper(q):
    return Q(q, 4) + CAP * MAX**2 + sign(q) - support(q)


@cache
def leftover(q):
    return support(q) - BETA * upper(q)


def geometry(case, labels, levels):
    R, cut, d = case

    def p(q):
        if cut:
            return Q(q, 4) + LOWER * R**2 - d
        return Q(q, 4) + BASE * R**2 - support(q)

    def w(q):
        return R * (Q(q, 4) + 54 * UPPER) / REFERENCE

    ids = [i for i, (_, s, q) in enumerate(labels) if (q > cut if cut else s == 0)]
    en = {labels[i][2] for i in ids}
    need(max(levels) <= 62 and min(levels) >= 37 and all(1 <= q <= 36 for q in en), "contact")
    if cut:
        need(p(38) - w(38) > p(37) - w(37) > 0, "tail")
    else:
        need(case == CASES[0] and min(en) >= 12, "neutral")
        # The diagonal on uncontacted layers is allowed to vanish.
        for q in range(12, 65):
            s, u = support(q), upper(q)
            need(0 < s <= Q(q, 4) - BASE * R**2 and u > 0 and leftover(q) > 0, "uniform", q)
            if q >= 37:
                need(p(q) - w(q) == (d if q <= 62 else 0), "offset", q)
        need(
            support(64) > support(63) and upper(64) > upper(63) and leftover(64) > leftover(63),
            "slopes",
        )
    return (ids, {q: p(q) for q in en}, {q: w(q) for q in en}, {q: p(q) - w(q) for q in levels})


def generate(path):
    from iterate import edges, propose

    data = read()
    graph = edges(data)
    with (
        path.open("xb") as sink,
        gzip.GzipFile(filename="", mode="wb", fileobj=sink, mtime=0, compresslevel=6) as f,
    ):
        for case in CASES:
            pairs, it, rho = propose(data, graph, case, forms=geometry)
            print(*case, it, round(rho, 9), flush=True)
            verify(data, case, pairs, forms=geometry)
            row = " ".join([*map(str, case), *(f"{x}:{y}" for x, y in pairs)])
            f.write((row + "\n").encode())


def check(path):
    data = read()
    print("R cut allowance low_rows contact min_floor_x1e12 max_x")
    with gzip.open(path, "rt") as f:
        for case, line in zip(CASES, f, strict=True):
            R, c, d, *words = line.split()
            need(case == (Q(R), int(c), Q(d)), "case")
            pairs = [tuple(map(int, v.split(":"))) for v in words]
            print(*case, *verify(data, case, pairs, forms=geometry), flush=True)
    print("minimum residual * 1e12", min(leftover(q) for q in range(12, 64)) * 10**12 // 1)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path, nargs="?", default=HERE / "pairs.gz")
    p.add_argument("--design", action="store_true")
    a = p.parse_args()
    if a.design:
        generate(a.path)
    else:
        check(a.path)
