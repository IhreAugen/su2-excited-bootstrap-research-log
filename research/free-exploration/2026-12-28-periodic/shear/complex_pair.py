"""Independent interval version in the normalization sum pi**p = 1."""

import argparse
import json
from pathlib import Path
import sys
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "separate"))
from products import audit as traverse, check, exact  # noqa: E402

ctx.prec = 512


def endpoints(total, top, ceiling):
    # For the time trace on the double cover, u^2+v^2 >= top^2
    # with u,v the positive and negative contributions and u+v <= ceiling.
    mass = total - top
    left = arb(0) if ceiling >= total else (total - ceiling) / 2
    square = 2 * top * top - ceiling**2
    if square <= 0:
        right = mass
    else:
        cut = (total - square.sqrt()) / 2
        right = cut if cut < mass else mass
    check(mass > 0 and left < right, "sector")
    return [(mass - left, left / 2), (mass - right, right / 2)]


def moment(a, b, p):
    return a**p + 2 * b**p


def refine(cost, heat, p, q, r):
    total = cost ** (1 / p)
    ceiling = heat ** (2 / p)
    w = (1 + r**p) ** (-1 / p)
    for _ in range(8):
        pair = endpoints(total, w, ceiling)
        values = [moment(a, b, p) for a, b in pair]
        v = values[0].max(values[1])
        w = w.max((1 - v) ** (1 / p))
    pair = endpoints(total, w, ceiling)
    M = total / w - 1
    check(M > 0 and (p - 1 - M**p) / (1 + M**p) ** 2 > (p * q - 1) * M ** (p * q - p), "curvature")
    vals = [(w**p + moment(a, b, p)) ** q / (w ** (p * q) + moment(a, b, p * q)) for a, b in pair]
    return vals[0].max(vals[1])


def audit(item):
    return traverse(item, refine=refine)


def run(path):
    print("s g periods before doubling")
    for row in json.loads(path.read_text()):
        check(min(exact(x[1]) for x in row["space"] if x[2] < 0) > 2, "timing")
        print(row["budget"], row["gap"], audit(row), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, nargs="?", default=HERE / "paths.json")
    run(parser.parse_args().path)
