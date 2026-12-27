"""Sum total pressure and compare lower orders only after aggregation."""

from collections import defaultdict
from fractions import Fraction as Q
import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def need(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def compute(weights, values):
    p = defaultdict(Q)
    sizes = defaultdict(int)
    mass = defaultdict(int)
    for i, (a, row) in enumerate(zip(csv.DictReader(weights), values, strict=True)):
        u, x = row.split()
        degree = int(a["n"])
        v = int(a["multiplicity"])
        need(i == int(u) == int(a["id"]) and v > 0 and 1 <= degree <= 15 and degree % 2 == 1, "input")
        p[degree] += v * Q(x)
        sizes[degree] += 1
        mass[degree] += v
    return p, sizes, mass


def pressure():
    with (ROOT / "weights.csv").open() as f, gzip.open(ROOT / "main.out.gz", "rt") as g:
        p, sizes, mass = compute(f, g)
    with (ROOT.parent / "periods" / "pressure.csv").open() as f:
        previous = {int(a["n"]): 81 * Q(a["excess_L"]) for a in csv.DictReader(f) if a["L"] == "3"}
    for k in range(1, 15, 2):
        need(p[k] == previous[k], ("previous", k))
    return p, sizes, mass


if __name__ == "__main__":
    p, sizes, mass = pressure()
    print("degree,words,embeddings,total_pressure,per_link,scaled_total_floor_1e17")
    for d in range(1, 16, 2):
        print(d, sizes[d], mass[d], p[d], p[d] / 81, p[d] * 10**17 // 1, sep=",")
