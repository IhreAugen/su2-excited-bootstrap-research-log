"""Tie the numerical statements in the manuscript to the released tables."""
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile
import csv

HERE = Path(__file__).resolve().parent
BASE = "research/free-exploration/"
POLE = BASE + "2026-12-26-boundary/pole/"


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def run():
    tex = (HERE / "article.tex").read_text(encoding="utf-8")
    with ZipFile(HERE / "supplement.zip") as src:
        costs = [Q()] * 7
        rows = src.read(BASE + "2026-12-26-gap/clusters.txt").decode().splitlines()[1:]
        for line in rows:
            size, count, _, orders, _, value = line.split("|")
            degree = sum(map(int, orders))
            require(len(orders) == int(size) and 1 <= degree <= 6, "ledger")
            costs[degree] += Q(value) * int(count) / int(size)
        values = tex.split("(a_n/R^n)")[1].split("=(")[1].split(")")[0]
        limits = list(map(Q, values.split(",")))
        require(len(limits) == 6, "vacuum orders")
        for i, cap in enumerate(limits, 1):
            require(0 < costs[i] <= cap, ("vacuum cost", i))
        print("vacuum ledger records", len(rows), "orders", len(limits))
        rounded = []
        for line in src.read(POLE + "rooted.txt").decode().splitlines():
            if line.startswith("order "):
                _, n, _, _, _, norm, _, dec = line.split()
                require(Q(dec) == Q(norm), ("upward rounding", n))
                if int(n) >= 2:
                    rounded.append(dec)
        require(len(rounded) == 4 and ",".join(rounded) in tex, "printed marked bounds")
        print("marked column ceilings", *rounded)
        norms = list(csv.DictReader(src.read(POLE + "spatial_norms.csv").decode().splitlines()))
        require(",".join(r["terms"] for r in norms) in tex, "row sizes")
        for row in norms[:2]:
            a = Q(row["constant"])
            require(r"\frac{%d}{%d}" % (a.numerator, a.denominator) in tex, "scalar term")
        intervals = src.read(POLE + "refined.txt").decode().splitlines()[-6:]
        shown = 0
        for row in intervals:
            coupling, _, _, low, high = row.split()
            if coupling == "1017/10000":
                require(low + r",\ " + high in tex, coupling)
            elif coupling in {"1/20", "2/25", "1/10"}:
                require("$" + coupling + "$&" + low + "&" + high in tex, coupling)
            else:
                continue
            shown += 1
        require(shown == 4, "interval count")
        print("PASS row sizes, leading scalar coefficients and", shown, "gap enclosures")


if __name__ == "__main__":
    run()
