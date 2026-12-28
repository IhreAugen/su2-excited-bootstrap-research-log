"""The total degree-15 vacuum coefficient on the short torus, with exact weights."""

from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import gzip
import csv

HERE = Path(__file__).resolve().parent


def demand(ok, text):
    if not ok:
        raise ArithmeticError(text)


def content(name):
    raw = (HERE / name).read_bytes()
    return gzip.decompress(raw) if name.endswith(".gz") else raw


def coefficient(order):
    words = content(f"feed{order}.txt.gz").decode().splitlines()
    output = content(f"pressure{order}.txt.gz").decode().splitlines()
    weights = csv.DictReader(content(f"weights{order}.csv").decode().splitlines())
    first = int(words[0].split()[0])
    total = Q(0)
    counts = Counter()
    rows = 0
    for key, (word, line, row) in enumerate(zip(words, output, weights, strict=True), first):
        i, empty, n, *labels = map(int, word.split())
        name, c = line.split()
        m = int(row["multiplicity"])
        demand(
            key == int(row["id"]) == i == int(name) and empty == 0 and n == order == int(row["n"]),
            "index",
        )
        demand(m > 0 and len(labels) == 4 * n and all(1 <= abs(x) <= 54 for x in labels), "size")
        demand(
            all(len(set(map(abs, labels[j : j + 4]))) == 4 for j in range(0, len(labels), 4)), "square"
        )
        demand(all(a % 2 == 0 for a in Counter(map(abs, labels)).values()), "parity")
        counts[key] = m
        rows += 1
        total += m * Q(c)
    return total, rows, sum(counts.values())


def report(order):
    total, n, m = coefficient(order)
    print("degree", order, "words", n, "embeddings", m)
    print("total negative energy coefficient", total)
    print("per face", total / 54)
    print("total enclosed at 1e-24", total * 10**24 // 1, -(-total * 10**24 // 1))


if __name__ == "__main__":
    report(15)
