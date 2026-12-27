"""Exact time convolutions and weighted Hilbert-Schmidt norm certificates."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import prod, factorial as fac
from itertools import product
import sys
from pathlib import Path

sys.path.insert(1, str(Path(__file__).resolve().parent.parent / "defect"))
from chambers import active, chamber, guard  # noqa: E402


@cache
def split(poles):
    """convolution of exp(-r s/4) with poles in list. Keys (r,j) denote s^j/j!."""
    terms = Counter()
    for i, n in Counter(poles).items():
        vec = [Q(1)] + [Q()] * (n - 1)
        for r in poles:
            if i == r:
                continue
            a = Q(4, r - i)
            for j in range(n):
                vec[j] = a * (vec[j] - (vec[j - 1] if j else 0))
        for j, v in enumerate(reversed(vec)):
            if v:
                terms[i, j] = v
    return terms


def reduced(kind):
    """Integrate all events except the two pairs of marked endpoints."""
    out = defaultdict(Counter)
    for L, R, expr in chamber(kind):
        ports = sorted(L + R)
        order = "".join("I" if j in L else "J" for j in ports)
        a, b, c, d = ports
        for row, z in expr.items():
            coef = Q(z, 4) * prod(Q(4, r) for r in row[:a] + row[d:])
            k = tuple(
                r + 6 * (i + j)
                for r, i, j in zip(row, active(len(row) + 1, L), active(len(row) + 1, R))
            )
            sets = [tuple(sorted(k[x:y])) for x, y in zip(ports, ports[1:])]
            out[order][tuple(sets)] += coef
    result = {}
    for word, rows in out.items():
        total = Counter()
        for p, z in rows.items():
            if z:
                for (a, x), (b, y), (c, w) in product(*(split(k).items() for k in p)):
                    total[a, b, c] += x * y * w * z
        result[word] = {k: v for k, v in total.items() if v}
    return result


@cache
def integral(a, b, delta):
    i, j = a
    r, s = b
    guard(i + r > 4 * delta, "convergence")
    return fac(j + s) * Q(4, i + r - 4 * delta) ** (1 + j + s) / fac(j) / fac(s)


def weighted(rows, d):
    """HS norm squared bound, exp(d |x|) majorized separately on three charts."""
    out = Q()
    delta = [d / 2, 0, d / 2]
    for word, data in rows.items():
        if word[0] != "I":
            continue
        delta[1] = d if word[1] == "I" else 0
        for k, v in data.items():
            for other, w in data.items():
                if other > k:
                    continue
                out += (
                    v
                    * w
                    * (1 if other == k else 2)
                    * prod(integral(a, b, u) for a, b, u in zip(other, k, delta))
                )
    return out * 4 / d


def estimates():
    result = {}
    for name, bound in (("side", Q(13, 100000)), ("self", Q(477, 10**8))):
        rows = reduced(name)
        result[name] = rows
        guard(set(rows) == set(["IIJJ", "IJIJ", "IJJI", "JIIJ", "JIJI", "JJII"]), "orders")
        for word, entries in sorted(rows.items()):
            other = "".join("J" if j == "I" else "I" for j in word)
            guard(rows[other] == entries, ("swap", word))
            guard(rows[word[::-1]] == {k[::-1]: v for k, v in entries.items()}, ("reverse", word))
            print(name, word, len(entries))
        t = weighted(rows, Q(1))
        guard(0 < t < bound**2, ("HS", name))
        print(name, "HS bound squared", t, "<", bound, "squared", flush=True)
    return result


if __name__ == "__main__":
    estimates()
