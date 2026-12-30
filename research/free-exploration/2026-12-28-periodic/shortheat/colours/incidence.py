"""Independent GF(2) forest and face-first check; count images via dual walls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import gzip
from orbit import orbits, verts, dims

C = Path(__file__).resolve().parent


def require(x):
    if not x:
        raise ValueError("certificate")


def series():
    # Bernstein after removing the factor y^3. Use 12 terms rather than 16.
    for p, beta in ((F(4, 3), F(4, 9)), (F(8, 3), F(2, 9))):
        a = [F(1), p / 4, p * (3 * p - 2) / 64]
        r = 2 if p < 2 else p * p
        for i in range(3, 13):
            a.append(a[-1] * r / (4 * i * i))
        a[-1] /= 1 - 3 * r / F(4 * 13 * 13)
        b = [F(1)] + [
            (4**j * (1 - beta) + 4 * (1 + beta)) / (8 * factorial(j) ** 2)
            for j in range(1, 13)
        ]

        def mul(x, y):
            s = [F(0)] * (len(x) + len(y) - 1)
            for i in range(len(s)):
                for j in range(max(0, i + 1 - len(y)), min(i + 1, len(x))):
                    s[i] += x[j] * y[i - j]
            return s

        d = mul(mul(a, a), a)
        z = mul(b, b) if p > 2 else b
        require(d[:3] == z[:3])
        w = [
            (y - x) * 3**j
            for j, (x, y) in enumerate(
                zip(d[3:], z[3:] + [F(0)] * (len(d) - len(z)), strict=True)
            )
        ]
        n = len(w) - 1
        m = min(
            sum(w[i] * comb(j, i) / comb(n, i) for i in range(j + 1))
            for j in range(n + 1)
        )
        require(m > 0)
        print("Bernstein", p, m)


def covers():
    corners = sorted(
        (2 * i + x, 2 * j + y)
        for i, j in combinations(range(3), 2)
        for x in range(2)
        for y in range(2)
    )
    book = {}
    for row in (C / "trees.txt").read_text().splitlines():
        w, *m = row.split()
        p = {k: 0 for k in corners}
        require(len(m) == 8)
        for word in m:
            x = int(word, 16)
            require(0 <= x < 2**12)
            span = {0}
            for i, (a, b) in enumerate(corners):
                if x >> i & 1:
                    p[a, b] += 1
                    vec = (1 << a) + (1 << b)
                    require(vec not in span)
                    span.update({vec ^ u for u in span})
        require([p[t] for t in corners] == list(map(int, w)))
        book[w] = p
    return book


def plaquettes():
    data = []
    for v in verts:
        for d in range(3):
            a, b = [i for i in range(3) if i != d]
            corners = []
            for r in (0, 1):
                for t in (0, 1):
                    w = list(v)
                    w[a] = (w[a] + r) % dims[a]
                    w[b] = (w[b] + t) % dims[b]
                    corners.append((verts.index(tuple(w)), (2 * a + r, 2 * b + t)))
            data.append(corners)
    return data


def check():
    series()
    book = covers()
    faces = plaquettes()
    total = Counter()
    with gzip.open(C / "masks.gz", "rt") as raw:
        for (s, n), line in zip(orbits(), raw, strict=True):
            a, b, *z = line.split()
            require(int(a) == s and n == int(b))
            rank = {int(w): i for i, w in enumerate(z[::2])}
            require(set(rank) == set(range(18)))
            w = [book[y] for y in z[1::2]]
            E = Counter()
            x = F(0)
            planes = [0, 0]
            for i, f in enumerate(faces):
                corners = sorted((rank[j], pair) for j, pair in f)
                (h, p), *others = corners
                k = w[h][p]
                require(2 <= k <= 8 and all(w[m][p] == 2 for m, p in others))
                if s >> i & 1:
                    x += min(F(k, 2) - 1, F(k, 4))
                else:
                    E[k] += 1
                    planes[int(i % 3 == 0)] += dict(
                        zip(range(2, 9), (0, 8, 12, 14, 16, 17, 18))
                    )[k]
            if not s:
                require(planes == [480, 246])
            require((4 * x).denominator == 1)
            total[tuple(E[h] for h in range(2, 9)) + (int(4 * x),)] += n
    ref = {}
    for z in (C / "profile.txt").read_text().splitlines():
        *v, n = map(int, z.split())
        require(tuple(v) not in ref)
        ref[tuple(v)] = n
    require(total == ref and sum(total.values()) == 2**20)
    print("PASS rank, dual walls and", len(total), "weight profiles")


if __name__ == "__main__":
    check()
