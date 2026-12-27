"""Rebuild layer data from the serialized trial using Haar moments and occupancy counts.
No Jacobi iteration, character fusion routine or moment DP is imported.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil, comb, factorial, isqrt
from pathlib import Path
import json
import sys


def check(ok, name):
    if not ok:
        raise ValueError(name)


def add(*v):
    a = [F()] * max(map(len, v))
    for b in v:
        for i, x in enumerate(b):
            a[i] += x
    return a


def mul(a, b):
    c = [F()] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def scale(c, a):
    return [c * x for x in a]


def diff(a):
    return [i * x for i, x in enumerate(a) if i]


def integral(a):
    """Polynomial in Tr U = 2x, moments C_j."""
    return sum(v * F(comb(2 * j, j), 1 + j) for j, v in enumerate(a[::2]))


def fourier(a, chi):
    return [integral(mul(a, x)) for x in chi[: len(a)]]


def even_edges():
    """Count cuts by a spin layer transfer, then change from the cut enumerator to the cycle enumerator."""

    def internal(x):
        return (x ^ (((x << 1) & 15) + (x >> 3))).bit_count()

    row = Counter((x, x, internal(x)) for x in range(8))
    for _ in range(3):
        following = Counter()
        for (a, b, m), v in row.items():
            for c in range(16):
                following[a, c, m + (b ^ c).bit_count() + internal(c)] += v
        row = following
    cut = Counter()
    for (a, b, m), v in row.items():
        cut[m + (a ^ b).bit_count()] += v
    masks = {}
    for j in range(33):
        n = sum(
            v * sum((-1) ** i * comb(k, i) * comb(32 - k, j - i) for i in range(j + 1))
            for k, v in cut.items()
        )
        check(n >= 0 and n % 32768 == 0, "spin sum")
        if n:
            masks[j] = n // 32768
    check(sum(masks.values()) == 131072, "cycle dimension")
    return masks


def simple():
    """Enumerate closed walks with distinct sites including winding sectors."""
    counts = Counter()

    def walk(x, y, visited):
        for u, v in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
            p = u % 4, v % 4
            if p == (0, 0):
                if len(visited) >= 4:
                    counts[len(visited), u == v == 0] += 1
            elif p not in visited and len(visited) < 6:
                walk(u, v, visited | {p})

    walk(0, 0, {(0, 0)})
    return {k: v * 16 // (2 * k[0]) for k, v in counts.items()}


def moments(w, masks):
    """Evaluate full product derivatives then subtract total degree < 8 by multinomials."""
    r = 10**28
    b = [ceil(10**12 * u**2 * (isqrt(r * r // (i + 1)) + 1)) for i, u in enumerate(w)]
    e = [i * (i + 2) for i in range(len(w))]
    m = [[sum(b[i] * e[i] ** k for i in range(j, len(w), 2)) for k in range(3)] for j in range(2)]
    total = second = 0
    for j, v in masks.items():
        a = m[0][0] ** (32 - j) * m[1][0] ** j
        n = (32 - j, j)
        d = sum(F(count * m[p][1], m[p][0]) for p, count in enumerate(n))
        d2 = sum(count * (F(m[p][2], m[p][0]) - F(m[p][1], m[p][0]) ** 2) for p, count in enumerate(n))
        total += v * a
        second += v * a * (d * d + d2)
    for size in range(8):
        for arr in combinations_with_replacement(range(1, 8), size):
            if sum(arr) >= 8:
                continue
            odd = sum(i % 2 for i in arr)
            if odd not in masks:
                continue
            c = Counter(arr)
            c[0] = 32 - size
            q = masks[odd] * factorial(odd) * factorial(32 - odd)
            for i, x in c.items():
                q = q * b[i] ** x // factorial(x)
            total -= q
            second -= q * sum(e[i] for i in arr) ** 2
    return F(total, 10 ** (40 * 32)), F(second, 10 ** (40 * 32))


def read(path):
    data = json.loads(Path(path).read_text())
    check(data["basis"] == "chi_(n/2)" and data["grid"] == 10**22, "encoding")
    c = data["integers"]
    check(
        len(c) == 9 and all(type(k) is int and k > 0 for k in c) and c[0] == data["grid"],
        "normalization",
    )
    return [F(k, data["grid"]) for k in c]


def run(path):
    a = read(path)
    chi = [[1], [0, 1]]
    while len(chi) <= 32:
        chi.append(add([0] + chi[-1], scale(-1, chi[-2])))
    phi = add(*(scale(x, u) for x, u in zip(a, chi)))
    p = a[1] / 2
    # -Delta on a central function of s=Tr(U).
    local = add(mul([-4, 0, 1], diff(diff(phi))), mul([0, 3], diff(phi)), mul([p, F(-1, 2)], phi))
    residual = fourier(local, chi)
    lower = 1 - sum((i + 1) * x for i, x in enumerate(a) if i)
    check(lower > 0, "strict positivity")
    error = sum((i + 1) * abs(x) for i, x in enumerate(residual)) / lower
    check(error < F(401, 10**15), "local accuracy")
    k = mul(phi, phi)
    k = scale(1 / integral(k), k)
    w = fourier(k, chi)
    t = w[1] / 2
    for i, x in enumerate(w):
        check(0 <= x / (i + 1) <= t**i and i * (i + 2) * x / (i + 1) <= 3 * i * t**i, "Fourier decay")

    def collapse(k, n):
        return add(
            *(scale(x**n / F((i + 1) ** (n - 1)), chi[i]) for i, x in enumerate(fourier(k, chi)))
        )

    def torus(left, right):
        # Glue a disk weight and its complement, including a handle factor d^-2.
        return sum(
            x * y / F((i + 1) ** 2)
            for i, (x, y) in enumerate(zip(fourier(left, chi), fourier(right, chi)))
        )

    def norm(k):
        return torus(collapse(k, 8), collapse(k, 8))

    z = norm(k)
    norm2 = norm(mul(k, k)) / z**2
    adj = [0] + k
    diag = torus([0] + adj, collapse(k, 15)) / z
    off = torus(collapse(adj, 2), collapse(k, 14)) / z
    mu = [torus([0] + collapse(k, m), collapse(k, 16 - m)) / z for m in (1, 2)]
    masks = even_edges()
    short = simple()
    check(all(short[m, False] + short[m, True] == masks[m] for m in (4, 6)), "short cycles")
    q0, q2 = moments(w, masks)
    print("Catalan coefficients", len(w), "strict residual below 4.01e-13")
    print("simple cycles (length, contractible)", sorted(short.items()))
    print(
        "all masks",
        sum(masks.values()),
        "tail moments x 1e16 rounded up",
        ceil(10**16 * q0),
        ceil(10**16 * q2),
    )
    return (p, error), w, (norm2, diag, off, *mu), masks, (q0, q2)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("trial.json"))
