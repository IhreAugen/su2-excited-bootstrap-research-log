"""Second reconstruction with exact univariate polynomial arithmetic (python-flint)."""

from functools import cache
from pathlib import Path
from itertools import chain
from math import factorial
import csv
import gzip
import lzma
import sys
from flint import fmpq_poly as P

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "filters"))
from secondary import (  # noqa: E402
    short_data,
    large_box,
    heat_series,
    tail37,
    rates,
    Q,
    x,
    form,
    arb,
    verify,
    sign,
    exact,
    route,
    SHIFT,
)
from columns import streams  # noqa: E402


def recover(A):
    ext = HERE.parent / "longer"
    _, N, H, _ = A
    w, r = streams()
    logs = {}
    with (
        lzma.open(HERE / "seven.xz", "rt") as raw,
        (ext / "weights14.csv").open() as f,
        gzip.open(ext / "pressure14.txt.gz", "rt") as g,
    ):
        weights = chain(csv.DictReader(w), csv.DictReader(f))
        for idx, (entry, line, row) in enumerate(zip(raw, chain(r, g), weights, strict=True)):
            ident, p, *overlap = line.split()
            key, *fields = entry.split()
            n = int(row["n"])
            m = int(row["multiplicity"])
            verify(str(idx) == row["id"] == ident == key and 2 <= n <= 14 and m > 0, "sequence")
            v = {a: P([]) for a in range(max(1, n - 7), n // 2 + 1)}
            for field in fields:
                a, e, c = field.split(":")
                i, q = int(a), int(e)
                verify(12 <= q <= 4 * i * (i + 2) and not v[i][q] and Q(c) != 0, "coefficient")
                v[i][q] = Q(c)
            for i, u in v.items():
                verify(n == 14 or u(1) == Q(overlap[i - 1]), "ungraded")
                verify(u.derivative()(1) == 4 * Q(p), "pressure")
                for ij in {(i, n - i), (n - i, i)}:
                    logs[ij] = logs.get(ij, P([])) + m * u
    check = {}
    with (HERE / "moments.txt").open() as f:
        for line in f:
            a, b, e, c = line.split()
            i, j, q = int(a), int(b), int(e)
            verify(i <= j and (i, j, q) not in check, "cache")
            check[i, j, q] = Q(c)
    total = {
        (i, j, q): c for (i, j), v in logs.items() if i <= j for q, c in enumerate(v.coeffs()) if c
    }
    verify(check == total, "moments")
    power = {(0, 0): P([1])}
    z = power.copy()
    for degree in range(1, 8):
        result = {}
        for (i, j), a in logs.items():
            for (u, v), b in power.items():
                key = i + u, j + v
                if max(key) <= 7:
                    result[key] = result.get(key, P([])) + a * b
        power = result
        for ij, c in power.items():
            z[ij] = z.get(ij, P([])) + c / factorial(degree)
    layers = {}
    for i in range(8):
        for j in range(8):
            poly = z.get((i, j), P([]))
            if i == j == 7:
                verify(poly(1) >= N[i, j], "norm estimate")
            else:
                verify(poly(1) == N[i, j], "norm")
            verify(poly.derivative()(1) == 4 * H[i, j], "electric")
            for e, c in enumerate(poly.coeffs()):
                if c:
                    layers.setdefault(e, {})[i, j] = c
    print("moments layers terms", len(check), len(layers), sum(map(len, layers.values())), flush=True)
    return layers


def heat(R, T):
    beta, _ = rates(R)
    _, _, m, _ = heat_series()
    total = tail37(R, T)
    # Raise the last floor in two successive segments of the ordered spectrum.
    with (HERE.parent / "filters" / "census.txt").open() as f:
        entries = [tuple(map(int, line.split())) for line in f]
    floor = beta[-1]
    y = max(Q(23, 40), R)
    slope = (Q(37, 4) + Q(263061, 50000)) * Q(10, 9)
    verify(slope > 2 * SHIFT * y, "monotone")
    for bound, cost in [(24, Q(19, 200)), (27, Q(7, 500))]:
        count = sum(d for _, q, _, _, d in entries if q > bound)
        verify(0 < count <= m[-1], "multiplicity")
        new = max(floor, Q(37, 4) - slope * y + SHIFT * y * y - cost)
        total += count * ((-arb(T * new)).exp() - (-arb(T * floor)).exp())
        floor = new
    return total


def cells(A, B, layers, R, loss, eps, *, electric=None):
    p, N, H, W = A
    t = rates(R)[1] if electric is None else None
    b = P(p[:15]) + loss * x**14 * (4 - 3 * x * x / R**2)
    v = [
        P([1]),
        x - 119 * x**7 / 20000,
        x**2 - 11 * x**8 / 800,
        x**3 - 517 * x**7 / 50000,
        x**4 - 6539 * x**8 / 100000,
        x**5 - 319 * x**7 / 2500,
        x**6 - 59977 * x**8 / 100000,
    ]
    U = [
        P([1]),
        x - 7 * x**9 / 10000,
        x**2 - x**8 / 1000,
        x**3 - x**9 / 1000,
        x**4 + 53 * x**8 / 10000,
        x**5 - 87 * x**9 / 5000,
        x**6 - 171 * x**8 / 2500,
        x**7 - 149 * x**9 / 400,
    ]
    f = form(H, v) + b * form(N, v) - x * form(W, v)
    add = [P([]) for _ in range(8)]
    for j, c in enumerate(v):
        for i in range(2, j + 2):
            add[j + 1 - i] += x * c * p[i]
    for q, gram in layers.items():
        if not q:
            continue
        h = Q(q, 4)
        s = (t * q + Q(61, 250) * max(q - 37, 0)) / 4 if electric is None else electric(R, q)
        vec = [(h + b) * a - d for a, d in zip(v + [P([])], add, strict=True)]
        for j, c in enumerate(v):
            vec[j + 1] -= x * c * h
        verify(not any(i * j == 0 for i, j in gram) and s > 0, "sector")
        f -= sum(vec[i] * vec[j] * a for (i, j), a in gram.items()) / s
    _, S, K, C = B
    norm = form(S, U)
    e = form(K, U) - x * form(C, U)
    return [
        sign(b - Q(223, 50) * x**2, R, "floor", 2),
        sign(Q(227, 50) * x**2 - b, R, "cap", 2),
        sign(f, R, "Schur", 14),
        sign(norm, R, "norm"),
        sign(-e, R, "trial", 2),
        sign((2 * eps - 3 * b) * norm - 2 * e, R, "bias"),
    ]


def run():
    import json

    book = json.loads((HERE.parent / "separate" / "paths.json").read_text())

    @cache
    def period(s):
        (path,) = [p for p in book if exact(p["budget"]) == s]
        return exact(path["gap"]), route(path)

    A, B = short_data(), large_box()
    layers = recover(A)
    print("R T cells delta_ceil_1e12 periods gap")
    with (HERE / "table.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, y, e, s, g = map(exact, line)
            verify(min(T, y, e) > 0, "signs")
            n = cells(A, B, layers, R, y, e)
            d = arb(T * e) + 3 * heat(R, T) / 2
            if s > 0:
                h, tests = period(s)
                verify(0 < g * T <= h and d < s, "budget")
            else:
                tests = 0
                verify(s == g == 0 and d > max(exact(p["budget"]) for p in book), "rejected")
            print(R, T, *n, (d * 10**12).ceil().unique_fmpz(), tests, g, flush=True)


if __name__ == "__main__":
    run()
