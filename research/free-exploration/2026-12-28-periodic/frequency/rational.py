"""Univariate exact rational functions for the winding insertions at nonzero frequency."""

from collections import Counter, defaultdict
from functools import cache
import json
import lzma
import hashlib
from pathlib import Path
from flint import fmpq_poly as P, fmpq as Q
from gaps import reduced, guard

X = P([0, 1])
ONE = P([1])


def exact(poly, d):
    q, r = divmod(poly, d)
    if r:
        raise ArithmeticError("division")
    return q


def cut(n, d):
    if not d:
        raise ZeroDivisionError()
    if not n:
        return P(), ONE
    g = n.gcd(d)
    c = d.leading_coefficient()
    return exact(n, g) / c, exact(d, g) / c


def sumrat(terms):
    current = list(terms)
    if not current:
        return P(), ONE
    while len(current) > 1:
        nxt = []
        for (n, d), (m, e) in zip(current[::2], current[1::2]):
            g = d.gcd(e)
            left = exact(d, g)
            t = exact(e, g)
            nxt.append(cut(n * t + m * left, d * t))
        if len(current) % 2:
            nxt.append(current[-1])
        current = nxt
    return current[0]


def together(rows):
    den = ONE
    for n, d in rows.values():
        den *= exact(d, d.gcd(den))
    # All modes now over a common denominator
    return {p: n * exact(den, d) for p, (n, d) in rows.items() if n}, den


SCALES = ((3, Q(9, 16)), (7, Q(3, 16)))


def step(v):
    """Apply K. A mode (b,i) is exp(-(b+i*X)u/2), with X a formal variable."""
    data, initial = v
    coeff = defaultdict(list)
    for (b, i), n in data.items():
        z = b + i * X
        for j, c in SCALES:
            q = z + j
            a = n * (4 * c)
            d = ((6 + z) ** 2 - X**2) * (q**2 - X**2)
            coeff[b + j, i].append((a, d))
            for sig in (1, -1):
                coeff[0, sig].append((-a * (X + sig * q), d * 2 * X))
    vals, d = together({k: sumrat(v) for k, v in coeff.items()})
    return vals, d * initial


def pairing(v, w, adj=False):
    """Bilinear product in dmu. For adj=True include a factor g in the integral."""
    rows = []
    for (b, i), n in v[0].items():
        for (c, j), m in w[0].items():
            z = (6 + b + c + (i + j) * X) / 2
            if not adj:
                rows.append(((b, i), m, ONE, 4 * z))
            else:
                # g(u)=sum_k c/(36 d^2)(exp(-du)-1+du).
                # Integral against exp(-z u) gives d^2/((z+d)z^2).
                for k, t in SCALES:
                    rows.append(((b, i), m, t, 144 * z * z * (z + Q(k, 2))))
    r, d = fold(rows, v[0])
    return cut(r, d * v[1] * w[1])


@cache
def basis(powers, b, k):
    """Share a denominator for all needed powers of 4/(s+b+kX) on one gap."""
    cols = {}
    den = ONE
    for s, m in powers:
        p = s + b + k * X
        den *= p**m
        for j in range(1, m + 1):
            cols[s, j - 1] = p**j
    return {key: exact(den, d) * 4 ** (key[1] + 1) for key, d in cols.items()}, den


def prepare(data):
    for word, items in data.items():
        if word[0] != "I":
            continue
        rates = []
        for choices in zip(*items):
            mx = Counter()
            for r, j in choices:
                mx[r] = max(mx[r], j + 1)
            rates.append(tuple(sorted(mx.items())))
        table = [(a, b, c, Q(d.numerator, 4 * d.denominator)) for (a, b, c), d in items.items()]
        yield word, rates, table


def trial_form(v, data):
    """Contract the three independent gap variables on each external ordering."""
    rows = []
    for word, rates, table in prepare(data):
        for (p, i), n in v[0].items():
            for (q, j), m in v[0].items():
                z = [
                    (6 + 2 * p, 2 * (i + 1)),
                    (0, 4) if word == "IIJJ" else (12 + 2 * (p + q), 2 * (i + j)),
                    (6 + 2 * q, 2 * (j + 1)) if word[-1] == "J" else (6 + 2 * p, 2 * (i - 1)),
                ]
                ((a, d), (b, e), (c, f)) = [basis(k, x, y) for k, (x, y) in zip(rates, z)]
                val = sum(a[u] * b[t] * c[h] * coef for u, t, h, coef in table)
                if val:
                    rows.append(((p, i), m, val, d * e * f))
    s, d = fold(rows, v[0])
    # The chambers with the other interval first give the reversed frequency.
    neg = -X
    return cut(s * d(neg) + s(neg) * d, d * d(neg) * v[1] * v[1])


def even(z):
    """Check parity after exact cancellation. Substitute X^2=-z."""
    n, d = cut(*z)
    if not d[0]:
        raise ArithmeticError("pole")

    def change(p):
        if any(p[i] for i in range(1, len(p), 2)):
            raise ArithmeticError("odd")
        return P([v * (-1) ** j / d[0] for j, v in enumerate(list(p)[::2])])

    return change(n), change(d)


# Rational trial shifts for (9+w^2)K_w. Only the verified residual is used.
OFFSETS = (
    (946236000, 103781738, -162284, 4439),
    (285215000, 31121721, -61827, 2311),
    (114411000, 12595993, -13341, 1476),
)


def trial(k):
    """Use k-4 ordinary powers and four shifted powers with cleared denominators."""
    guard(k >= 4, "trial degree")
    v = {(0, 0): ONE}, ONE
    z = -(X**2)
    for j in range(k):
        a, b = step(v)
        if j >= k - 4:
            s, t, u, h = OFFSETS[max(0, j - k + 3)]
            num = s + t * z + u * z * z
            den = (100000 + h * z) * (9 + z) * 10**6
            ratio = exact(b, v[1])
            a = {p: val * den for p, val in a.items()}
            for p, val in v[0].items():
                a[p] = a.get(p, P()) - val * num * ratio
        v = a, b
    return v


def combine_fold(rows):
    """Add rational functions pairwise, sharing polynomial denominator factors."""
    current = rows
    while len(current) > 1:
        nxt = []
        for (n, d), (m, e) in zip(current[::2], current[1::2]):
            if d == e:
                nxt.append((n + m, d))
            else:
                g = d.gcd(e)
                left = exact(d, g)
                t = exact(e, g)
                nxt.append((n * t + m * left, d * t))
        if len(current) % 2:
            nxt.append(current[-1])
        current = nxt
    return current[0]


def fold(rows, weights):
    """Delay multiplication by the left trial mode to the end of the inner sum."""
    out = defaultdict(list)
    for k, m, n, d in rows:
        out[k].append((m, n, d))
    final = []
    for k, r in out.items():
        pieces = []
        for m, n, d in r:
            t = d.leading_coefficient()
            pieces.append(((m * n) / t, d / t))
        a, b = combine_fold(pieces)
        final.append((a * weights[k], b))
    return combine_fold(final)


def generate(k, dats):
    """Six exact scalar functions, with denominator equal to one at zero."""
    v = trial(k)
    print("modes", len(v[0]), "degree", v[1].degree(), flush=True)
    h = step(v)
    for name, fn in (
        ("U", lambda: pairing(v, v)),
        ("X", lambda: pairing(v, h)),
        ("Z", lambda: pairing(h, h)),
        ("G", lambda: pairing(h, h, True)),
        ("D", lambda: trial_form(v, dats[0])),
        ("C", lambda: trial_form(v, dats[1])),
    ):
        a, b = even(fn())
        guard(b[0] == 1 and min(b) > 0, name)
        print(name, "degrees", a.degree(), b.degree(), flush=True)
        yield name, (a, b)


def encode(table):
    return (
        json.dumps(
            {n: [[str(x) for x in p] for p in pair] for n, pair in table.items()}, separators=(",", ":")
        ).encode("ascii")
        + b"\n"
    )


def read_table(path):
    raw = Path(path).read_bytes()
    data = json.loads(lzma.decompress(raw) if Path(path).suffix == ".xz" else raw)
    guard(list(data) == list("UXZGDC"), "field names")
    return {name: tuple(P(list(map(Q, r))) for r in pair) for name, pair in data.items()}


def generate_file(output):
    data = [reduced(name) for name in ("self", "side")]
    table = dict(generate(6, data))
    raw = encode(table)
    print("rational functions SHA256", hashlib.sha256(raw).hexdigest(), flush=True)
    with Path(output).open("xb") as handle:
        handle.write(raw)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", help="new file path for the rational polynomial table")
    generate_file(parser.parse_args().output)
