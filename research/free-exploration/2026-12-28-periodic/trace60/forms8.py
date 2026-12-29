"""Rational trial forms. All polynomial coefficients refer to a finite-dimensional test."""

from collections import defaultdict
from functools import cache
from math import comb
import json
import sys
from pathlib import Path

from caps8 import D, Q, need, LOWER, spec, tail, magnetic, interpolation

sys.path.insert(0, str(D / "twist"))
from pressure import r, Poly, mon, bilinear, trial as witness, SHAPE
from pressure import signed  # noqa: E402


def inputs(n, sign):
    need(n == 7, "degree")
    return signed(sign)


def diagonal(path, q):
    R, left, beta, lift, cap, shape, _ = spec(path)
    need(q >= 12 and not q % 2 and (q in shape or q > 62), "neutral energy", q)
    s = shape.get(q, tail(R, q)) + lift
    d = Q(q, 4) + cap * R**2 + magnetic(R, q) - s
    need(s > beta * d > 0, "inverse pivot", q)
    return s, d, s - beta * d


def translated(p, a, b):
    """Bernstein coefficients of p on the closed segment [a,b]."""
    n = len(p) - 1
    shift = Poly(
        [sum(p[k] * comb(k, j) * a ** (k - j) for k in range(j, n + 1)) for j in range(n + 1)]
    )
    return shift.bernstein(b - a)


@cache
def trial(path):
    data = json.loads(path.with_name("trials" + path.name).read_bytes())
    n = data["degree"]
    need(n >= 2 and len(data["vB"]) == n + 1 and data["vB"][0] == 10**8, "cube trial")
    need(all(len(data[k]) == 3 for k in ("offset_1e9", "delta_1e9", "vA", "uA")), "three signs")
    need(
        all(
            len(a) == n and a[0] == 10**8 and len(u) == n
            for a, u in zip(data["vA"], data["uA"], strict=True)
        ),
        "short trials",
    )
    return data


def load_data(path, sign):
    return inputs(trial(path)["degree"], sign)


def trial_columns(path, sign):
    R = spec(path)[0]
    data = trial(path)
    n = data["degree"]

    def extend(row, start, power):
        ans = []
        for i, c in enumerate(row, start):
            base = mon(i) if start == 0 else Poly(0)
            j = power + (power - i) % 2
            ans.append(base + mon(j) * ((Q(c, 10**8) - base(R)) / R**j))
        return ans

    return (
        extend(data["vA"][sign], 0, n) + [Poly(0)],
        [Poly(0)] + extend(data["uA"][sign], 1, n),
        extend(data["vB"], 0, n + 1),
    )


def polynomials(path, sign):
    R, L, beta, lift, cap, *_ = spec(path)
    data = trial(path)
    n = data["degree"]
    (p, N, H, W), layers, (_, Nb, Hb, Wb) = load_data(path, sign)
    need(len(p) == 2 * n + 2, "orders")
    v, u, a = trial_columns(path, sign)
    b = Poly(p) + Q(data["offset_1e9"][sign], 10**9)
    eps = Q(data["delta_1e9"][sign], 10**9)
    alpha = beta / (1 + beta)
    z = [Poly(0)] + [
        b * v[i] - r * sum(p[j + 1 - i] * v[j] for j in range(i + 1, n)) for i in range(1, n + 1)
    ]
    y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, n + 1)]

    def form(t):
        return bilinear(H, t, t) - r * bilinear(W, t, t) + b * bilinear(N, t, t)

    # Collect coefficients of the three vectors z, y, u in the inverse form.
    cols = (z, y, u)
    blocks = {(i, j): defaultdict(Q) for i in range(3) for j in range(i, 3)}
    for (i, j, q), w in layers.items():
        if not q or not w:
            continue
        s, d, h = diagonal(path, q)
        coeffs = (1, Q(q, 4), beta * d)
        for (jcol, k), M in blocks.items():
            M[i, j] += w * coeffs[jcol] * coeffs[k] / h
        blocks[2, 2][i, j] += w * (alpha * s + beta * d)
    residue = (
        form(v)
        + alpha * form(u)
        - sum(
            (1 + (jcol != k)) * bilinear(M, cols[jcol], cols[k]) for (jcol, k), M in blocks.items()
        )
    )
    m = bilinear(Nb, a, a)
    gain = r * bilinear(Wb, a, a) - bilinear(Hb, a, a) - (Q(3, 2) * b - eps) * m
    return b - LOWER * r * r - lift, cap * r * r - b, residue, m, gain


def check(path):
    interpolation(path)
    R, L, *_ = spec(path)
    for sign in range(3):
        shift = Q(json.loads(path.read_bytes())["shift"])
        need(shift >= 0, "thermal shift")
        (_, N, h, w), _, _ = load_data(path, sign)
        ref = witness(7, SHAPE)
        witness_form = (
            r * bilinear(w, ref, ref)
            - bilinear(h, ref, ref)
            - (LOWER * r * r + shift) * bilinear(N, ref, ref)
        )
        lower = min(translated(witness_form, L, R))
        margin = [min(translated(u, L, R)) for u in polynomials(path, sign)]
        print(R, sign, *[c * 10**12 // 1 for c in [lower, *margin]], flush=True)
        need(min(lower, *margin) > 0, "Bernstein", sign)


if __name__ == "__main__":
    print("R twist signed_floor bmin bmax dual cube_norm difference (floor x1e12)")
    for name in sys.argv[1:]:
        check(Path(name))
