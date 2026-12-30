"""Rationally isolated Haar nodes and upper coefficients for a 16-site cover."""

from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import ceil, prod, cos, pi
from tempfile import TemporaryDirectory
import subprocess
import os
import shlex
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z))
from cube_trace import build, orbits
from ring_exact import demand, errors, SCALE_RING, sumprod
from phase import enclose

GRID = 10**14
UNIT = 1 << 32
COEF = 1 << 60
PAIRS = ("AA", "TA", "BB", "BA", "AB", "TB")
SPECS = [(42, 205, 161876, 18871)]


def nodes(n, L):
    demand(2 * n - 1 >= 3 * L and L <= 8, "exactness")

    def chain(x, k):
        a, b = 1, x
        s = [1, x]
        for _ in range(2, k + 1):
            a, b = b, x * b - GRID**2 * a
            s.append(b)
        return s

    v = []
    w = []
    prev = 2 * GRID
    for j in range(n):
        x = round(2 * GRID * cos(pi * (j + 1) / (n + 1)))
        demand(-2 * GRID < x - 2 < x + 2 < prev, "disjoint")
        prev = x - 2
        demand(chain(x - 2, n)[-1] * chain(x + 2, n)[-1] < 0, "root")
        v.append(
            [GRID] + [z // GRID ** (i - 1) for i, z in enumerate(chain(x, L)) if i]
        )
        w.append(
            ceil(
                Q(UNIT * (4 * GRID**2 - max(0, abs(x) - 2) ** 2), 2 * (n + 1) * GRID**2)
            )
        )
    demand(w == w[::-1] and sum(w) >= UNIT, "mass")
    return v, w


def basis(raw, t, a, d, L):
    demand(t >= Q("1.5") and exp_two(t) > 8, "common tail")
    tail = errors(t)
    rem = [tail / a, tail / d]
    data = [{}, {}]
    for line in raw.splitlines():
        *k, dim, la, lb, lc, A, B, P = map(int, line.split())
        for y in orbits(tuple(k)):
            for i, x in enumerate((Q(A + P, 2 * SCALE_RING) / a, Q(B, SCALE_RING) / d)):
                if max(y) > L:
                    rem[i] += prod(m + 1 for m in y) * x
                else:
                    data[i][y] = ceil(COEF * x)
    c = (0,) * 4
    for h, x in zip(data, rem, strict=True):
        h[c] += ceil(COEF * x)
    H, V = data
    upper = {k: max(x, V[k]) for k, x in H.items()}
    proj = {k: x for k, x in H.items() if (k[0] + k[3]) % 2 == 0}
    print("constant inflation ceil x1e12", *(ceil(10**12 * x) for x in rem))
    return dict(A=H, B=upper, T=proj)


def exp_two(t):
    return sum((2 * t) ** n / d for n, d in enumerate((1, 1, 2, 6)))


def sample(data, chars):
    m = len(chars[0])
    v = [data.get(h, 0) for h in product(range(m), repeat=4)]
    for j in range(4):
        u = []
        r = len(v) // m
        for x in range(r):
            col = v[x::r]
            u.extend(sumprod(col, row) for row in chars)
        v = u
    demand((GRID + 241) ** 4 - GRID**4 <= 1000 * GRID**3, "node slack")
    pad = 1000 * GRID**3 * sum(prod(i + 1 for i in k) * x for k, x in data.items())
    den = COEF * GRID**4
    n = len(chars)
    # Encode (x,y,z,t) in row (x,y), column (t,z).
    ret = [
        -(-(abs(v[((x * n + y) * n + z) * n + t]) + pad) * UNIT // den)
        for x, y, t, z in product(range(n), repeat=4)
    ]

    # Only the subgroup preserving the projected pair of corners may be used.
    def index(a, b, c, d):
        return ((a * n + b) * n + c) * n + d

    for x, y, t, z in product(range(n), repeat=4):
        keys = [(x, y, t, z), (t, z, x, y), (y, x, z, t), (z, t, y, x)]
        ids = [index(*k) for k in keys]
        ids.extend([n**4 - 1 - i for i in ids])
        h = max(ret[i] for i in ids)
        for i in ids:
            ret[i] = h
    print("sample peak (ceiling)", ceil(Q(max(ret), UNIT)))
    demand(max(ret) < 32 * UNIT, "sample range")
    return ret


def checked(binary, weight, v, pair):
    sides, caps = (v[k] for k in pair)
    raw = [str(len(weight)), " ".join(map(str, weight))]
    raw.extend(f"{a} {b}" for a, b in zip(sides, caps, strict=True))
    numbers = subprocess.check_output([binary], text=True, input="\n".join(raw) + "\n")
    groups, val = map(int, numbers.split())
    bound = Q(val, UNIT)
    print(pair, groups, val, ceil(10**9 * bound), flush=True)
    return bound


def run(points=SPECS, n=10, L=6):
    chars, weight = nodes(n, L)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "contract"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                HERE / "pairs.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        ring = build(tmp, "ring_fixed")
        for k, x, b, c in points:
            y = x * 1000 - 190 * (10 * k - x)
            t = Q(x, 100)
            demand(0 < y < 1000 * x and y * y <= 3 * 10**10, "tilt")
            print("time x10", k, "t x100", x, "N", n, "L", L)
            raw = subprocess.check_output(
                [ring, str(x * 1000), str(y), "--two"], text=True
            )
            file = Z / "response" / f"case{k}.txt"
            enclose(raw, file.read_text(), Q(1, 2), 1)
            coeff = basis(raw, t, Q(b, 100000), Q(c, 100000), L)
            v = {name: sample(seq, chars) for name, seq in coeff.items()}
            print("patch orbit_count numerator/2^32 upper_x1e9")
            bounds = {pair: checked(exe, weight, v, pair) for pair in PAIRS}
            demand(min(bounds.values()) > 0, "bounds")
    print("PASS six 16-site contractions")


if __name__ == "__main__":
    run()
