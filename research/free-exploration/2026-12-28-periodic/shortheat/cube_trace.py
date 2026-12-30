"""Rigorous cube moments at 13 Haar nodes. Integer arithmetic in both
the axis transform and the antipodal contraction. Only cosines that pass
a rational isolating-interval test are used to locate the nodes.
"""

from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, pi, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shlex
import subprocess

from ring_exact import HERE, SCALE_RING, demand, dual, errors, exp_up, take
from tilt import PARAMETERS, upper_root
from sector_heat import caps, SHIFT, decay, shifts, census

N = 13
D = 8
GRID = 10**14
NODE = 1 << 22
MASS = 1 << 31
AUX = (
    [("base", 0, 150000, 150000, 142327)]
    + [
        ("tilted", u, x, y, c)
        for (u, x, y, _), c in zip(PARAMETERS, [5825, 3189, 563, 261, 51], strict=True)
    ]
    + [
        ("fitted", 5, 179000, 159740, 5767),
        ("fitted", 6, 181750, 156655, 3148),
        ("fitted", 13, 209500, 144070, 292),
        ("fitted", 16, 224000, 141440, 241),
    ]
)
try:
    from math import sumprod
except ImportError:

    def sumprod(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))


def polynomial(x):
    a, b = 1, x
    for j in range(2, N + 1):
        a, b = b, x * b - GRID**2 * a
    return b


def nodes():
    demand(3 * D <= 2 * N - 1, "exactness")
    last = 2 * GRID
    vectors = []
    wt = []
    for j in range(1, N + 1):
        x = round(2 * GRID * cos(pi * j / (N + 1)))
        lo, hi = x - 2, x + 2
        demand(
            -2 * GRID < lo < hi < last and polynomial(lo) * polynomial(hi) < 0,
            "root isolation",
        )
        last = lo
        chi = [GRID, x]
        # Compute GRID chi_k(x/GRID) from exact polynomials, with a final floor.
        p, q = 1, x
        for k in range(2, D + 1):
            p, q = q, x * q - GRID**2 * p
            chi.append(q // GRID ** (k - 1))
        vectors.append(chi)
        low_square = max(abs(x) - 2, 0) ** 2
        wt.append(ceil(Q(MASS * (4 * GRID**2 - low_square), 2 * (N + 1) * GRID**2)))
    demand(sum(wt) >= MASS, "weights")
    return vectors, wt


def orbits(t):
    return {k[i:] + k[:i] for k in (t, t[::-1]) for i in range(4)}


def transform(coeff, vectors):
    B = D + 1
    values = [coeff.get(k, 0) for k in product(range(B), repeat=4)]
    for i in range(4):
        cols = len(values) // B
        out = []
        for c in range(cols):
            z = values[c::cols]
            out.extend(sumprod(z, v) for v in vectors)
        values = out
    return values


def inputs(data, tail, *, paired=False):
    vectors, weights = nodes()
    err = []
    cube = []
    functions = []
    measures = [prod(w) for w in product(weights, repeat=4)]
    for kind in range(2):
        poly = {}
        mass = omitted = 0
        for labels, v in data.items():
            orbit = orbits(labels)
            total = prod(n + 1 for n in labels) * v[kind] * len(orbit)
            if max(labels) > D:
                omitted += total
            else:
                mass += total
                for key in orbit:
                    # The paired mode averages the two central signs on
                    # vertices 0 and 3. Retain the full error allowance.
                    if not paired or not kind or (key[0] + key[3]) % 2 == 0:
                        poly[key] = v[kind]
        # |chi'_k| <= k(k+1)(k+2)/6 on [-2,2]. Four factors with
        # grid error (2*120+1)/GRID enlarge the product by <=1000/GRID.
        demand((GRID + 241) ** 4 - GRID**4 <= 1000 * GRID**3, "point error")
        values = transform(poly, vectors)
        den = SCALE_RING * GRID**4
        pad = 1000 * mass * GRID**3
        y = [-(-NODE * (abs(x) + pad) // den) for x in values]
        demand(0 <= min(y) and max(y) < 1 << 30, "nodes")
        rem = tail + Q(omitted, SCALE_RING)
        w = Q(
            sum(m * p**3 for m, p in zip(measures, y, strict=True)), MASS**4 * NODE**3
        )
        cube.append(upper_root(w + 2 * rem**3, 3))
        err.append(rem)
        functions.append(y)
    raw = [str(N), " ".join(map(str, weights))]
    raw.extend(f"{x} {y}" for x, y in zip(*functions, strict=True))
    return cube, err, "\n".join(raw) + "\n"


def patterns():
    return [(p, h) for p in range(4) for h in range(4 - p)]


def integrate(binary, data, t):
    cc, dd, payload = inputs(data, errors(t))
    numbers = subprocess.check_output([binary], input=payload, text=True)
    print(
        "L3 ceil x1e9",
        *(ceil(c * 10**9) for c in cc),
        "error ceil x1e12",
        *(ceil(d * 10**12) for d in dd),
    )
    bounds = []
    for (p, h), v in zip(patterns(), map(int, numbers.split()), strict=True):
        k = 2 * p + h

        def calc(a, b):
            return a ** (6 - k) * b**k

        extra = calc(cc[0] + dd[0], cc[1] + dd[1]) - calc(*cc)
        demand(v >= 0 and extra > 0, "mixed")
        bounds.append(Q(v, 1 << 46) + extra)
    print("10 patterns ceil x1e9", *(ceil(u * 10**9) for u in bounds))
    return bounds


def build(tmp, filename):
    exe = Path(tmp) / filename
    cmd = [
        *shlex.split(os.getenv("CXX", "c++")),
        "-O3",
        "-std=c++17",
        "-Wall",
        "-Wextra",
        "-Werror",
        str(HERE / (filename + ".cpp")),
        "-o",
        str(exe),
    ]
    subprocess.run(cmd, check=True)
    return str(exe)


def value(bounds, count, u, t, z, cap, base=Q("1.5")):
    C, S = upper_root(bounds[0], 24), upper_root(bounds[-1], 24)
    ratios = []
    for (p, h), v in zip(patterns(), bounds, strict=True):
        k = 2 * p + h
        rat = v / (C ** (24 - 4 * k) * S ** (4 * k))
        demand(0 < rat <= 1, "moment cap")
        ratios.append(ceil(rat * 10**10))
    print("roots x1e12", int(C * 10**12), int(S * 10**12), "ratios ceil x1e10", *ratios)
    F = sum(n * C ** (54 - m) * S**m for m, n in count.items())
    demand(0 < z <= t, "times")
    if u:
        demand(t < u, "auxiliary")
        lam = (u - z) / (u - t)
        if lam == Q("1.06"):
            cost = 54 * Q(".09459")
        else:
            demand(lam == Q("1.023"), "pressure")
            cost = Q("4.469") * lam**2 - Q(1, 400)
        price = cost * (u - t) - Q("4.47") * u
    else:
        demand(t == z == base, "base")
        price = -Q("4.47") * t
    ans = F * exp_up(price)
    demand(ans < cap, "trace bound")
    print("upper ceil x1e6", ceil(ans * 10**6), "<", cap * 10**6, flush=True)
    return ans


def thermal(limit, rows, t=Q(3, 2)):
    table = [
        list(map(int, r.split()))
        for r in (HERE.parent / "trace60/flux60.txt").read_text().splitlines()
    ]
    for a, e, w, i, j in rows:
        T, E, M = Q(a), Q(e), 10**6 * w
        risk = limit * exp_up(-(T - t) * E)
        if a in ("5", "6"):
            demand(limit > Q("1e-5") * exp_up((T - t) * (E - Q(".01"))), "previous")
        p = T / t
        u, v = p.numerator, p.denominator
        cost = Q((u - v) ** (u - v) * v**v, u**u * M ** (u - v)) * limit**u
        demand(risk < Q("1e-5") and cost < Q("1e-5") ** v, ("thermal", a))
        for high, cut in [(1, i), (0, j)]:

            def count(q):
                return sum(n for b, _, f, n in table if b < q and f <= high)

            demand(count(cut - 1) < M <= count(cut), ("cut", a, high))
        print(
            "T",
            a,
            "energy",
            e,
            "ceil x1e12",
            ceil(risk * 10**12),
            "rank",
            M,
            "first q",
            i,
            j,
        )


def later(u, v, stops):
    shifts()
    census()
    for plus, goal, stop in zip(
        (False, True), [Q(".020"), Q(".003")], stops, strict=True
    ):
        times = []
        for j, d in enumerate(SHIFT):
            heads, b = caps(j, plus)

            def f(t, upper):
                w = v - sum(n * decay(u * g, not upper) for g, n in heads.items())
                demand(t >= u and w > 0, "budget")
                rest = w * decay((t - u) * b, upper)
                return (
                    sum(n * decay(t * g, upper) for g, n in heads.items()) + rest
                ) * decay(t * d, upper)

            a = next(t for t in range(u + 1, stop + 1) if f(t, True) < goal)
            demand(f(a - 1, False) > goal, "previous")
            times.append(a)
            print(
                "j plus first prev current common ceil x1e12",
                j,
                int(plus),
                a,
                *(ceil(10**12 * f(t, True)) for t in [a - 1, a, stop]),
            )
        demand(max(times) == stop, "last time")


def solve():
    count = dual()
    with TemporaryDirectory() as tmp:
        ring = build(tmp, "ring_fixed")
        cube = build(tmp, "cube_nodes")
        for label, u, x, y, cap in AUX:
            print("target", label, u, x, y, flush=True)
            ref = HERE / ("charge112.txt" if not u else f"{label}/{u}.txt")
            raw = subprocess.check_output([ring, str(x), str(y)], text=True)
            data = take(raw, ref.read_text())
            t, z = Q(x, 100000), Q(y, 100000)
            bounds = integrate(cube, data, t)
            ans = value(bounds, count, u, t, z, cap)
            if not u:
                demand(ans * exp_up(-Q("11.866")) < 1, "log")
    thermal(
        142327,
        [
            ("5", "6.68", 1337, 49, 52),
            ("5.25", "6.24", 710, 49, 49),
            ("5.5", "5.85", 409, 46, 49),
            ("5.75", "5.51", 251, 46, 48),
            ("5.85", "5.38", 210, 46, 46),
            ("6", "5.20", 164, 45, 46),
        ],
    )
    later(13, 292, [93, 99])
    print("PASS 10 cube patterns at each point, tails, times")


if __name__ == "__main__":
    solve()
