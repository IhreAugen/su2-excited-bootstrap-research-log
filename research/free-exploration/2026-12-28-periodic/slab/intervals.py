"""Second pass. Direct exponential of the log overlaps, antidiagonal kinetic
and magnetic systems, exact interval polynomials and a 448-bit heat calculation.
The two-box condition here is multiplied through by the time 3T/2.
"""

from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import json
import gzip
import sys
from flint import arb, ctx, fmpq as Q, fmpq_poly as P

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / j) for j in ("overlap", "thin", "ratios")]
from alternate import data, form, exact, verify, sign  # noqa: E402
from inputs import generate  # noqa: E402
from audit import control  # noqa: E402

ctx.prec = 448
x = P([0, 1])


def large():
    # Reassemble L=3 directly from archived connected coefficients.
    folder = HERE.parent / "overlap"
    with TemporaryDirectory() as d:
        work = Path(d)
        generate(work, 13)
        (work / "marginals.out").write_bytes(
            gzip.decompress((folder / "coefficients.txt.gz").read_bytes())
        )
        (work / "gram.csv").write_bytes((folder / "gram.csv").read_bytes())
        return data(work, 13, 3)


def slab(weights, raw, n):
    log = [P([]) for _ in range(n + 1)]
    p = [Q(0) for _ in log]
    for step, (a, s) in enumerate(zip(csv.DictReader(weights), raw, strict=True)):
        idx, energy, *g = s.split()
        t = int(a["n"])
        mult = int(a["multiplicity"])
        verify(int(idx) == step == int(a["id"]) and len(g) == t // 2, "connected coefficient")
        p[t] += mult * Q(energy)
        for j, w in enumerate(g, 1):
            log[t] += mult * Q(w) * (x**j + (x ** (t - j) if t - j != j else 0))
    # Ordinary powers divided by factorials on each antidiagonal.
    power = [P([1])] + [P([]) for _ in range(n)]
    z = power.copy()
    for k in range(1, n // 2 + 1):
        power = [sum((power[i] * log[d - i] for i in range(d + 1)), P([])) / k for d in range(n + 1)]
        z = [u + v for u, v in zip(z, power)]
    g = {(i, d - i): z[d][i] for d in range(n + 1) for i in range(d + 1)}
    h = {(0, 0): Q(0)}
    w = {}
    for d in range(n):
        # Sweep from i=d to i=0, using both adjacent wave equations.
        h[d + 1, 0] = Q(0)
        for i in range(d, -1, -1):
            j = d - i
            w[i, j] = h[i + 1, j] + sum(p[k] * g[i + 1 - k, j] for k in range(2, i + 2))
            h[i, j + 1] = w[i, j] - sum(p[k] * g[i, j + 1 - k] for k in range(2, j + 2))
        verify(w[0, d] == p[d + 1] and h[0, d + 1] == 0, "sweep")
    verify(all(h[j, i] == v for (i, j), v in h.items()), "kinetic symmetry")
    return p, g, h, w


def matrix(M, u, v):
    return sum(a * b * M[i, j] for i, a in enumerate(u) for j, b in enumerate(v))


def test(small, big, R, k, pen, eps):
    p, N, H, W = small
    m = 2 * k + 2
    b = P(p[: m + 1]) + pen * x**m * (3 - 2 * x * x / (R * R))
    if k == 4:
        # Explicit powers, avoiding the parity rule of the first checker.
        v = [
            P([1]),
            x - Q(9, 100) * x**5,
            x**2 - Q(2, 5) * x**6,
            x**3 - Q(7, 25) * x**5,
            x**4 - Q(5, 4) * x**6,
        ]
    elif k == 5:
        v = [
            P([1]),
            x - Q(3, 50) * x**7,
            x**2 - Q(1, 20) * x**6,
            x**3 - Q(19, 100) * x**7,
            x**4 - Q(19, 100) * x**6,
            x**5 - Q(89, 100) * x**7,
        ]
    else:
        raise ValueError(k)
    value = form(H, v) + b * form(N, v) - x * form(W, v)
    y = v + [P([])]
    z = [b * a for a in y]
    for j, a in enumerate(v):
        y[j + 1] -= x * a
        for i in range(2, j + 2):
            z[j + 1 - i] -= p[i] * x * a
    y[0] = z[0] = P([])
    R0 = max(R, Q(2, 5))
    t = Q(29, 25) - 2 * R0
    c = 6 * (1 - 4 * R0 / 3 - t) - 72 * Q(797, 12500) * R0 + Q(223, 50) * R0**2 - Q(3, 20)
    verify(t > 0 and 3 * t + c > 0, "neutral")
    # Variational inverse. Substitute Y/t in the supremum; bound the remaining source in L^2.
    u = [a / t for a in y]
    linear = matrix(H, u, y) + matrix(N, u, z)
    source = [a - c * b0 for a, b0 in zip(z, u)]
    dual = 2 * linear - t * form(H, u) - c * form(N, u) + form(N, source) / (3 * t + c)
    _, g, h, w = big
    xi = [x**i for i in range(4)] + [x**4 - x**8 / 10, x**5 - Q(9, 25) * x**7, x**6 - Q(43, 100) * x**8]
    nn = form(g, xi)
    B = x * form(w, xi) - form(h, xi)
    return [
        sign(b - Q(223, 50) * x**2, R, "floor", 2),
        sign(value - dual, R, "dual", m),
        sign(nn, R, "norm"),
        sign(B, R, "trial", 2),
        sign(2 * B + (2 * eps - 3 * b) * nn, R, "deviation"),
    ]


def bound(R, T, eps):
    V = max(R, Q(2, 5))

    # Evaluate the time-error budget directly, keeping the logarithm.
    def level(r):
        return Q(26, 5) - Q(7) * r - 72 * Q(797, 12500) * r + Q(223, 50) * r**2

    start = Q(2, 5)
    b = Q(223, 50) * start**2
    mu = min(level(V), level(start) - (level(start) + b - Q(3, 2)) ** 2 / (4 * b))
    k = 1 - Q(4, 3) * V
    z = arb(-Q(3, 4) * k * T).exp()
    counts = (9, 12, 99, 288, 1185, 6048, 24669, 108348)
    rho = sum(c0 * z**n for n, c0 in enumerate(counts, 2)) + 108 * z * (5 * z) ** 9 / (1 - 5 * z)
    verify(z < Q(1, 5) and rho < 1, "walk tail")
    # First crossing of total occupation seven by an ordered sequence of circuits.
    short = (1, 0, 9, 12, 180, 504, 3840)
    excess = arb(0)
    for j, a in enumerate(short):
        excess += a * z**j * (rho - sum(c0 * z**n for n, c0 in enumerate(counts, 2) if n + j <= 6))
    high = 93 + excess / ((1 - rho) * z**7)
    raw = 2370 * arb(-mu * T).exp() + high * arb(-(level(V) + Q(1, 20)) * T).exp()
    return arb(9) / 4 * (raw.log1p() + Q(2, 3) * T * eps)


def verify_rows(values, entries):
    paths = json.loads((HERE.parent / "thin" / "paths.json").read_text())
    big = large()
    print("R subdivisions S_ceil_x1e12 periods gap")
    for item in entries:
        R, pen, eps, T, cap, gap = map(
            exact, [item[key] for key in ("R", "loss", "eps", "T", "cap", "gap")]
        )
        verify(Q(0) < R <= Q(57, 100) and min(pen, eps, T, cap, gap) > 0, "input")
        ranges = test(values, big, R, int(item["k"]), pen, eps)
        cost = bound(R, T, eps)
        verify(cost < cap, "threshold")
        (path,) = [p for p in paths if exact(p["cap"]) == cap]
        n = control(path)
        verify(T * gap <= exact(path["gap"]), "gap")
        print(R, *ranges, (10**12 * cost).ceil().unique_fmpz(), n, gap)
    print(ctx.prec, "bits PASS")


if __name__ == "__main__":
    with (HERE / "weights.csv").open() as f, gzip.open(HERE / "eleven.txt.gz", "rt") as g:
        values = slab(f, g, 11)
    p, G, H, W = values
    v = [x**i for i in range(5)]
    print(
        "Rayleigh floor",
        sign(x * form(W, v) - form(H, v) - Q(223, 50) * x**2 * form(G, v), Q(57, 100), "pedestal", 2),
    )
    with (HERE / "entries.csv").open() as f:
        verify_rows(values, csv.DictReader(f))
