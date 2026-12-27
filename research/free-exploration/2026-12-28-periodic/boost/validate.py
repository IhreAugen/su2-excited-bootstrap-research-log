"""Second verification: bivariate Gram input by anti-diagonal inversion,
direct trial-vector action, power-interval signs, and Arb heat trace.
"""

from pathlib import Path
import argparse
import csv
import json
import sys
from flint import fmpq as Q, fmpq_poly as P, arb, ctx

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / j) for j in ("overlap", "ratios")]
from alternate import data, sign, exact, verify, form  # noqa: E402
from interval import audit  # noqa: E402

ctx.prec = 416
x = P([0, 1])


def plus_matrix(u, g, v):
    return sum(u[i] * v[j] * g[i, j] for i in range(len(u)) for j in range(len(v)))


def energy_trial(small, big, R, lam, a, eps, cut):
    p, G, H, W = small
    b = P(p) + (2 * R**2 - x**2) * x**14 * (lam / R**2)
    v = [x**i for i in range(7)]
    v[-1] -= Q(4, 5) * x**8
    value = form(H, v) - x * form(W, v) + b * form(G, v)
    y = v + [P([])]
    z = [b * t for t in y]
    # W psi_i = h psi_(i+1) + sum_(j>=2) p_j psi_(i+1-j)
    for i, t in enumerate(v):
        y[i + 1] -= x * t
        for j in range(2, i + 2):
            z[i + 1 - j] -= x * t * p[j]
    z[0] = y[0] = P([])
    verify(all(not t for t in y[:6]) and not z[7], "residual support")
    k = 1 - 5 * R / 3
    d = 135 * Q(9553, 250000) * R - Q(168, 25) * R**2
    verify(k > 0 and 0 < d < 3 * k and 3 * (1 - k) + d > Q(168, 25) * R**2, "support extends")
    if cut == 13:
        y7 = G[1, 7] / G[1, 1]
        tail = H[7, 7] + y7**2 * H[1, 1] - 2 * y7 * H[1, 7]
        G[7, 7] = tail * Q(2, 9) + y7**2 * G[1, 1]
    w = [q / k for q in y]
    # Dual variational problem. Evaluate a particular solution first.
    dual = 2 * (plus_matrix(y, H, w) + plus_matrix(z, G, w)) - k * form(H, w) + d * form(G, w)
    res = [u + d * t for u, t in zip(z, w)]
    proj = sum(res[i] * G[i, 1] for i in range(1, 8)) / G[1, 1]
    res[1] -= proj
    dual += G[1, 1] * proj**2 / (3 * k - d) + form(G, res) / (Q(9, 2) * k - d)
    _, g, h, w = big
    u = [x**i for i in range(7)] + [a * x**7]
    magnetic = x * form(w, u) - form(h, u)
    return [
        sign(b - Q(168, 25) * x**2, R, "b floor", 2),
        sign(value - dual, R, "dual", 14),
        sign(form(g, u), R, "norm"),
        sign(magnetic, R, "trial", 2),
        sign(192 * (eps - b) * form(g, u) + 81 * magnetic, R, "two boxes"),
    ]


def endpoint(R, mu):
    B = Q(168, 25) * R**2
    rho = 1 - Q(5, 3) * R
    cost = 135 * Q(38212, 10**6) * R
    shift = B - mu
    nu = rho * Q(15, 4) + B - cost
    verify(Q(9, 4) - B > mu > 0 and nu > mu, "thresholds")
    l1 = {15: 12, 21: 69 * 4, 23: 12 * 3}
    l2 = {15: 12 * 4, 21: 120 * 4, 27: 1134 * 4, 33: 1974 * 4 + 81}
    p1 = {18: 2 * 12, 24: 8 * 68, 26: 6 * 12, 32: 4}
    p2 = {18: 10 * 24, 24: 132 * 24, 30: 1104 * 12, 36: 1914 * 12 + 80 * 9 + 1}
    for size, alpha, u, v in [(3, R / 5, l1, l2), (4, 9 * R / 50, p1, p2)]:
        lead = Q(3 * size, 4) + shift
        charge = Q(0)

        def lower(key):
            return rho * Q(key, 4) + shift - cost

        for key, units in u.items():
            bare = Q(key, 4) + shift
            w = Q(units, 16)
            verify(bare > lower(key) > 0, "intermediate")
            lead += w * alpha * (bare * alpha - 2 * R)
            charge += w * (R - alpha * bare) ** 2 / lower(key)
        for key, units in v.items():
            charge += Q(units, 16) * alpha**2 * R**2 / lower(key)
        if size == 3:
            lead -= 3 * R * alpha**2
            for key in (15, 23):
                mixed = 6 * R * alpha * (R - alpha * (shift + Q(key, 4)))
                verify((lead - charge) * lower(key) > abs(mixed), "charged branch")
        else:
            verify(lead > charge, "neutral branch")
    return nu, rho


def heat(R, mu, T, eps, cap):
    nu, rho = endpoint(R, mu)
    y = (-3 * arb(T) * rho / 4).exp()
    verify(y * 5 < 1, "walk charge")
    # The last directed edge is forced by closure in the simple graph.
    # For length 6 the count of choices for the first 5 is 27*6*5^4.
    one = 324 + 27 * 6 * 5**4 * y / (1 - 5 * y)
    single = 27 * y**3 + 81 * y**4 + one * y**5
    verify(single < 1, "ordered walks")
    remainder = one + single**2 / ((1 - single) * y**5)
    raw = 108 * (-arb(T) * mu).exp() + remainder * (-arb(T) * nu).exp()
    bound = arb(256) / 81 * (T * eps + (1 + raw).log())
    verify(bound < arb(cap), "interval heat")
    return (10**12 * bound).ceil().unique_fmpz()


def test(work, entries, paths, cut=13):
    a, c = [data(work, cut, L) for L in (3, 4)]
    n = 0
    print("R sign-cells S ceiling x 1e12 finite periods gap")
    for entry, route in zip(entries, paths, strict=True):
        R, loss, a7, eps, mu, T, S, g = [
            exact(entry[key]) for key in ("R", "loss", "a7", "eps", "mu", "T", "S", "Tgap")
        ]
        verify(0 < R < Q(3, 5) and min(T, S, g, eps, loss) > 0, "range")
        counts = energy_trial(a, c, R, loss, a7, eps, cut)
        upper = heat(R, mu, T, eps, S)
        verify(
            (route["start"], route["finish"]) == (3, 4)
            and exact(route["cap"]) == S
            and exact(route["gap"]) == g,
            "route",
        )
        amount = audit(route)
        n += amount
        print(R, *counts, upper, amount, g / T)
    print(ctx.prec, "bits, total finite periods", n)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    arg = ap.parse_args()
    with (HERE / "entries.csv").open() as f:
        test(arg.directory, csv.DictReader(f), json.loads((HERE / "paths.json").read_text()))
