"""Independent reconstruction of the forms, tilted trace and normalized spatial products."""

from fractions import Fraction
from pathlib import Path
from functools import partial
import json
import sys
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
D = ROOT.parent
sys.path.insert(0, str(D))
from twist.independent import Q, P, x, verify, exact, large_box, sign, form, build, traverse, refine  # noqa: E402
from shear.alternate import groups  # noqa: E402
from lever.alternate_check import floor  # noqa: E402

ctx.prec = 512
C = Q(4469, 1000)
B = 54 * Q(901013, 10**7)
lam = Q(207, 200)


def hull(total, w, ceiling, odd):
    """Use u = time difference in magnetic-even, c = magnetic-odd total.
    For both optimization steps we only need this polygon in the observed parameter range.
    """
    m = total - w
    e = w - (2 * w * w - ceiling * ceiling).sqrt()
    verify(e > 0 and w > 0 and ceiling >= w and m > odd + e and odd > 0, "shear range")
    # u=0, u=e, c=odd, c=e-u and c=m-u. Keep exact zeros.
    yield [arb(0), arb(0), (m + e) / 4, (m - e) / 8]
    yield [e, arb(0), (m - e) / 4, (m - e) / 8]
    yield [(m - odd + e) / 2, (m - odd - e) / 4, odd / 4, odd / 8]
    if odd < e:
        yield [(m - e) / 2, (m - e) / 4, e / 2, arb(0)]
        yield [(m + e - 2 * odd) / 2, (m - e) / 4, odd / 2, arb(0)]
    else:
        verify(odd > e, "corner regime")
        yield [(m - odd) / 2, (m - odd) / 4, (odd + e) / 4, (odd - e) / 8]


def mixed(cost, heat, p, q, r, *, gamma):
    verify(p.contains(arb(3) / 2) and q.contains(arb(4) / 3), "first geometry")
    total = cost ** (1 / p)
    odd = (total - total**gamma) / 2
    ceiling = heat ** (2 / p)
    w = (1 + r**p) ** (-1 / p)

    def moment(v, a):
        verify(all(i.is_zero() or i > 0 for i in v), "signs")
        verify((sum(2**k * i for k, i in zip((0, 1, 1, 2), v)) + w - total).contains(0), "mass")
        return sum(n * i**a for n, i in zip((1, 2, 2, 4), v) if not i.is_zero())

    def upper(xs):
        z = arb(0)
        for e in xs:
            z = z.max(e)
        return z

    for j in range(8):
        f = upper(moment(v, p) for v in hull(total, w, ceiling, odd))
        w = w.max((1 - f) ** (1 / p))
    m = total / w - 1
    verify((p - 1 - m**p) / (1 + m**p) ** 2 > (p * q - 1) * m ** (p * q - p), "convex")
    return upper(
        (w**p + moment(v, p)) ** q / (w ** (p * q) + moment(v, p * q))
        for v in hull(total, w, ceiling, odd)
    )


def power_signs(meta, trials, small, big, index):
    R, a, bt, lift, cap = map(exact, (meta[k] for k in ("R", "left", "beta", "lift", "cap")))
    ((p, N, h, w), layers) = small
    n = trials["degree"]
    offset = Q(trials["offset_1e9"][index], 10**9)
    bound = Q(trials["delta_1e9"][index], 10**9)
    b = P(p) + offset

    def column(c, i, d, base):
        power = (d + i + 1) // 2 * 2 - i
        return base + (Q(c, 10**8) - base(R)) * (x / R) ** power

    v = [column(c, i, n, x**i) for i, c in enumerate(trials["vA"][index])]
    u = [P([])] + [column(c, i, n, P([])) for i, c in enumerate(trials["uA"][index], 1)]
    trial = [column(c, i, n + 1, x**i) for i, c in enumerate(trials["vB"])]
    witness = [
        x**i - Q(c, 10**6) * x ** (8 + i % 2)
        for i, c in enumerate((0, 735, 2128, 3385, 1447, 18258, 80785, 255858))
    ]
    ref = x * form(w, witness) - form(h, witness) - C * x * x * form(N, witness)

    def evaluate(v):
        return form(h, v) + b * form(N, v) - x * form(w, v)

    al = bt / (1 + bt)
    balance = evaluate(v) + al * evaluate(u)
    for q, data in layers.items():
        if not q:
            continue
        e = Q(q, 4)
        L = R * (e + B) / lam
        s = (Q(meta["shape_1e5"][str(q)], 100000) if q < 63 else e + C * R**2 - L) + lift
        upper = e + cap * R**2 + L
        den = (1 + bt) * s - bt * upper
        verify(q % 2 == 0 and den > 0 and s - lift <= e - C * R**2, "support")
        # Directly project the wave-equation column onto this electric layer.
        lin = [(b + e) * val for val in v] + [P([])]
        for j, val in enumerate(v):
            lin[j + 1] -= e * x * val
            for k in range(j):
                lin[k] -= x * p[j + 1 - k] * val
        lin = [elem + bt * (upper - s) * t for elem, t in zip(lin, u, strict=True)]
        term = al * s + bt * (upper - s)
        balance -= sum(
            z * (lin[i] * lin[j] / den + term * u[i] * u[j]) for (i, j), z in data.items()
        )
    _, N, h, w = big
    size = form(N, trial)
    long = x * form(w, trial) - form(h, trial) + (bound - 3 * b / 2) * size
    return sum(
        sign(poly(P([R, -1])), R - a, f"form {i}")
        for i, poly in enumerate([ref, b - C * x * x - lift, cap * x * x - b, balance, size, long])
    )


def thermal(meta, t):
    R, a = map(exact, (meta["R"], meta["left"]))
    z = {k: Q(v, 1000) for k, v in meta["levels_1e3"].items()}
    verify(t >= 8 and 7 * arb(-3 * t * (1 - R / lam) / 4).exp() < 1, "radius")
    sums = [arb(0), arb(0)]
    head = 0
    for key, count, excluded in [
        ("first", 9, 1),
        ("0.6", 18, 0),
        ("0.7", 18, 0),
        ("0.3", 54, 0),
        ("1.6", 36, 1),
        ("2.0", 12, 0),
        ("0.12", 651, 0),
        ("1.12", 894, 1),
        ("2.12", 144, 0),
        ("3.0", 216, 1),
        ("6.0", 138, 0),
        ("8.18", 108 + 12 + 10017 + 2196 + 4032 + 180, 0),
        ("8.18", 72 + 72 + 9036 + 2412, 1),
        ("9.18", 3852 + 288 + 144, 0),
        ("9.18", 3816 + 288, 1),
        ("7.0", 5670, 1),
    ]:
        y = floor(R, "gap") if key == "first" else z[key]
        sums[excluded] += count * arb(-t * y).exp()
        head += count
    s = 0
    for q, multiplicity in groups():
        if q <= 26:
            s += multiplicity
            continue
        h = Q(q, 4)
        y = h + C * R**2 - R * (h + B) / lam
        factor = Q(11, 10)
        if q <= 60:
            m = max(y, z["9.26" if q % 2 else "8.26"])
            gap = h + C * a**2 - m
            verify(gap >= 5 and 2 * C * R * lam < h + B and y > 0, "range")
            occupied = q // 3
            M = 4 * q * R**2 + Q((occupied + 54) * (3 * occupied + 182), 16) * R**4
            if m > y:
                factor = 1 + 2 * t * (m - y) / 3
            factor *= M / (gap * (gap + 3)) ** 2 + Q(1, 500000)
            y = m
        sums[0] += multiplicity * factor * arb(-t * y).exp()
    verify(head == s, "prefix dimensions")
    return sum(sums), sums[0]


def run(path):
    meta = json.loads(path.read_bytes())
    trials = json.loads(path.with_name("trials" + path.name).read_bytes())
    row = json.loads(path.with_name("path" + path.name).read_bytes())
    short = build()
    big = large_box()
    cells = sum(power_signs(meta, trials, pair, big, j) for j, pair in enumerate(short))
    T, t = map(exact, meta["times"])
    s, alpha, g, gamma, last = map(
        exact, (row[k] for k in ("budget", "start", "gap", "ratio", "tail"))
    )
    verify(
        T >= t
        and 0 < gamma < 1
        and row["sides"][:2] == [3, 4]
        and min(Fraction(line[1]) for line in row["space"] if line[2] == -1) >= 2,
        "data",
    )
    verify(19 <= g * last and row["sides"][-2] <= min(4299, 75 * g * last), "local")
    d = [Q(c, 10**9) for c in trials["delta_1e9"]]
    u, h = thermal(meta, t)
    w = [arb(2 * t * c / 3).exp() for c in d]
    high = (1 + h) * sum([w[0], w[1], w[1], w[2]]) / 4
    v = (1 + u) * w[0] - high
    verify(0 < v < high, "largest component")
    z = thermal(meta, 2 * T)[0]
    margin = [
        1 + arb(-alpha * t / T).exp() - high * high.sqrt() - v * v.sqrt(),
        2 * s - 2 * T * d[0] - 3 * z / 2,
        2 * s * gamma - 2 * T * d[2] - 3 * z / 2,
    ]
    verify(min(margin) > 0, "heat inputs")
    n = traverse(row, refine=refine, first=partial(mixed, gamma=gamma))
    print("R signs_cells periods heatfull plus early late double (floor x1e12) gap")
    print(
        meta["R"],
        cells,
        n,
        *[int((m * 10**12).floor().unique_fmpz()) for m in (u, h, *margin)],
        g / T,
    )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        run(Path(name))
