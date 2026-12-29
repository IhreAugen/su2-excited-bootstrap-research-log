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


ctx.prec = 512
C = Q(4469, 1000)
B = Q(255393, 50000)
lam = Q(53, 50)


from balance.alternate import mixed  # noqa: E402


def power_signs(meta, trials, small, big, index):
    R, a, bt, lift, cap = map(exact, (meta[k] for k in ("R", "left", "beta", "lift", "cap")))
    (p, N, h, w), layers, *end = small
    n = trials["degree"]
    offset = Q(trials["offset_1e9"][index], 10**9)
    bound = Q(trials["delta_1e9"][index], 10**9)
    b = P(p) + offset
    mix = exact(meta.get("mix", "1"))
    verify(Q(1411, 2000) <= a < R <= Q(4, 5) and a >= Q(7, 10), "interval")
    verify(1 - R / lam <= mix <= 1, "neutral slope")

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
    ref = (
        x * form(w, witness)
        - form(h, witness)
        - (C * x * x + exact(meta["shift"])) * form(N, witness)
    )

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
        verify(
            q % 2 == 0
            and den > 0
            and s - lift
            <= mix * (e - C * R**2) + (1 - mix) * (Q(11, 10) - C * (R - Q(7, 10)) ** 2),
            "support",
        )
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
        if end:
            # Work directly with the two projected residuals. Use the exact
            # optimum here rather than rounding the coefficient of the square.
            mu = data.get((n, n), 0)
            if mu:
                verify(mu > 0, "layer")

                def inner(vec):
                    return sum(t * data.get((n, j), 0) for j, t in enumerate(vec))

                row = inner(lin)
                xu = (b + e - s) * inner(u) - x * u[n] * end[0][q]
                for j in range(1, n):
                    wm = e * data.get((n, j + 1), 0)
                    wm += sum(p[j + 1 - i] * data.get((n, i), 0) for i in range(j))
                    xu -= x * u[j] * wm
                # Linear coefficient after completing the original square.
                z = al * xu - bt * (upper - s) * (inner(u) + row / den)
                balance += z * z * den / (mu * s * bt * (upper - s))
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
    verify(t >= 9 and 7 * arb(-3 * t * (1 - R / lam) / 4).exp() < 1, "radius")
    sums = [arb(0), arb(0)]
    head = 0
    for key, count, excluded in [
        ("1.0", 9, 1),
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
        y = z[key]
        sums[excluded] += count * arb(-t * y).exp()
        head += count

    table = {}
    for r in (ROOT / "flux60.txt").read_text().splitlines():
        k, j, s, num = map(int, r.split())
        table.setdefault(k, []).append((j, s, num))
    cap = [0, 0, 0, 0, 1, 1, 2, 2, 2, 3, 4, 4, 6, 6, 7, 8, 10]

    def full(k):
        return cap[k] if k < len(cap) else k

    A = 0
    for q, mult in groups():
        if q <= 60:
            verify(sum(v[2] for v in table[q]) == mult, "multiplicity")
        if q <= 26:
            A += mult
            continue
        h = Q(q, 4)
        y = (1 - R / lam) * h + C * R**2 - R * B / lam
        floor = z[str(8 + q % 2) + ".26"]
        radius = exact(meta["hinges"][q % 2])
        verify(radius * t >= Q(4, 3) and y > 0, "radius")
        if q > 60:
            verify(y >= floor + radius, "rest")
            sums[0] += Q(21, 20) * Q(15626, 10**6) * mult * arb(-t * y).exp()
            continue
        b = max(y, floor)
        a0 = Q(21, 20) * arb(-t * y).exp()
        a1 = arb(-t * floor).exp() * (1 + (floor - y) / radius)
        fac = a1 if y < floor else max(a0, a1)
        gap = h + C * a * a - b
        for j, neg, n in table[q]:
            f = full(j)
            # Re-express the discarded-label excess using q-3j.
            g = min(4 * q, 12 * f + 4 * q - 12 * max(1, Q(5 * j - q, 2)))
            deriv = min(4 * q, Q(12 * q + 5 * g + 64 * f, 16))
            V = Q(54 + f, 4)
            adj = Q(3, 5) * V * R**2
            W = R**4 * (Q(54 + 3 * f, 4) + Q(52 + full(j + 4), 2) * V + Q(4, 25) * V * V)
            p = (gap - 2) * (gap + 1) - adj
            verify(gap >= 5 and 9 * p >= 8 * (2 * gap - 1) and b - y <= 1, "polynomial")
            damp = (W + R**2 * deriv) / (p + 4 * gap + 2) ** 2
            sums[neg] += n * fac * (damp + Q(1, 10**6))
    verify(A == head, "low terms")
    decay = arb(-t * exact(meta["shift"])).exp()
    return sum(sums) * decay, sums[0] * decay


def run(path):
    meta = json.loads(path.read_bytes())
    trials = json.loads(path.with_name("trials" + path.name).read_bytes())
    route = (
        D / "balance" / meta["route"]
        if meta["route"] == "path710.json"
        else path.with_name(meta["route"])
    )
    row = json.loads(route.read_bytes())
    n = trials["degree"]
    verify(n in (7, 8), "degree")
    last = meta.get("last_layer", False)
    if n == 7 and not last:
        short = build()
        big = large_box()
    else:
        sys.path.insert(0, str(D / "eighth"))
        from rebuild_wave import recover

        short = [recover("A", j, n, ends=last) for j in range(3)]
        big = recover("B", order=n)[0]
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
    a = exact(meta["left"])
    prior = {
        Q(707, 1000): Q(21, 5591),
        Q(1411, 2000): Q(140, 11099),
        Q(77, 100): Q(1, 80),
        Q(387, 500): Q(1, 150),
    }
    verify(a in prior and 0 < g / T <= prior[a], "overlap with the preceding interval")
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
