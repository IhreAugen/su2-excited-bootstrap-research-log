"""Read the four forests as incidence matrices and determine their ranks
over GF(2). Integrate the resulting heat kernels at 14 nodes.
"""

from argparse import ArgumentParser
from itertools import product, combinations
from flint import arb, ctx
from ring import HERE, thermal as charge, charges, check, orbit
from cross_cube import trace
from surface import spectrum


def independent(masks):
    pairs = [
        (a, b)
        for i, j in combinations([0, 2, 4], 2)
        for a in (i, i + 1)
        for b in (j, j + 1)
    ]
    pairs.sort()
    raw = []
    for mask in masks:
        c = int(mask, 16)
        pivots = {}
        for k, (i, j) in enumerate(pairs):
            if c >> k & 1:
                r = (1 << i) ^ (1 << j)
                while r.bit_length() in pivots:
                    r ^= pivots[r.bit_length()]
                check(r != 0, "cycle")
                pivots[r.bit_length()] = r
        check(c < 4096, "mask")
        raw.append(c)
    check(len(raw) == 4, "forest count")
    return {key: sum(m >> i & 1 for m in raw) for i, key in enumerate(pairs)}


def audits():
    lines = (HERE / "forests.txt").read_text().splitlines()
    gain = [[0, 0], [0, 0]]
    for case, weight in [(0, 1), (1, 5)]:
        f = {}
        for line in lines[case * 18 : case * 18 + 18]:
            n, s, *h = line.split()
            f[int(n)] = independent(h)
            check([int(x) + 1 for x in s] == list(f[int(n)].values()), "incidence")
        for v in product(range(2), range(3), range(3)):
            for i, j in combinations(range(3), 2):
                sq = []
                for p, q in product(range(2), repeat=2):
                    r = list(v)
                    r[i] = (v[i] + p) % (2 if i == 0 else 3)
                    r[j] = (v[j] + q) % 3
                    n = r[0] * 9 + r[1] * 3 + r[2]
                    sq.append((n, f[n][2 * i + p, 2 * j + q]))
                sq.sort()
                check(all(x == 1 for _, x in sq[:-1]), "later")
                k = sq[-1][1]
                check(k >= 1, "cover")
                gain[i][0] += weight * ([0, 0, 4, 5, 6][k])
                gain[i][1] += weight * ([0, 0, 2, 3, 4][k])
    for i, n in enumerate((36, 18)):
        x, y = gain[i]
        check(x * 81 == 29 * 6 * n * 12 and y * 216 >= 259 * 6 * n * 2, "averages")
        check((arb(2) / 3) ** (arb(y) / (6 * n * 2)) < arb(123) / 200, "odd")
    check(arb.pi() ** 4 > 96, "endpoint")
    print("PASS rank and incidence at 36 vertices", gain)


def read(u, x, y, regen):
    check(0 < y <= x, "units")
    text = (HERE / "axial" / f"{u}.txt").read_text()
    t, z = arb(x) / 100000, arb(y) / 100000
    if regen:
        lines = []
        for a, v in sorted(charges().items()):
            nums = charge(a, v, t, z, include_two=True)
            lines.append(" ".join(map(str, (*a, len(v), *nums))))
        check("\n".join(lines) + "\n" == text, "charges", u)
    out = {}
    for line in text.splitlines():
        *f, n, a, b, v = map(int, line.split())
        for key in orbit(tuple(f)):
            check(key not in out, "overlap")
            out[key] = ((52 * a + 29 * v + 80) // 81, (123 * b + 199) // 200)
    return t, out


def thermal():
    # Check the relative trace implications in logarithms.
    raw = (HERE.parent / "trace60/flux60.txt").read_text().splitlines()
    census = [tuple(map(int, r.split())) for r in raw]
    for a, b, M, s, p in [
        ("5", "6.03", 48, 42, 43),
        ("5.25", "5.61", 26, 40, 43),
        ("5.5", "5.25", 15, 40, 40),
        ("5.75", "4.94", 10, 39, 40),
        ("5.85", "4.82", 8, 37, 40),
        ("6", "4.66", 6, 37, 39),
    ]:
        T, E = arb(a), arb(b)
        power = T * 200 / 323
        rank = 10**6 * M
        price = arb(7170).log()
        e = price - (T - arb("1.615")) * E
        r = (
            power * price
            - (power - 1) * arb(rank).log()
            + (power - 1) * (power - 1).log()
            - power * power.log()
        )
        check(e < arb("1e-5").log() and r < arb("1e-5").log(), a)
        if a in ("5", "6"):
            check(e + (T - arb("1.615")) / 100 > arb("1e-5").log(), "control")
        print("tail", a, e.exp().str(10), r.exp().str(10))
        for plus, cut in enumerate((s, p)):

            def cnt(n):
                return sum(
                    dim for q, _, f, dim in census if q < n and (not plus or f % 2 == 0)
                )

            check(cnt(cut - 1) < rank <= cnt(cut), a, cut)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    ctx.prec = 192
    audits()
    counts = spectrum()
    for u, x, cap in [
        (0, 161500, 7170),
        (5, 193500, 619),
        (6, 197000, 410),
        (10, 212500, 142),
        (14, 231000, 106),
    ]:
        y = (106 * x - 600000 * u) // 100 if u else x
        check(not u or 106 * (100000 * u - x) == 100 * (100000 * u - y), "slope")
        t, data = read(u, x, y, args.regenerate)
        log = trace(data, t, u, 54 * arb(".09459"), counts, cap)
        if u == 0:
            check(log < arb("8.878"), "base")
    thermal()
    from cross_sector_heat import rank, shifts, evaluate

    rank()
    d = list(shifts())
    for plus, stop in [(False, 91), (True, 95)]:
        check(
            max(evaluate(x, j, plus, 10, 142) for j, x in enumerate(d)) == stop, "time"
        )
    print("PASS forest averages, trace, tails and thresholds")


if __name__ == "__main__":
    main()
