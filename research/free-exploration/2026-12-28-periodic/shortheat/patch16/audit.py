"""Independent 16th power accounting and auxiliary vacuum contractions."""

from samples import HERE, Z, SPECS, PAIRS
from flint import arb, ctx
from cross_sector_heat import recover
from ring import check, ceiling
from math import prod


def table(word):
    res = {}
    for line in (HERE / (word + ".txt")).read_text().splitlines():
        h, *v = line.split()
        if h == "time":
            key = int(v[1])
            res[key] = {}
        if h in PAIRS:
            res[key][h] = arb(int(v[-1])) / 10**9
    return res


def run():
    ctx.prec = 256
    tests = [recover("A", j, 8)[0] for j in range(3)]
    for word in ("samples", "replica"):
        data = table(word)
        for k, x, f, g in SPECS:
            a, d = arb(f) / 100000, arb(g) / 100000
            u, t = arb(k) / 10, arb(x) / 100
            lam = arb(119) / 100
            z = u - lam * (u - t)
            cost = (u - t) * 54 * 120682 / 1000000 - u * 447 / 100
            B = data[k]
            mass = arb(0)
            ans = [arb(0)] * 3

            def cap(h, r):
                # Evaluate the chord at the three corners of the orientation triangle.
                return min(
                    B["BB"],
                    max(
                        B[h + "A"] + (b - B[h + "A"]) * r / n
                        for n, b in [(36, B["BA"]), (18, B[h + "B"]), (54, B["BB"])]
                    ),
                )

            for row in (Z / "colours/profile.txt").read_text().splitlines():
                *e, h, n = map(int, row.split())
                factors = [
                    a + (arb(1) / 2 - arb(j) / 36) * d
                    for j in (0, 8, 12, 14, 16, 17, 18)
                ]
                mix = 54 - sum(e[i] * a / c for i, c in enumerate(factors))
                j = 54 - sum(e)
                mass += n
                h0 = (arb(2) / 3) ** h * (
                    d**j * prod(factors[other] ** e[other] for other in range(7))
                ) ** 4
                for i, m in enumerate(
                    (
                        cap("A", mix),
                        cap("T", mix),
                        min(cap("A", mix), cap("T", mix * 2)),
                    )
                ):
                    ans[i] += n * (h0 * m**18).root(16)
            check(mass == 2**20, "number")

            def wave(M):
                return sum(
                    arb(v) * (z / t) ** (i + other) for (i, other), v in M.items()
                )

            shift = min((z * wave(W) - t * wave(H)) / wave(N) for _, N, H, W in tests)
            out = [(v + ans[0]) / 2 * cost.exp() - (cost + shift).exp() for v in ans]
            print(word, k, "direct x1e6", *(ceiling(y * 10**6) for y in out))
            check(0 < out[1] < out[2] < out[0], "positive and ordered")
            if k == 42:
                check(
                    1000 * out[0] < (63306 if word == "samples" else 63821)
                    and 1000 * out[1] < (45901 if word == "samples" else 46308)
                    and out[2] > 51,
                    "reference caps",
                )
    print("PASS all profiles and auxiliary shifts")


if __name__ == "__main__":
    run()
