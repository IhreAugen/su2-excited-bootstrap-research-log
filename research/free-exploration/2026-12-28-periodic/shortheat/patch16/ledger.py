"""Use only the seven even counts and the cumulative odd angular exponent."""

from samples import HERE, Z, PAIRS, SPECS, demand
from fractions import Fraction as Q
from math import prod, ceil
from ring_exact import exp_up
from tilt import upper_root
from vertex.thermal import vacuum


def read(name):
    raw = (HERE / (name + ".txt")).read_text().splitlines()
    which = -1
    values = {}
    for line in raw:
        if line.startswith("time x10"):
            which = int(line.split()[2])
            values[which] = {}
        if line.split()[0] in PAIRS:
            values[which][line.split()[0]] = Q(int(line.split()[-1]), 10**9)
    return values


def envelope(B, mix, proj=False):
    base = B["TA" if proj else "AA"]
    dx = B["BA"] - base
    dy = B["TB" if proj else "AB"] - base
    full = B["BB"]
    demand(0 <= max(dx, dy) <= full - base, "ordered corners")
    slope = max(dx / 36, dy / 18, (full - base) / 54)
    return min(full, base + slope * mix)


def calc(spec, B):
    k, x, f, g = spec
    u, t = Q(k, 10), Q(x, 100)
    z = u - Q("1.19") * (u - t)
    demand(0 < z < t < u and z * z <= 3, "sampling")
    a, d = Q(f, 10**5), Q(g, 10**5)
    cost = [a + d * Q(i, 36) for i in (18, 10, 6, 4, 2, 1, 0)]
    even = [upper_root(r, 4) for r in cost]
    odd = upper_root(d, 4)
    power = upper_root(Q(2, 3), 16)
    price = (u - t) * 54 * Q(".120682") - Q("4.47") * u
    factor = exp_up(price)
    shift = min(vacuum(j, t, z) for j in range(3))
    sub = 1 / exp_up(-price - Q(shift * 10**8 // 1, 10**8))
    total = [0, 0, 0]
    count = 0
    for row in (Z / "colours" / "profile.txt").read_text().splitlines():
        *e, h, n = map(int, row.split())
        count += n
        m = 54 - sum(e)
        weights = (
            n * odd**m * power**h * prod(r**j for r, j in zip(even, e, strict=True))
        )
        demand(type(weights) is Q and weights > 0, "exact scalar weight")
        r = m + sum(j * (1 - a / s) for j, s in zip(e, cost, strict=True))
        untwisted = envelope(B, r)
        for i, v in enumerate(
            [untwisted, envelope(B, r, True), min(untwisted, envelope(B, 2 * r, True))]
        ):
            total[i] += weights * upper_root(v, 8) ** 9
        if not m:
            demand(n == 1, "empty")
            print(
                "empty regular projected x1e6",
                *(
                    ceil(
                        weights
                        * factor
                        * upper_root(envelope(B, r, flag), 8) ** 9
                        * 10**6
                    )
                    for flag in (False, True)
                ),
            )
    demand(count == 2**20, "profiles")
    whole, flip, loose = [t * factor for t in total]
    ans = (whole - sub, (whole + flip) / 2 - sub, (whole + loose) / 2 - sub)
    demand(0 < ans[1] <= ans[2] <= ans[0], "trace ordering")
    print(
        "scaled full projected centre control x1e6",
        *(ceil(s * 10**6) for s in (whole, flip, loose)),
    )
    print(
        "subtract floor",
        sub * 10**6 // 1,
        "excited full plus control x1e6",
        *(ceil(s * 10**6) for s in ans),
    )
    return ans


def run():
    for name in ("samples", "replica"):
        table = read(name)
        for s in SPECS:
            print(name, s)
            val = calc(s, table[s[0]])
            if s[0] == 42:
                demand(
                    val[0] * 1000 < (63306 if name == "samples" else 63821)
                    and val[1] * 1000 < (45901 if name == "samples" else 46308)
                    and val[2] > 51,
                    "certified limits",
                )


if __name__ == "__main__":
    run()
