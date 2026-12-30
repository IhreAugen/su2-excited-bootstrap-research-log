"""Full and short-flux-positive excitation traces with surface-dependent powers."""

from collections import Counter
from math import ceil, prod
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
import json
import subprocess
from corner_masks import C, Z, EV, need
from cube_trace import build, inputs, integrate, patterns, upper_root
from ring_exact import exp_up, errors
from phase import enclose
from vertex.thermal import vacuum

# u x 10, t x 100, upper bounds in hundredths on full and positive V(u)
POINTS = [
    (42, 205, 13042, 10764),
    (45, 209, 11368, 9342),
    (50, 216, 9685, 7956),
    (55, 223, 8925, 7357),
    (60, 231, 8721, 7279),
]


def uniform(bds):
    base = upper_root(bds[0], 24)
    odd = upper_root(bds[-1], 24)
    for (p, h), w in zip(patterns(), bds, strict=True):
        k = 2 * p + h
        need(0 < w <= base ** (24 - 4 * k) * odd ** (4 * k), "all ten patterns")
    return base, odd


def paired(binary, data, t):
    norm, eps, raw = inputs(data, errors(t), paired=True)
    # l=2: the first two pairs at the star pass through edge xc.
    results = subprocess.check_output([binary, "--along-c"], text=True, input=raw)
    values = dict(zip(patterns(), map(int, results.split()), strict=True))

    def both(x, y):
        return x**2 * y**4

    margin = both(norm[0] + eps[0], norm[1] + eps[1]) - both(*norm)
    integral = Q(values[2, 0], 1 << 46) + margin
    need(margin > 0 and integral > 0, "cylinder")
    print("paired integral ceil x1e9", ceil(10**9 * integral))
    return upper_root(integral, 4) ** 9


def surfaces(base, odd):
    ev = [upper_root(base**4 + (Q(1, 2) - Q(k, 36)) * odd**4, 4) for k in EV]
    power = upper_root(Q(2, 3), 16)
    table = Counter()
    for line in (C / "profile.txt").read_text().splitlines():
        *e, a, n = map(int, line.split())
        m = 54 - sum(e)
        table[m] += (
            n * odd**m * power**a * prod(x**b for x, b in zip(ev, e, strict=True))
        )
    return table[0], sum(table.values()) - table[0]


def run(points=POINTS):
    ref = Z / "response"
    p = json.loads((ref / "1190" / "case.json").read_text())
    with TemporaryDirectory() as tmp:
        ring = build(tmp, "ring_fixed")
        cube = build(tmp, "cube_nodes")
        for k, x, h, f in points:
            y = 1000 * x - 190 * (10 * k - x)
            u, t, z = Q(k, 10), Q(x, 100), Q(y, 100000)
            need(
                0 < z <= t < u and z * z <= 3 and (u - z) / (u - t) == Q(p["lambda"]),
                "parameters",
            )
            raw = subprocess.check_output(
                [ring, str(1000 * x), str(y), "--two"], text=True
            )
            text = (ref / f"case{k}.txt").read_text()
            data = enclose(raw, text, Q(1, 2), 1)
            even, odd = uniform(integrate(cube, data, t))
            single, rest = surfaces(even, odd)
            evenOnly = enclose(raw, text, Q(10, 27), 1)
            twist = paired(cube, {a: (v, v) for a, (v, d) in evenOnly.items()}, t)
            need(twist < single, "central sign gain")
            q = (u - t) * 54 * Q(p["upper"]) - Q("4.47") * u
            price = exp_up(q)
            a = min(vacuum(j, t, z) for j in range(3))
            sub = 1 / exp_up(-q - Q(a * 10**8 // 1, 10**8))
            full = (single + rest) * price - sub
            plus = ((single + twist) / 2 + rest) * price - sub
            print("u", u, "even odd x1e12", int(even * 10**12), int(odd * 10**12))
            print(
                "empty nonempty twisted-empty ceil x1e6",
                *(ceil(w * 10**6 * price) for w in (single, rest, twist)),
            )
            print(
                "ground floor x1e6",
                sub * 10**6 // 1,
                "full plus ceil x1e6",
                ceil(full * 10**6),
                ceil(plus * 10**6),
                flush=True,
            )
            need(0 < plus < Q(f, 100) and plus < full < Q(h, 100), "budget")
    print("PASS oriented 13-node cylinders and all sector sums")


if __name__ == "__main__":
    run()
