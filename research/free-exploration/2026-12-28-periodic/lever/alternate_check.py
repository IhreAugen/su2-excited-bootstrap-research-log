"""Independent interval arithmetic. Reconstruct the two vacuum trial matrices and all heat layers."""

from functools import cache
from pathlib import Path
import csv
import sys
from flint import fmpq_poly as P

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchors"))
from product import tests, short_data, large_box, recover, Q, arb, exact, verify  # noqa: E402
from blocks import x, form, sign  # noqa: E402
from secondary import counts  # noqa: E402

B = Q(4469, 1000)
A0 = Q(200, 207)
C0 = 54 * Q(901013, 10000000) * A0


@cache
def ladders():
    out = {
        key: [(Q(0), Q(v, 4))]
        for key, v in zip(["gap", "gt6", "gt12", "gt27", "ramp"], [6, 9, 15, 28, 4], strict=True)
    }
    with (HERE / "targets.csv").open() as f:
        for t in csv.DictReader(f):
            out[t["kind"]].append((exact(t["R"]), exact(t["value"])))
    return out


@cache
def floor(R, tag):
    data = ladders()[tag]
    verify(Q(0) < R <= data[-1][0], "domain")
    cost = Q(223, 150) if tag == "ramp" else B
    candidates = []
    for (a, m), (b, n) in zip(data, data[1:]):
        if a >= R:
            break
        verify(a < b and m > 0 and n > 0, "point")
        # Rebuild the quadratic in the original coupling, then minimize on the clipped cell.
        slope = (n - m) / (b - a) - cost * (a + b)
        f = cost * x * x + slope * x + (m - slope * a - cost * a * a)
        verify(f(b) == n, "interpolation")
        h = min(R, b)
        candidates.extend([f(a), f(h)])
        y = -slope / (2 * cost)
        if a < y < h:
            candidates.append(f(y))
    verify(min(candidates) > 0, "positive")
    return min(candidates)


@cache
def sizes():
    h, _, D, _ = counts()
    v = [Q(0)] * 4
    z = [sum(h[2:13:2]), sum(h[1:13:2])]
    with (HERE.parent / "filters" / "census.txt").open() as f:
        for line in f:
            charge, q, j, m, d = map(int, line.split())
            verify(1 <= j <= 12 and 3 * j <= q <= 36 and (q - j) % 2 == 0 and d >= m > 0, "occupation")
            part = sum(q > cut for cut in [6, 12, 27])
            verify(q >= [6, 9, 15, 28][part] and (charge or q >= 12), "energy")
            v[part] += d
            z[j % 2] -= d
    verify(min(z) >= 0, "majorant")
    return [*v, z[1], z[0]], h, D


def thermal(R, T):
    m, h, D = sizes()
    z = (1 - R * A0) / 4
    cost = R * (C0 - B * R)
    verify(z > 0 and C0 + 37 * A0 / 4 > 2 * B * R and 37 * z > cost, "large q")
    y = (-arb(3 * z * T)).exp()
    verify(0 < y <= arb(1) / 10, "radius")
    bulk = arb(D * 10**24)
    for coeff in reversed(h[13:]):
        bulk = bulk * y + coeff
    total = sum(
        (-arb(T * floor(R, k))).exp() * c
        for k, c in zip(["gap", "gt6", "gt12", "gt27"], m[:4], strict=True)
    )
    for q, c in enumerate([m[4], m[5], bulk], 37):
        total += arb(T * (cost - q * z)).exp() * c
    return total


def vacuum(A, layers):
    _, N, H, W = A
    coeff = [0, 735, 2128, 3385, 1447, 18258, 80785, 255858]
    w = [x**i - Q(c, 10**6) * x ** (8 + i % 2) for i, c in enumerate(coeff)]
    gram = N.copy()
    gram[7, 7] = sum(U.get((7, 7), Q(0)) for U in layers.values())
    v = x * form(W, w) - form(H, w) - B * x * x * form(gram, w)
    return sign(v, ladders()["gap"][-1][0], "trial", 2)


def check_energy(A, L, layers, R, loss, eps):
    p, N, H, W = A
    b = P(p[:15]) + loss * x**14 * (10 - 9 * x * x / (R * R))
    a = [0, 349, 756, 642, 1659, 2196, 7019]
    c = [0, 173, 248, 474, 39, 2935, 8900, 37311]
    v = [x**i - Q(k, 10000) * x ** (8 - i % 2) for i, k in enumerate(a)]
    u = [x**i - Q(k, 100000) * x ** (8 + i % 2) for i, k in enumerate(c)]
    f = form(H, v) + b * form(N, v) - x * form(W, v)
    y = floor(R, "ramp")
    raw = [b * t for t in v] + [P([])]
    for j, t in enumerate(v):
        for i in range(1, j):
            raw[i] -= x * p[j + 1 - i] * t
    for q, gram in layers.items():
        if q == 0:
            continue
        h = Q(q, 4)
        price = (q * y + (1 - R * A0 - y) * max(0, q - 37)) / 4
        verify(q >= 12 and min(min(i, j) for i, j in gram) > 0 and price > 0, "neutral")
        t = raw.copy()
        for i, d in enumerate(v):
            t[i] += h * d
            t[i + 1] -= h * x * d
        f -= sum(z * t[i] * t[j] for (i, j), z in gram.items()) / price
    _, G, K, D = L
    norm = form(G, u)
    reward = x * form(D, u) - form(K, u)
    return [
        sign(b - 223 * x**2 / 50, R, "floor", 2),
        sign(227 * x**2 / 50 - b, R, "cap", 2),
        sign(f, R, "projected", 14),
        sign(norm, R, "norm"),
        sign(reward, R, "reward", 2),
        # Orient the cell variable from R towards zero for a small positive right-end value.
        sign((2 * reward + (2 * eps - 3 * b) * norm)(P([R, -1])), R, "bias"),
    ]


def run():
    A, L = short_data(), large_box()
    layers = recover(A)
    print("Rayleigh cells", vacuum(A, layers))
    print("multiplicities", *sizes()[0])
    for u, v in ladders()["gap"][1:]:
        print(u, floor(u, "gap"))
    print("R T ceil_heat_x1e12")
    for (R, _), T in zip(ladders()["ramp"][1:], [10, 11, 13, 15, 19, 25], strict=True):
        print(R, T, (thermal(R, T) * 10**12).ceil().unique_fmpz())
    print("R T first_use floor_x1e12 (early late) periods cells gap")
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(exact, row)
            nums = check_energy(A, L, layers, R, w, e)
            a, b, t, n, gap = tests(R, e, u, T, s, thermal=thermal)
            verify(a > 0 and ((0 < g <= gap and b > 0) or (g == 0 and b < 0)), "verdict")
            print(
                R,
                T,
                t,
                *[(v * 10**12).floor().unique_fmpz() for v in (a, b)],
                n,
                sum(nums),
                g,
                flush=True,
            )


if __name__ == "__main__":
    run()
