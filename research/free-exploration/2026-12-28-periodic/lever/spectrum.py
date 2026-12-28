"""Trial energy, support interpolants, the mass on the short box and its complete thermal trace."""

from functools import cache
from operator_rows import HERE, Q, BASE, LOWER, REFERENCE, UPPER, KINDS, targets, need
from trace_bound import counts, data, r, bilinear, up, RHO, M
from combined import trial
import csv

# Minimum of h on the nonconstant sector and after removing q<=6,12,27.
INITIAL = (Q(3, 2), Q(9, 4), Q(15, 4), Q(7), Q(1))
SHAPE = ["0", ".000735", ".002128", ".003385", ".001447", ".018258", ".080785", ".255858"]


@cache
def energy():
    (_, N, H, W), _ = data()
    v = trial(7, SHAPE)
    return (r * bilinear(W, v, v) - bilinear(H, v, v) - LOWER * r * r * bilinear(N, v, v)).drop(2)


@cache
def grid():
    path = HERE.parent / "cube2" / "bounds.csv"
    with path.open() as f:
        reference = [Q(t["upper"]) for t in csv.DictReader(f) if Q(t["lambda"]) == REFERENCE]
    need(reference == [UPPER] and 0 < BASE < LOWER, "comparison")
    table = {tag: [(Q(0), a)] for tag, a in zip(KINDS, INITIAL, strict=True)}
    for R, k, v in targets():
        need(table[k][-1][0] < R < REFERENCE, "ascending")
        table[k].append((R, v))
    last = table["gap"][-1][0]
    need(len(table["gap"]) >= 2 and min(energy().bernstein(last)) > 0, "Rayleigh")
    need(last >= table["ramp"][-1][0] > 0, "domain")
    return table


@cache
def lower(R, key):
    """Minimum of the lower parabolas over the entire interval [0,R]."""
    rows = grid()[key]
    need(0 <= R <= rows[-1][0], "range")
    value = rows[0][1]
    cost = BASE / 3 if key == "ramp" else LOWER
    for (a, m), (b, n) in zip(rows, rows[1:]):
        if R <= a:
            break
        # Affine interpolation of unshifted operator minus the cost of restoring the shift.
        u = b - a
        s = max(Q(0), min(R - a, u, (u + (m - n) / (cost * u)) / 2))
        value = min(value, m + (n - m) * s / u - cost * s * (u - s))
    need(value > 0, "support", R, key)
    return value


def support(R, q):
    return (lower(R, "ramp") * min(q, 37) + (1 - R / REFERENCE) * max(0, q - 37)) / 4


@cache
def multiplicities():
    grouped, c, D = counts()
    cut = 0
    for line in (HERE.parent / "filters" / "census.txt").read_text().splitlines():
        _, q, _, _, d = map(int, line.split())
        if q <= 6:
            cut += d
    need(0 < cut < grouped[0], "split")
    return (cut, grouped[0] - cut, *grouped[1:]), c, D


@cache
def floors(R):
    rate = 1 - R / REFERENCE
    need(2 * LOWER * R <= (54 * UPPER + Q(37, 4)) / REFERENCE, "decrease")
    values = [lower(R, k) for k in KINDS[:-1]]
    values += [rate * j / 4 + LOWER * R * R - 54 * UPPER * R / REFERENCE for j in [37, 38, 39]]
    need(values == sorted(values) and values[0] > 0, "order", R)
    return tuple(values)


def tail(R, T):
    R, T = Q(R), Q(T)
    beta = floors(R)
    mult, c, D = multiplicities()
    values = [n * up(b * T) for n, b in zip(mult, beta[:-1], strict=True)]
    z = up(3 * T * (1 - R / REFERENCE) / 4)
    need(T > 0 and 0 < z <= RHO, "thermal ratio", R, T)
    series = sum(c[k] * z ** (k - 13) for k in range(13, M)) + D * z ** (M - 13) / RHO**M
    return tuple(values + [series * up(beta[-1] * T)])


if __name__ == "__main__":
    end = grid()["gap"][-1][0]
    print("Rayleigh", end, "floor_x1e12", min(energy().bernstein(end)) * 10**12 // 1)
    print("multiplicities", *multiplicities()[0])
    print("R lower on [0,R]")
    for R, _ in grid()["gap"][1:]:
        print(R, lower(R, "gap"))
    print("R T floors (gap gt6 gt12 gt27 q37 q38 q39) neutral_slope ceil_heat_x1e12")
    for (R, _), T in zip(grid()["ramp"][1:], [10, 11, 13, 15, 19, 25], strict=True):
        print(R, T, *floors(R), lower(R, "ramp"), -(-sum(tail(R, T)) * 10**12 // 1))
