"""14-node oriented check, including a second bridge coefficient enumeration."""

from itertools import product
from math import prod
from sums import POINTS
from corner_masks import C, Z
from ring import orbit, charges, thermal as charge, check
from cross_cube import N, GRID, transform, contract, boundary
from cross_sector_heat import recover
from flint import arb, ctx, fmpz_mat


def cylinder(t, values):
    # Here the short direction is xa. On side (x,b,C,a) flip x and b.
    D = {k: (v, 0 if (k[0] + k[1]) % 2 else v) for k, v in values.items()}
    H, w, e0, d0 = transform(D, t, 0)
    E, v, e1, d1 = transform(D, t, 1)
    check(w == v, "weights")
    diagonal = boundary(H, w)[0]
    edge = boundary(E, w)[1]
    # Sum all fixed b,c,B,C entries; no inversion shortcut.
    value = 0
    for b, c, B, U in product(range(N), repeat=4):
        outer = w[b] * w[c] * w[B] * w[U]
        side = fmpz_mat(
            N, N, [x * y for x, y in zip(edge[b, U], edge[c, B], strict=True)]
        )
        r = diagonal[b, c].transpose() * side
        h = side * diagonal[U, B].transpose()
        value += outer * int(
            sum(x * y for x, y in zip(r.entries(), h.entries(), strict=True))
        )
    M = arb(value) / GRID**14 + (e0 + d0) ** 2 * (e1 + d1) ** 4 - d0**2 * d1**4
    return M.root(4) ** 9


def traces(t, z, k):
    data, side, rows = {}, {}, []
    for a, basis in sorted(charges().items()):
        A, B, P = charge(a, basis, t, z, include_two=True)
        rows.append(" ".join(map(str, (*a, len(basis), A, B, P))))
        for h in orbit(a):
            check(h not in data, "orbit")
            data[h] = ((A + P + 1) // 2, B)
            side[h] = (17 * A + 10 * P + 26) // 27
    check(
        "\n".join(rows) + "\n" == (Z / "response" / f"case{k}.txt").read_text(),
        "coefficients",
    )
    bounds = contract([transform(data, t, i) for i in range(2)])
    r, d = bounds[0, 0].root(6), bounds[3, 0].root(6)
    for (m, h), w in bounds.items():
        if (m, h) in ((0, 0), (3, 0)):
            continue
        j = 2 * m + h
        check(w > 0 and w < r ** (6 - j) * d**j, "mixed")
    costs = [(r + arb(i) / 36 * d).root(4) for i in (18, 10, 6, 4, 2, 1, 0)]
    empty = others = arb(0)
    ratio = arb(2) / 3
    for row in (C / "profile.txt").read_text().splitlines():
        *e, q, n = map(int, row.split())
        area = 54 - sum(e)
        v = (
            n
            * prod(a**b for a, b in zip(costs, e, strict=True))
            * (ratio**q * d ** (4 * area)).root(16)
        )
        if area:
            others += v
        else:
            empty += v
    twist = cylinder(t, side)
    return empty, others, twist


def main(points=POINTS):
    ctx.prec = 192
    vac = [recover("A", j, 8)[0] for j in range(3)]
    for k, x, a, b in points:
        t, u = arb(x) / 100, arb(k) / 10
        z = u - arb(119) * (u - t) / 100
        check(z**2 < 3 and 0 < z < t < u, "time")
        e, r, twisted = traces(t, z, k)
        w = (54 * (u - t) * arb(120682) / 1000000 - 447 * u / 100).exp()
        print(
            k,
            "empty nonempty twisted-empty",
            *(g.str(12) for g in (w * e, w * r, w * twisted)),
            flush=True,
        )

        def form(M):
            return sum(arb(y) * (z / t) ** (i + j) for (i, j), y in M.items())

        for j, (_, norm, H, W) in enumerate(vac):
            vacuum = ((z * form(W) - t * form(H)) / form(norm)).exp()
            full = w * (r + e - vacuum)
            plus = w * (r + (e + twisted) / 2 - vacuum)
            check(0 < plus < full and 100 * full < a and 100 * plus < b, "cap")
            print("case", k, j, full.str(12), plus.str(12), flush=True)
    print("PASS independent charge sums, 14-node cubes, cylinders and three shifts")


if __name__ == "__main__":
    main()
