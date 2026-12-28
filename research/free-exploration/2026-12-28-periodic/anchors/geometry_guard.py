"""Check the line multiplicity against actual edges and retain the unsuccessful coarse mesh."""

from itertools import product
from obstruction import Q, need, low, exponential, SCALE, EARLY


def populations(sides):
    sites = list(product(*(range(h) for h in sides)))
    result = []
    for i, L in enumerate(sides):
        seen = set()
        lines = 0
        for point in sites:
            if point[i]:
                continue
            lines += 1
            for a in range(L):
                y = list(point)
                y[i] = a
                edge = (tuple(y), i)
                need(edge not in seen, "overlap")
                seen.add(edge)
        need(len(seen) == len(sites) and L * lines == len(sites), "line coverage")
        result.append(lines)
    return result


def margin(i, count):
    u = Q(i, 100)
    v = u + Q(1, 100)
    w = Q()
    for length, c in zip((2, 3, 3), count, strict=True):
        g = Q(3 * length, 4)
        w += max(low(g * v), c * low(g * max(v, Q(6, length))))
    return 3 * (EARLY * u + w) / 2 - Q(exponential(Q(".839") * u)[1], SCALE)


if __name__ == "__main__":
    A = populations((2, 3, 3))
    B = populations((3, 3, 3))
    print("A", *A, "B", *B)
    need(A == [9, 6, 6] and B == [9, 9, 9], "transverse geometry")
    print("coarse grid floors_x1e12")
    for counts in [B, A]:
        val, i = min((margin(i, counts), i) for i in range(600))
        need((val < 0 if counts == A else val > 0), "control")
        print(
            "invalid geometry" if counts == B else "correct geometry, proof fails", val * 10**12 // 1, i
        )
