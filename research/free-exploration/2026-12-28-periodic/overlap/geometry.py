"""Electric shells on odd and even tori. Pure integer tests independent of the word tables."""

from collections import Counter, defaultdict
from itertools import product, combinations


def verify(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def torus(L):
    def step(v, j):
        return tuple((x + (k == j)) % L for k, x in enumerate(v))

    sites = list(product(range(L), repeat=3))
    edges = [(x, step(x, j)) for x in sites for j in range(3)]
    num = {e: 1 << i for i, e in enumerate(edges)}
    links = defaultdict(list)
    seams = [0] * 3
    for i, (x, y) in enumerate(edges):
        links[x].append((y, 1 << i))
        links[y].append((x, 1 << i))
        for axis in range(3):
            if x[axis] == L - 1 and y[axis] == 0:
                seams[axis] |= 1 << i
    squares = set()
    for v in sites:
        for a, b in combinations(range(3), 2):
            va, vb = step(v, a), step(v, b)
            z = step(va, b)
            p = num[v, va] | num[v, vb] | num[va, z] | num[vb, z]
            verify(p.bit_count() == 4, "degenerate face")
            squares.add(p)
    verify(len(squares) == len(edges), "square count")

    def flux(p):
        return tuple((p & s).bit_count() % 2 for s in seams)

    loops = defaultdict(set)

    def walk(start, x, seen, mask):
        for y, e in links[x]:
            if e & mask:
                continue
            m = mask | e
            if y == start:
                loops[len(seen)].add(m)
            elif y not in seen and len(seen) < 5:
                walk(start, y, seen | {y}, m)

    for x in sites:
        walk(x, x, {x}, 0)
    verify({p for p in loops[4] if not any(flux(p))} == squares, "neutral four-cycles")
    verify(all((p & q).bit_count() <= 1 for p, q in combinations(squares, 2)), "face overlap")
    print(
        "L",
        L,
        "short cycles",
        sorted((k, len(v)) for k, v in loops.items()),
        "plaquettes",
        len(squares),
    )
    if L == 4:
        verify(len(loops[4]) == 240 and not loops[3] and not loops[5], "even torus")
        negate = sum(
            1 << i
            for i, (v, w) in enumerate(edges)
            if sum(v[: next(j for j in range(3) if v[j] != w[j])]) % 2
        )
        verify(all((p & negate).bit_count() % 2 for p in squares), "staggered sign")
        return

    verify(len(loops[3]) == 27 and len(loops[4]) == 81, "odd torus")
    parities = set()
    for lne in loops[3]:
        verify(sum(flux(lne)) == 1, "one winding")
        modes = Counter()
        for p in squares:
            m = lne ^ p
            verify(m not in loops[3] and m not in parities, "off-diagonal parity")
            parities.add(m)
            verify(flux(m) == flux(lne), "flux preservation")
            if p & lne:
                verify(m.bit_count() == 5, "shared link")
                modes[15] += 1
                modes[23] += 3
            else:
                verify(m.bit_count() == 7, "disjoint")
                modes[21] += 4
        verify(modes == {15: 12, 21: 276, 23: 36}, "line weights")
    print("line-face parity classes", len(parities), "16 times weight at 4h", sorted(modes.items()))


if __name__ == "__main__":
    torus(3)
    torus(4)
