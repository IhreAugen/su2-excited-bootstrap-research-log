"""Propose first-corner witnesses for all closed-set symmetries."""

from itertools import product

dims = (2, 3, 3)
verts = list(product(*[range(x) for x in dims]))


def rev(v, i):
    p = list(verts[v])
    p[i] = (p[i] - 1) % dims[i]
    return verts.index(tuple(p))


def closures():
    # Defects dual to nearest-neighbour spin walls. Face (i,d) is normal d and contains i as base vertex.
    star = [0] * 18
    seam = [0] * 3
    for i in range(18):
        for d in range(3):
            b = 1 << (3 * i + d)
            star[i] |= b
            star[rev(i, d)] |= b
            if verts[i][d] == 0:
                seam[d] |= b
    basis = star[1:] + seam
    m = 0
    yield m
    for i in range(1, 1 << 20):
        m ^= basis[(i & -i).bit_length() - 1]
        yield m


def symmetries():
    for s, h, t in product(((0, 1, 2), (0, 2, 1)), product((1, -1), repeat=3), verts):
        p = []
        for v, d in product(verts, range(3)):
            w = tuple(
                (h[i] * v[a] + t[i] - (h[i] < 0 and a != d)) % dims[i]
                for i, a in enumerate(s)
            )
            p.append(1 << (3 * verts.index(w) + s.index(d)))
        yield p


def orbits():
    allsets = set(closures())
    maps = list(symmetries())
    for mask in sorted(allsets, key=lambda x: (x.bit_count(), x)):
        if mask not in allsets:
            continue
        bits = [i for i in range(54) if mask >> i & 1]
        same = {sum(p[i] for i in bits) for p in maps}
        if not same.issubset(allsets):
            raise ArithmeticError("orbit")
        allsets.difference_update(same)
        yield mask, len(same)
    if allsets:
        raise ArithmeticError("unused")


if __name__ == "__main__":
    for m, n in orbits():
        print(m, n, flush=True)
