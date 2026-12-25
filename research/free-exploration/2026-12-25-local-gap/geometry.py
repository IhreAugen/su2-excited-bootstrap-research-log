"""Connected face sets, including vertex contacts and both cube completions."""
from itertools import permutations, product, combinations
from functools import lru_cache

ROOT = ((0, 0, 0), 0, 1)


def move(x, i, s=1):
    return tuple(v+s*(k == i) for k, v in enumerate(x))


def sides(p):
    x, i, j = p
    return ((x, i), (move(x, i), j), (move(x, j), i), (x, j))


def touching(edge):
    x, i = edge
    for j in range(3):
        if j != i:
            for base in (x, move(x, j, -1)):
                yield (base, min(i, j), max(i, j))


@lru_cache(None)
def neighbors(p):
    return frozenset(q for e in sides(p) for q in touching(e)) - {p}


def signed_loops(faces):
    edges = sorted({e for p in faces for e in sides(p)})
    loops = [tuple(s*(1+edges.index(e)) for s, e in zip((1,1,-1,-1), sides(p)))
             for p in faces]
    return edges, loops


def images(faces):
    for axes in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            transformed = []
            for x, i, j in faces:
                y = tuple(signs[k]*x[a]-int(a in (i,j) and signs[k]<0)
                          for k, a in enumerate(axes))
                transformed.append((y, *sorted([axes.index(i), axes.index(j)])))
            for y, i, j in transformed:
                if (i, j) == (0, 1):
                    yield tuple((tuple(a-b for a, b in zip(x, y)), k, l)
                                for x, k, l in transformed)


def classes(n):
    """One representative per space group orbit and all its source placements."""
    sets = {(ROOT,)}
    for _ in range(n-1):
        sets = {tuple(sorted(C+(q,))) for C in sets for p in C
                for q in neighbors(p) if q not in C}
    while sets:
        C = min(sets)
        placements = {}
        for image in images(C):
            placements[tuple(sorted(image))] = image
        if not placements.keys() <= sets:
            raise RuntimeError('orbit overlap')
        sets.difference_update(placements)
        yield C, list(placements.values())


def closed_surfaces():
    """Choose one neighbor per side. For six distinct faces there is at
    least one neighbor per side and one unused face after making the choices.
    """
    choices = [sorted(set(touching(e))-{ROOT}) for e in sides(ROOT)]
    for four in product(*choices):
        boundary = set(sides(ROOT))
        for p in four:
            boundary.symmetric_difference_update(sides(p))
        if len(boundary) == 4:
            for q in touching(min(boundary)):
                if q not in four+(ROOT,) and set(sides(q)) == boundary:
                    yield (ROOT, *four, q)
