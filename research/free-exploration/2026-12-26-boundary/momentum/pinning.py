"""Exact finite checks of the selection lemma and the two-marker packing bound."""
from itertools import combinations, product
from collections import Counter
from math import prod


def require(test, name):
    if not test:
        raise ValueError(name)


def group(sizes):
    points = tuple(product(*map(range, sizes)))

    def add(x, y):
        return tuple((a+b) % L for a, b, L in zip(x, y, sizes))

    return points, add


def select(sizes, patterns, D):
    """Uniform mixture of translates. Every pattern has a translate in D.
    Compute conditional probabilities by counting rows with multiplicity.
    """
    points, add = group(sizes)
    M = len(points)
    samples = []
    for S in patterns:
        shifts = [frozenset(add(x, t) for x in S) for t in points]
        require(any(row <= D for row in shifts), 'reference misses a pattern')
        samples += shifts
    A = set()
    counts = []
    while True:
        rows = [S for S in samples if A <= S]
        shifts = [g for g in points if all(add(x, g) in D for x in A)]
        require(rows and shifts, 'empty conditioning')
        hits = Counter(x for S in rows for x in S)
        good = {x for x in points if 2*sum(add(x, g) in D for g in shifts) >= len(shifts)}
        require(len(good) <= 2*len(D), 'two-count inequality')
        if counts:
            require(2*len(shifts) < counts[-1], 'halving')
        counts.append(len(shifts))
        bad = [x for x in points if x not in good and 4*M*hits[x] >= len(rows)]
        if not bad:
            break
        A.add(max(bad, key=hits.get))
    kept = sum(S <= good for S in rows)
    require(4*kept >= 3*len(rows), 'conditional mass')
    require(len(A) <= (M-1).bit_length(), 'number selected')
    require(len(rows)*(4*M)**len(A) >= len(samples), 'probability')
    return len(A), counts, kept, len(samples), len(good)


def all_patterns():
    tested, depth = 0, 0
    for m in range(4, 13):
        for size in range(1, (m-1)//2+1):
            for rest in combinations(range(1, m), size-1):
                S = [(i,) for i in (0,)+rest]
                result = select((m,), [S], set(S))
                require(result[0] >= 1, 'pin absent')
                depth = max(depth, result[0])
                tested += 1
    print('all rooted sparse ring patterns', tested, 'max selected', depth)


def packing(m, Y, R):
    """Check the sum of event projections in the complete occupation basis,
    independently of the amplitudes within the events.
    """
    def mask(S):
        return sum(1 << (i % m) for i in set(i % m for i in S))

    def shift(bits, i):
        return ((bits << i) | (bits >> (m-i))) & ((1 << m)-1)

    L = mask(range(-R, R+1))
    Z = mask(x+j for x in Y for j in range(-R, R+1))
    Y = mask(Y)
    require(Y & L == L, 'pin outside set')
    good = [(shift(L, i), shift(L, j))
            for i in range(m) for j in range(m)
            if not shift(Z, i) & shift(Z, j)]
    require(len(good) >= m*(m-Z.bit_count()**2), 'bad shifts')
    norm = 0
    for occupied in range(1 << m):
        if occupied.bit_count() <= 2*Y.bit_count():
            t = sum(1 for a, b in good if occupied & a and occupied & b)
            norm = max(norm, t)
            require(t <= (occupied.bit_count()*L.bit_count())**2, 'event sum')
    bound = (2*Y.bit_count()*L.bit_count())**2
    print('packing', m, 'patterns', 1 << m, 'good pairs', len(good),
          'max multiplicity', norm, 'bound', bound)


def leakage_example():
    # A rank-two subspace where one reference draw cannot see both orbits.
    m = 29
    points, add = group((m,))
    patterns = [[(x,) for x in S] for S in [[0, 1, 5], [0, 3, 10]]]
    for a, b in [(0, 1), (1, 0)]:
        require(all(not {add(x, y) for x in patterns[a]} <= set(patterns[b])
                    for y in points), 'incompatible samples')
    print('mixed example', select((m,), patterns, set(patterns[0]+patterns[1])))


def main():
    all_patterns()
    leakage_example()
    for sizes in [(7, 7, 7), (8, 6, 9), (11, 10, 6)]:
        S = [(i, 0, 0) for i in range(sizes[0])] + [(1, 2, 2), (3, 4, 1)]
        T = [(2, i, 1) for i in range(sizes[1])] + [(4, 0, 0)]
        result = select(sizes, [S, T], set(S+T))
        print('torus', sizes, 'M', prod(sizes), 'steps, shifts, kept, total, size', result)
    packing(13, [0], 0)
    packing(15, [0, 2, 5], 0)
    packing(16, [0, -1, 1], 1)


if __name__ == '__main__':
    main()
