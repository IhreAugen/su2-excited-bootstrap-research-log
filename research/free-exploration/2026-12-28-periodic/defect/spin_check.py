"""Independent nested SU(2) spin projection of the local decorations.

Work on 4 or 6 qubits in the singlet sector. No coordinate heat recursion,
quaternion multiplication or precomputed angular coefficients.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def pairings(seq):
    if not seq:
        yield ()
    else:
        for k, q in enumerate(seq[1:], 1):
            for rest in pairings(seq[1:k] + seq[k + 1 :]):
                yield ((seq[0], q),) + rest


def singlet(pairs):
    result = {}
    for bits in product((0, 1), repeat=len(pairs)):
        key = sum(1 << p[i] for i, p in zip(bits, pairs, strict=True))
        result[key] = (-1) ** sum(bits)
    return result


def inner(a, b):
    return sum(v * b.get(i, 0) for i, v in a.items())


def filter_spin(v, m, d):
    """Apply 4J^2-d on the first m slots."""
    shift = m * (4 - m) - d
    out = Counter()
    for x, c in v.items():
        out[x] += shift * c
        for i, j in combinations(range(m), 2):
            y = x if not ((x >> i) ^ (x >> j)) & 1 else x ^ (1 << i) ^ (1 << j)
            out[y] += 4 * c
    return {x: v for x, v in out.items() if v}


@cache
def basis(n):
    # The first and last interior cut always carry spin 1/2.
    check(n in (4, 6), "size")
    paths = {}
    for pairs in pairings(tuple(range(n))):

        def split(v, m, prefix):
            if m == n - 1:
                key = prefix + (3,)
                w = paths.setdefault(key, v)
                check(inner(w, v) ** 2 == inner(w, w) * inner(v, v), "path multiplicity")
                return
            a, b = (3, 15) if m % 2 else (0, 8)
            for x, y in [(a, b), (b, a)]:
                w = filter_spin(v, m, y)
                if w:
                    check(not filter_spin(w, m, x), "spin")
                    split(w, m + 1, prefix + (x,))

        split(singlet(pairs), 2, (3,))
    check(len(paths) == (2 if n == 4 else 5), "singlet count")
    check(all(not inner(v, w) for v, w in combinations(paths.values(), 2)), "orthogonality")
    return paths


def lift(length, positions, rates):
    """Put local spin energies on the actual gaps between all events."""
    values = [0] * (length - 1)
    for k, d in enumerate(rates):
        for i in range(positions[k], positions[k + 1]):
            values[i] = d
    return tuple(values)


def wedge(size, slots):
    return tuple(sum(a <= k < b for a, b in slots) for k in range(size - 1))


def add(*args):
    return tuple(map(sum, zip(*args, strict=True)))


def multiply(a, b):
    out = Counter()
    for s, y in a.items():
        for t, z in b.items():
            out[add(s, t)] += y * z
    return {j: t for j, t in out.items() if t}


def inc(times, n):
    """Joint moment of the normalized increments in times."""
    flat = sorted(j for t in times for j in t)
    pairs = tuple((flat.index(a), flat.index(b)) for a, b in times)
    v = singlet(pairs)
    out = Counter()
    shift = tuple(-3 * x for x in wedge(n, times))
    for poles, w in basis(len(flat)).items():
        out[add(lift(n, flat, poles), shift)] += Q(inner(v, w) ** 2, inner(v, v) * inner(w, w))
    return {k: y for k, y in out.items() if y}


def deviation(left, H, n):
    m = inc((left, H), n)
    z = (0,) * (n - 1)
    m[z] = m.get(z, 0) - 1
    return {k: t for k, t in m.items() if t}


def transversal(left, right, H):
    out = Counter(inc((left, right, H), 6))
    for pair in combinations((left, right, H), 2):
        out.subtract(inc(pair, 6))
    out[(0,) * 5] += 2
    return multiply(out, {tuple(12 * a for a in wedge(6, (H,))): Q(1, 2)})


@cache
def marked(pair):
    """Terms on a plaquette link in the four-slot invariant subspace."""
    out = []
    keep = [i for i in range(6) if i not in pair]
    shifts = wedge(6, (pair,))
    for poles, v in basis(6).items():
        restricted = Counter()
        for key, c in v.items():
            x, y = [key >> i & 1 for i in pair]
            if x == y:
                continue
            k = sum(((key >> a) & 1) << j for j, a in enumerate(keep))
            restricted[k] += (1 if x else -1) * c
        if inner(restricted, restricted):
            out.append(
                (tuple(r - 3 * s for r, s in zip(poles, shifts)), restricted, Q(1, 2 * inner(v, v)))
            )
    for poles, v in basis(4).items():
        out.append((lift(6, keep, poles), v, -Q(1, inner(v, v))))
    return out


def repeated(left, right, F):
    def expand(t):
        labels = sorted(F + t)
        pair = tuple(labels.index(i) for i in t)
        return [(lift(8, labels, r), v, p) for r, v, p in marked(pair)]

    out = Counter()
    unmarked = [(lift(8, F, r), v, Q(1, inner(v, v))) for r, v in basis(4).items()]
    for (ri, u, a), (rj, v, b), (rh, h, c), (rk, k, d) in product(
        expand(left), expand(right), unmarked, unmarked
    ):
        # Trace around the plaquette of four rank-one matrices.
        c0 = inner(u, h) * inner(h, v) * inner(v, k) * inner(k, u)
        if c0:
            out[add(ri, rj, rh, rk)] += a * b * c * d * c0 / 16
    for split in pairings(F):
        densities = {tuple(12 * x for x in wedge(8, split)): Q(1, 16)}
        for h, k in product(split, repeat=2):
            out.subtract(multiply(multiply(deviation(left, h, 8), deviation(right, k, 8)), densities))
    return {k: t for k, t in out.items() if t}


def main():
    for n in (4, 6):
        print("qubits", n, "paths", sorted(basis(n)))
    # Independent enumeration by placing background events first.
    for n, name, expr in [(6, "side", transversal), (8, "self", repeated)]:
        samples = {}
        for F in combinations(range(n), n - 4):
            available = tuple(i for i in range(n) if i not in F)
            for left in combinations(available, 2):
                right = tuple(i for i in available if i not in left)
                value = expr(left, right, F)
                if value:
                    samples[left, right] = value
        from chambers import chamber

        other = {(left, right): v for left, right, v in chamber(name)}
        check(samples.keys() == other.keys(), ("chambers", name, len(samples), len(other)))
        for key, result in samples.items():
            if result != other[key]:
                raise ArithmeticError((key, result, other[key]))
        print(
            name,
            "nonzero",
            len(samples),
            "zero",
            len(list(combinations(range(n), 4))) * 6 - len(samples),
            "exactly matching exponential terms",
            sum(map(len, samples.values())),
            flush=True,
        )


if __name__ == "__main__":
    main()
