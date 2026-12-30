"""Independent computation using explicit character subsets, full permutation
orbits, integer bounds on primitive Arb calls, and hulls by all chords."""

from itertools import product, permutations, combinations
from math import isqrt
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
import sys
from flint import ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "characters"))
from orthogonal import LEVELS, B, filt, perm, need
from axes import CAP, T0, COSTS, SHIFT
from paritysum import job

ctx.prec = 320
UNIT = 10**18
codes = range(8)
pairlist = [(0, 1), (0, 2), (1, 2)]


def matrix(twist):
    rows = [0] * 3
    for (i, j), t in zip(pairlist, twist, strict=True):
        if t:
            rows[i] += 2**j
            rows[j] += 2**i
    return rows


def shifts():
    cases = 0
    for side in ((2, 2, 4), (2, 3, 6), (2, 2, 8), (2, 3, 8)):
        sites = list(product(*(range(k) for k in side)))

        def step(v, i, t=1):
            z = list(v)
            z[i] = (z[i] + t) % side[i]
            return tuple(z)

        for twist in product([0, 1], repeat=3):
            M = matrix(twist)
            for axis in range(3):

                def flip(v, j):
                    return int(v[axis] == 1 and v[j] == 0 and (M[axis] >> j) & 1)

                for v in sites:
                    for j in range(3):
                        need(
                            sum(flip(step(v, axis, d), j) for d in range(side[axis]))
                            % 2
                            == int(v[j] == 0 and (M[axis] >> j) & 1),
                            "period",
                        )
                    for k, (i, j) in enumerate(pairlist):

                        def active(z):
                            return int(z[i] == 0 and z[j] == 0 and twist[k])

                        change = (
                            flip(v, i)
                            ^ flip(step(v, i), j)
                            ^ flip(step(v, j), i)
                            ^ flip(v, j)
                        )
                        need(active(v) ^ change == active(step(v, axis, -1)), "seam")
                        cases += 1
    print("face signs after shifting", cases)


@cache
def subsets(g, twist, mask):
    # Enumerate every whole-character prefix. A basis need not be selected.
    chars = [k for k in range(1, 8) if filt(g, k) > 0]
    M = matrix(twist)
    seats = {
        k: 1 + int(any((mask >> i) & 1 and filt(k, row) < 0 for i, row in enumerate(M)))
        for k in chars
    }
    best = {(): 0}
    for h in range(len(chars) + 1):
        for S in combinations(chars, h):
            annihilator = tuple(z for z in codes if all(filt(c, z) > 0 for c in S))
            a = 1 + sum(seats[k] for k in S)
            best[annihilator] = min(best.get(annihilator, 100), a)
    return list(best.items())


def hull(masses):
    # Concave majorant via the chords over earlier maxima clipped at total.
    n = max(masses)
    last = masses[n]
    y = [min(last, max(w for k, w in masses.items() if k <= l)) for l in range(n + 1)]
    values = []
    for k in range(n + 1):
        v = max(
            Q(y[i] * (j - k) + y[j] * (k - i), j - i)
            for i in range(k + 1)
            for j in range(max(i + 1, k), n + 1)
        )
        values.append(v)
    out = Q()
    for a, b in zip(values, values[1:]):
        v = b - a
        need(v >= 0)
        root = isqrt(v.numerator * UNIT * v.denominator) // v.denominator
        need(root**2 <= v * UNIT < (root + 1) ** 2)
        out += v * (root + 1)
    return -(-out.numerator // (UNIT * out.denominator))


def bound(x, hi):
    a = (B(UNIT) * x).ceil() if hi else (B(UNIT) * x).floor()
    v = a.unique_fmpz()
    need(v is not None, "arb grid", x)
    return int(v)


@cache
def inputdata(u, m):
    lo, hi = map(B, COSTS[m.bit_count()])
    vu = bound((hi * B(u)).exp(), True)
    rem = bound(B(CAP) - (lo * B(T0)).exp(), True)
    hpre = []
    items = []
    for s, row in enumerate(LEVELS):
        hpre.append(bound((-B(row[-1][1]) * B(u - T0)).exp(), True))
        for (k, v), (l, _) in zip(row, row[1:]):
            items.append(
                (
                    s,
                    l - k,
                    bound((-B(v) * B(u)).exp(), True),
                    bound((-B(v) * B(T0)).exp(), False),
                )
            )
    neg = (
        bound((B(u) * (lo - B("1.5"))).exp(), False),
        bound((lo * B(T0) - 4).exp(), False),
    )
    return vu, rem, hpre, items, neg


@cache
def linear(u, m, row):
    v, r, t, g, (late, early) = inputdata(u, m)
    price = max(z * p for z, p in zip(row, t, strict=True))
    earnings = row[0] * v * UNIT
    left = r
    for s, n, L, E in g:
        if row[s] * L * UNIT > price * E:
            earnings += row[s] * L * UNIT * n
            left -= E * n
    for s in codes:
        if s.bit_count() == 1 and not (m & ~s) and row[s] <= 0:
            earnings += row[s] * 4 * late * UNIT
            left -= early * 4
    need(left >= 0)
    return -(-(earnings + left * price) // (48 * UNIT))


@cache
def column(i, e, t, H):
    # Normalize to a fixed m within each weight. All rotations producing
    # the original m are enumerated. Each column holds three eight-tuples.
    items = [[0] * 8 for _ in range(3)]
    for k in H:
        m = (k & 3) + 4 * i
        f = e + 2 * t + (k & 4)
        num = m.bit_count() - i
        ref = (0, 1, 3)[num] + 4 * i
        maps = [p for p in permutations(range(3)) if perm(ref, p) == m]
        v = 48 // (len(H) * len(maps))
        need(v * len(H) * len(maps) == 48)
        for s in codes:
            items[num][s] += v * sum(filt(f, perm(s, p)) for p in maps)
    # Each triple has coordinate magnitude at most 4*48 when summed.
    return tuple(tuple(a) for a in items)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


@cache
def patterns(i, j, b, fs, mask):
    empty = (0,) * 8
    result = {(0, empty, empty, empty)}
    for e, t in fs:
        new = set()
        for H, n in subsets(j + 2 * b, (i, e, t), mask):
            a0, a1, a2 = column(i, e, t, H)
            for k, y0, y1, y2 in result:
                new.add((k + n, add(y0, a0), add(y1, a1), add(y2, a2)))
        result = new
    return result


@cache
def directsum(u, i, j, b, fs, mask):
    masses = {0: 0}
    for k, x0, x1, x2 in patterns(i, j, b, fs, mask):
        atom = (
            linear(u, 4 * i, x0) + linear(u, 4 * i + 1, x1) + linear(u, 4 * i + 3, x2)
        )
        masses[k] = max(masses.get(k, 0), atom)
    return hull(masses)


@cache
def lifted(u, a, b, p, L, R):
    masses = {0: 0}
    choices = [subsets(a, (b, e, 0), R) for e in range(p + 1)]
    for sequence in product(*choices):
        idx = sum(k for H, k in sequence)
        # Sum the eight horizontal levels of the rational coefficients.
        z = 0
        for i, j in product(range(2), repeat=2):
            for v in range(1, 9):
                terms = tuple(
                    (e, t)
                    for e, (H, n) in enumerate(sequence)
                    for t in (0, 1)
                    if i + 2 * j + 4 * t in H and len(H) * v <= 8
                )
                if terms:
                    z += directsum(u, i, j, b, terms, L)
        masses[idx] = max(masses.get(idx, 0), (z + 7) // 8)
    return hull(masses)


@cache
def direct(u, j, p, L=7, R=5):
    v = min(
        lifted(u, a, b, p, L, R) for a, b in product(range(2), repeat=2) if a + b == j
    )
    return B(Q(v, UNIT * (1 + p))) * ((B("0.03") - B(SHIFT[j])) * B(u)).exp() - 1


def propagate(t, u, j, p):
    # All nine individual lower rates and a separate uniform tail.
    mass = direct(u, j, p)
    roots = [[0, 3, 3], [1, 1, 4]]
    rates = []
    if not p:
        for a, b in product(roots[int(j >= 1)], roots[int(j >= 2)]):
            rates.append(Q(job(2 + a + b)[0][3], 10**5) + SHIFT[j])
    values = []
    for c in set(rates + [Q(".5089") + SHIFT[j]]):
        h = (-B(c) * B(t - u)).exp()
        val = mass * h + sum(
            (-B(t) * B(r)).exp() - h * (-B(u) * B(r)).exp() for r in rates if r < c
        )
        values.append(val)
    lo = values[0]
    for v in values[1:]:
        lo = lo.min(v)
    return lo


def main():
    shifts()
    for l, r in [(0, 0), (7, 0), (0, 5), (7, 5)]:
        print(
            "T6 control",
            l,
            r,
            *(direct(Q(6), 0, p, l, r).str(14) for p in (0, 1)),
            flush=True,
        )
    for j, u in enumerate(map(Q, ["10.13", "10.42", "10.77"])):
        q = (1 + direct(u, j, 1)).log() / B(u) + B(Q("4.47") + SHIFT[j])
        print("pressure x1e9", j, (q * 10**9).ceil().unique_fmpz(), flush=True)
    for u in map(Q, ["5", "5.5", "6", "7.499", "7.797"]):
        for j in range(3):
            print(
                "direct x1e12",
                str(u),
                j,
                *((direct(u, j, p) * 10**12).ceil().unique_fmpz() for p in (0, 1)),
            )
    for p, (s, k, t) in enumerate([("7.797", 13113, ".020"), ("7.499", 15232, ".003")]):
        for n in (k - 1, k):
            vals = [propagate(Q(n, 1000), Q(s), j, p) for j in range(3)]
            if n == k:
                need(all(z < B(t) for z in vals))
            else:
                need(any(z > B(t) for z in vals))
            print("dual", p, n, *(z.str(15) for z in vals))
    print("PASS")


if __name__ == "__main__":
    main()
