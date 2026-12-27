"""Leading coefficient of the magnetic center twist on an L-by-L sheet.

One DP uses integer common denominators and all translations and D4. A second,
for L<=4, pins a plaquette and uses reversed event sets with no orbit quotient.
"""

import argparse
from array import array
from fractions import Fraction as F
from functools import cache
from math import factorial, lcm


def guard(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def evaluate(L):
    if not 2 <= L <= 5:
        raise ValueError("implemented sizes 2..5")
    area = L * L
    full = (1 << area) - 1
    ids = array("I", [0]) * (full + 1)
    states = [1]
    M = lcm(*range(1, 2 * area + 1))
    first = sum(1 << (i * L) for i in range(L))

    def right(z):
        return ((z << 1) & (full ^ first)) | ((z >> (L - 1)) & first)

    def down(z):
        return ((z << L) & full) | (z >> (area - L))

    reflected = []
    for swap in (False, True):
        for dx in (-1, 1):
            for dy in (-1, 1):
                shifts = []
                for i in range(area):
                    a, b = divmod(i, L)
                    if swap:
                        a, b = b, a
                    shifts.append(1 << ((dx * a % L) * L + dy * b % L))
                reflected.append(shifts)
    for mask in range(1, full):
        if ids[mask]:
            continue
        i = len(states)
        cut = (mask ^ right(mask)).bit_count() + (mask ^ down(mask)).bit_count()
        subbits = []
        t = mask
        total = 0
        while t:
            b = t & -t
            subbits.append(b.bit_length() - 1)
            k = ids[mask ^ b]
            guard(k != 0 or mask == b, "uncomputed predecessor")
            total += states[k]
            t -= b
        states.append((M // cut) * total)
        for action in reflected:
            z = sum(action[b] for b in subbits)
            for _ in range(L):
                for _ in range(L):
                    guard(ids[z] in (0, i), "orbit overlap")
                    ids[z] = i
                    z = right(z)
                z = down(z)
    value = F(states[ids[full - 1]], 4 * (3 * M) ** (area - 1))
    return value, len(states)


def unquotiented(L):
    n = L * L
    sites = list(range(n))
    bonds = []
    for i in sites:
        x, y = divmod(i, L)
        bonds.extend([(i, x * L + (y + 1) % L), (i, ((x + 1) % L) * L + y)])

    @cache
    def contribution(seen):
        if not seen:
            return F(1)
        cut = sum(((seen >> a) ^ (seen >> b)) & 1 for a, b in bonds)
        return F(4, 3 * cut) * sum(contribution(seen ^ (1 << i)) for i in sites if (seen >> i) & 1)

    # Pin the last arrival. Reverse time gives the same sum as pinning the first.
    v = contribution((1 << (n - 1)) - 1) / 4**n
    contribution.cache_clear()
    return v


def bounds(L):
    m = L**2
    lo = F((m - 1) ** (m - 1), (3 ** (m - 1)) * factorial(m - 1) * 4**m)
    hi = F(4 * (m - 1), 3 * m) ** (m - 1) / (m * 4**m)
    return lo, hi


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("L", nargs="*", type=int, default=[2, 3, 4, 5])
    print("L orbits(incl empty,excl full) sheet_coefficient exact  lower  upper  decimal  area_root")
    for L in ap.parse_args().L:
        c, n = evaluate(L)
        if L <= 4:
            guard(c == unquotiented(L), "independent recurrence")
        a, b = bounds(L)
        guard(a <= c <= b, "analytic checks")
        print(L, n, c, a, b, "%.12g" % c, "%.9f" % float(c) ** (1 / (L * L)), flush=True)
