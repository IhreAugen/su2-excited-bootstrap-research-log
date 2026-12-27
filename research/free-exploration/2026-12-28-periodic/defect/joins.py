"""Close the three local insertions with finite chains of scalar overlaps.

Integrate the marked kernels directly, retaining their physical endpoint
orders; the Laplace rational transforms and the eigenvector are not used.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache, cache
from itertools import product
import argparse

from chambers import active, chamber, contact, guard, orders, pure, times


def local(name):
    if name == "adjacent":
        for left, right, H in orders(6):
            value = times(contact(6, left, right), contact(6, left, H), pure(6, H, 12, Q(6, 4)))
            if value:
                yield left, right, value
    else:
        yield from chamber(name)


def groups(name):
    """Each event is a tag 1 or 2 (test interval) or 0 (local insertion).
    The gap cost after each such event includes both marked densities.
    """
    out = Counter()
    for left, right, values in local(name):
        for exp, z in values.items():
            n = len(exp) + 1
            tag = tuple(1 if i in left else 2 if i in right else 0 for i in range(n))
            r = tuple(a + 12 * (i + j) for a, i, j in zip(exp, active(n, left), active(n, right)))

            def normal(word, pole):
                if word.index(2) < word.index(1):
                    word = tuple(3 - k if k else 0 for k in word)
                return tuple(zip(word, pole + (0,)))

            key = min(normal(tag, r), normal(tag[::-1], r[::-1]))
            out[key] += Q(z, 16)
    return {k: v for k, v in out.items() if v}


@cache
def moves(enter):
    choices = []
    bits = [1 << i for i in range(enter.bit_length()) if enter >> i & 1]
    for assignment in product(range(3), repeat=len(bits)):
        x = sum(b for b, k in zip(bits, assignment) if k == 0)
        y = sum(b for b, k in zip(bits, assignment) if k == 1)
        factor = 3 ** y.bit_count() * (-4) ** (len(bits) - (x | y).bit_count())
        choices.append((x, y, factor))
    return choices


def contract(words, m):
    last = 1 << (m + 1)
    middle = last - 2
    full = 2 * last - 1

    @lru_cache(300000)
    def rec(rest, base, live, done, low, high):
        if not rest and done == full:
            return Q(1)
        value = Q()
        fresh = full ^ (live | done)
        bits = middle & ~done
        nexts = []
        if rest:
            (tag, after) = rest[0]
            nexts.append((0 if not tag else (1 if tag == 1 else last), rest[1:], after))
        while bits:
            b = bits & -bits
            bits -= b
            nexts.append((b, rest, base))
        for b, suffix, rate in nexts:
            neighbor = (b >> 1) | (b << 1)
            ports = (b >> 1) | b
            if not b:
                choices = [(low, high, 1)]
                newlive, newdone = live, done
            elif b & live:
                if neighbor & fresh:
                    continue
                newlive, newdone = live ^ b, done | b
                choices = [(low & ~ports, high & ~ports, 1)]
            else:
                if neighbor & done:
                    continue
                newlive, newdone = live | b, done
                enter = ports & newlive & (newlive >> 1)
                choices = [(low | u, high | v, z) for u, v, z in moves(enter)]
            temp = Q()
            for u, v, z in choices:
                val = rec(suffix, rate, newlive, newdone, u, v)
                if not val:
                    continue
                h = rate + 12 * (middle & newlive).bit_count() + 2 * v.bit_count() - 6 * u.bit_count()
                if suffix or newdone != full:
                    guard(h > 0, ("free gap", b, suffix, rate, newlive, newdone, u, v))
                    val *= Q(4, h)
                temp += val * z
            if b & fresh:
                enter = ports & newlive & (newlive >> 1)
                temp /= 4 ** enter.bit_count()
            value += temp
        return value

    val = (
        sum(
            q * rec(key, 0, 0, 0, 0, 0)
            for key, q in sorted(words.items(), key=lambda pair: pair[0][::-1])
        )
        / 4**m
    )
    rec.cache_clear()
    return val


def compute(sizes):
    totals = Counter()
    for name in ("side", "adjacent", "self"):
        data = groups(name)
        print("group", name, len(data), flush=True)
        for L in sizes:
            value = 2 * contract(data, L - (3 if name == "self" else 2))
            totals[L] += value
            print(name, L, value, flush=True)
    for L in sizes:
        print("total", L, totals[L], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("L", nargs="*", type=int, default=[3, 4])
    sizes = parser.parse_args().L
    guard(len(set(sizes)) == len(sizes) and min(sizes) >= 3, sizes)
    compute(sizes)
