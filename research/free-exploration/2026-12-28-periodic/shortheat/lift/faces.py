"""Choose angle powers before integrating a surface of the 2x2x2 box.
At the first corner optimise odd terms, then distribute the unused slots.
"""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z))
sys.path.insert(0, str(Z / "colours"))
from exchange import split
from forests import CORNER, forest, need

EV = (0, 8, 12, 14, 16, 17, 18)
OD = (0, 2, 4, 5, 6, 7, 8)
PAIRS = list(combinations(range(3), 2))
FACES = [(v, i, j) for v in range(8) for i, j in PAIRS]


def closed():
    pivots = {}
    null = []
    for k, (v, i, j) in enumerate(FACES):
        row = sum(
            1 << (3 * u + d)
            for u, d in ((v, i), (v, j), (v ^ (1 << i), j), (v ^ (1 << j), i))
        )
        coeff = 1 << k
        while row:
            h = row.bit_length()
            if h not in pivots:
                pivots[h] = (row, coeff)
                break
            b, y = pivots[h]
            row ^= b
            coeff ^= y
        else:
            null.append(coeff)
    masks = [0]
    for word in null:
        masks += [m ^ word for m in masks]
    need(len(set(masks)) == 1 << 10, "closed-set count")
    return sorted(masks)


def face(v, a, b):
    i, j = a // 2, b // 2
    coord = v ^ ((a % 2) << i) ^ ((b % 2) << j)
    return 3 * coord + PAIRS.index((i, j))


@cache
def ordered(first):
    done = set()
    out = []
    other = [first ^ (1 << i) for i in range(3)]
    for v in [first, *other]:
        group = {}
        for c, (a, b) in enumerate(CORNER):
            k = face(v, a, b)
            if k not in done:
                group[c] = k
                done.add(k)
        out.append(group)
    need(len(done) == 24 and list(map(len, out)) == [12, 4, 4, 4], "first corner")
    return out


@cache
def verify(word):
    trees = split(word)
    need(len(trees) == 8 and all(forest(t) for t in trees), word)
    need(all(sum((w >> k) & 1 for w in trees) == n for k, n in enumerate(word)), word)
    return trees


def allocate(mask, g):
    # The order breaks ties but cannot affect the multiset of powers.
    odd = [i for i, k in g.items() if mask >> k & 1]
    even = [i for i in g if i not in odd]
    extra = 16
    powers = [2] * 12
    # First spend two slots per odd face, then equalise even powers.
    # Keep each of 12 initial corners <=4. At a square allow up to 8.
    limit = 4 if len(g) == 12 else 8
    for i in odd:
        step = min(2, extra // (len(odd) - odd.index(i)))
        powers[i] += step
        extra -= step
    if len(g) == 4:
        while extra and any(powers[i] < limit for i in odd):
            for i in odd:
                if extra and powers[i] < limit:
                    powers[i] += 1
                    extra -= 1
    while extra:
        progress = 0
        for i in even + odd:
            if extra and powers[i] < limit:
                powers[i] += 1
                extra -= 1
                progress += 1
        need(progress > 0, "capacity")
    need(sum(powers) == 40, "size")
    return tuple(powers)


def proposal(mask, first):
    even = [0] * 7
    alpha = 0
    slots = []
    for g in ordered(first):
        w = allocate(mask, g)
        slots.append(w)
        for i, k in g.items():
            if (mask >> k) & 1:
                alpha += OD[w[i] - 2]
            else:
                even[w[i] - 2] += 1
    return tuple(even) + (alpha,), slots


def choose(mask):
    def score(x):
        *e, a = x
        return sum(k * v for k, v in zip(EV, e, strict=True)) + 20 * a

    return max(((*proposal(mask, v), v) for v in range(8)), key=lambda z: score(z[0]))


def results():
    hist = Counter()
    witnesses = set()
    vv = []
    for mask in closed():
        key, words, origin = choose(mask)
        hist[key] += 1
        witnesses.update(words)
        vv.append((mask, words, origin))
    witnesses.add((2,) * 12)
    codes = sorted(witnesses)
    nums = {w: i for i, w in enumerate(codes)}
    trees = [
        "".join(map(str, w)) + " " + " ".join(f"{p:03x}" for p in verify(w))
        for w in codes
    ]
    places = []
    for mask, words, v in vv:
        places.append(" ".join(map(str, [mask, v, *[nums[w] for w in words]])))
    profiles = [" ".join(map(str, (*k, n))) for k, n in sorted(hist.items())]
    return {"trees.txt": trees, "allocation.txt": places, "profiles.txt": profiles}


def test(write=False):
    for k, v in results().items():
        dest = HERE / k
        data = "\n".join(v) + "\n"
        if write:
            with dest.open("x") as f:
                f.write(data)
        need(dest.read_text() == data, k)
        print("PASS", k, len(v))


if __name__ == "__main__":
    test(sys.argv[1:] == ["--write"])
