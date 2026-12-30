"""Independent polar list. Reconstruct a square by its four sites before
using the highest-weight orbit representative. No C++ order convention
is needed for the incoming list. Read the same graph label inventory.
"""

import gzip
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
import sys
from itertools import groupby


def must(x, *where):
    if not x:
        raise ArithmeticError(where)


@cache
def local_case(a, b, s, t, rest):
    return local(a, b, s, t, rest) * Q(a + 1, a + s + 1)


def reconstruct(w, ids, scale):
    n = Counter(w)
    results = []
    star = {i: [e for e in group if n[e]] for i, group in enumerate(LEGS)}
    for edges, corners in FACES:
        eligible = {}
        for i, x in enumerate(corners):
            a, b = edges[i], edges[i - 1]
            if n[a] and n[b] and len(star[x]) >= 4:
                labels = [n[e] for e in star[x]]

                # ranks in the ordering by (multiplicity,link)
                def pos(e):
                    return sum((n[k], k) < (n[e], e) for k in star[x])

                base = int("".join(map(str, sorted(labels))))
                eligible[i] = base, pos(a), pos(b)
        if not eligible:
            continue
        for sig in product(*([1, -1] if n[e] else [1] for e in edges)):
            visit = []
            r = Q(1, 4)
            for k, (x, u) in enumerate(zip(corners, edges)):
                v = edges[k - 1]
                sp, sq = sig[k], sig[k - 1]
                rest = tuple(sorted(n[e] for e in LEGS[x] if e not in (u, v)))
                r *= local_case(n[u], n[v], sp, sq, rest)
                if not r:
                    break
                if k in eligible:
                    z, j, h = eligible[k]
                    if j > h:
                        j, h = h, j
                        sp, sq = sq, sp
                    visit.append(
                        x
                        + 18
                        * ((z * 36 + 6 * j + h) * 4 + int(sq == 1) + 2 * int(sp == 1))
                    )
            if not r:
                continue
            a = n.copy()
            a.update(dict(zip(edges, sig)))
            target = bytes(sorted(a.elements()))
            j = ids[orbit(target)[0]]
            weight = 1 + isqrt((scale**2 * r.numerator - 1) // r.denominator)
            results.append((j, weight, *sorted(visit)))
    return sorted(results)


def test(path, tape, cube, *, charges=(b"0", b"1")):
    global orbit, FACES, LEGS, local
    if cube:
        from validate import orbit, FACES, LEGS, local
    else:
        from channels import orbit, FACES, LEGS, local
    data = []
    ids = {}
    with gzip.open(path, "rb") if cube else open(path, "rb") as f:
        low, n, bonds, scale = map(int, next(f).split())
        for i in range(n):
            line = next(f)
            if not cube and line.split(None, 3)[2] not in charges:
                continue
            idx, m, s, q, n, *w = map(int, line.split())
            w = bytes(w)
            key, t = orbit(w)
            must(idx == i and t == m and n == len(w) and key not in ids, "id", i)
            ids[key] = i
            if i < low:
                data.append((i, w))
    print("source orbits", len(data), "including high", len(ids), flush=True)
    count = Counter()
    cases = set()
    with open(tape, "rb") as f:

        def groups():
            for item, lines in groupby(
                (tuple(map(int, line.split())) for line in f), key=lambda a: a[0]
            ):
                yield item, sorted((j, w, *sorted(v)) for _, j, w, *v in lines)

        iterator = groups()
        idx, expected = next(iterator, (-1, None))
        for i, w in data:
            got = reconstruct(w, ids, scale)
            if i != idx:
                must(not got, "missing", i)
                continue
            must(got == expected, "arc", i)
            for j, t, *v in got:
                count[len(v)] += 1
                cases.update(u // 18 for u in v)
            idx, expected = next(iterator, (-1, None))
        must(idx == -1, "end")
    print(
        "terms",
        sum(count.values()),
        "by arity",
        sorted(count.items()),
        "raw keys",
        len(cases),
        "local channel cases",
        local.cache_info().currsize,
        flush=True,
    )


if __name__ == "__main__":
    D = Path(__file__).resolve().parents[2]
    sys.path[:0] = [str(D / "cube2"), str(D / "recouple")]
    must(sys.argv[1] in ("C", "A"))
    test(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[1] == "C")
