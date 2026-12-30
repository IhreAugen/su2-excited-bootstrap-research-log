"""Split proposed coverage into actual forests. Produces the small dictionary."""

import sys
from itertools import combinations
from functools import cache


@cache
def acyclic(bits):
    # 6 singletons
    components = [1 << i for i in range(6)]
    for j, (a, b) in enumerate(corners):
        if bits >> j & 1:
            x, y = components[a], components[b]
            if x == y:
                return False
            components = [(x | y) if z in (x, y) else z for z in components]
    return True


corners = [(i, j) for i, j in combinations(range(6), 2) if i // 2 != j // 2]


def split(code):
    bins = [0] * 8

    def insert(e):
        pred = {e: None}
        queue = [e]
        for v in queue:
            for j, x in enumerate(bins):
                if x >> v & 1:
                    continue
                y = x | (1 << v)
                if acyclic(y):
                    bins[j] = y
                    while pred[v] is not None:
                        i, k = pred[v]
                        bins[k] ^= (1 << i) | (1 << v)
                        v = i
                    if not all(map(acyclic, bins)):
                        raise ArithmeticError("augment")
                    return
                for d in range(12):
                    if x >> d & 1 and d not in pred and acyclic(y ^ (1 << d)):
                        pred[d] = v, j
                        queue.append(d)
        raise ArithmeticError(code)

    for i, k in enumerate(code):
        for _ in range(int(k)):
            insert(i)
    return sorted(bins)


if __name__ == "__main__":
    codes = sorted({w for row in sys.stdin for w in row.split()[3::2]})
    for w in codes:
        print(w, *("%03x" % x for x in split(w)), flush=True)
