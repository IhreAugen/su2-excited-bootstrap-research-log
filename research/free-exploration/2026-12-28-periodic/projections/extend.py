"""Add the free energies 9/2 and 5 with explicit trivalent contractions."""

from collections import Counter
from pathlib import Path
import argparse
from basis import basis, check, links, label
from free import graph, enumerate_labels


def rings(edges, root=None):
    """Route all single slots. Start at a four-valent vertex if present."""
    adj = graph()
    remaining = set(edges)

    def choices(x):
        return [(y, j) for y, j in adj[x] if abs(j) in remaining]

    many = [x for x in adj if len(choices(x)) > 2]
    check(len(many) <= 1 and (not many or len(choices(many[0])) == 4), "contact")
    if many:
        check(root is None, "multiple")
        root = many[0]
    loops = []
    while remaining:
        v = root if root is not None and choices(root) else next(z for z in adj if choices(z))
        x = v
        seen = []
        word = []
        while True:
            seen.append(x)
            x, j = choices(x)[0]
            word.append(j)
            remaining.remove(abs(j))
            if x == v:
                break
            check(len(choices(x)) == 1, "forced turn")
        loops.append((tuple(seen), tuple(word)))
    return loops


def doubled(singles, e):
    adj = graph()
    x, y = next((u, v) for u in adj for v, j in adj[u] if j == e)
    cycles = rings(singles, x)
    if len(cycles) == 1:
        ((v, c),) = cycles
        check(v[0] == x, "chord")
        a = c[: v.index(y)]
        b = c[v.index(y) :]
        return [(2, [a + (-e,), (e,) + b]), (-1, [c])]
    ((u, a), (v, b)) = cycles
    check(u[0] == x, "bridge")
    j = v.index(y)
    b = b[j:] + b[:j]
    return [(2, [a + (e,) + b + (-e,)]), (-1, [a, b])]


def larger(cut):
    faces, rows = basis()
    _, seam, _ = links()
    states = enumerate_labels(6, True)
    new = []
    for w, (h, m) in states.items():
        if h <= 16 or h > cut:
            continue
        s = 0
        for j in w:
            s ^= seam[j]
        bits = label(w)
        if h == 20:
            slots = Counter(w)
            check(m == 1 and sorted(slots.values()) == [1, 1, 1, 1, 2], "spin one")
            twice = next(e for e in w if slots[e] == 2)
            expansion = doubled([e for e in w if e != twice], twice)
            new.append((s, h, bits, 3, expansion))
        else:
            check(h == 18 and len(set(w)) == 6 and m in (1, 2), "fundamental")
            cycles = rings(w)
            factors = [c for _, c in cycles]
            new.append((s, h, bits, 1, [(1, factors)]))
            if m == 2:
                ((u, a), (v, b)) = cycles
                check(u[0] == v[0], "contact representative")
                new.append((s, h, bits, 3, [(2, [a + b]), (-1, [a, b])]))
    rows.extend(sorted(new))
    return faces, rows


def write(dest, cut):
    faces, rows = larger(cut)
    print("squares", len(faces), "columns", len(rows))
    for s in sorted(set(z[0] for z in rows)):
        print("sector", s, sorted(Counter(h for c, h, *_ in rows if c == s).items()))
    with dest.open("x") as f:
        print(len(faces), len(rows), file=f)
        for p in faces:
            print(*p, file=f)
        for a, h, m, n, t in rows:
            print(a, h, m, n, len(t), file=f)
            for v, w in t:
                print(v, len(w), *(b for y in w for b in (len(y), *y)), file=f)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("target", type=Path)
    ap.add_argument("--cut", type=int, choices=(18, 20), default=20)
    arg = ap.parse_args()
    write(arg.target, arg.cut)
