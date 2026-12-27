"""Post-computation comparison, the only module importing the older generator.

For each archived row regenerate its spin decomposition. Match the exact
unrounded Haar squares and integer dimension factors by geometrical label.
"""

import argparse
import collections
import itertools
import json
import sys
from pathlib import Path
from fractions import Fraction as Q
from solve import as_tuple
from lattice import guard, dimension_factor
from compare import decode


def orient(shape, counts, belt):
    """Find a canonical image and the isometry realizing it on doubled coordinates."""
    if belt:
        return "periodic-belt", lambda x: tuple(c % 12 for c in x)
    lo = tuple(min(c) for c in zip(*shape))
    hi = tuple(max(c) for c in zip(*shape))
    best = None
    for axes in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            offset = tuple(2 * ((lo[i] if s == 1 else -hi[i]) // 2) for i, s in zip(axes, signs))

            def apply(v, perm=axes, sign=signs, base=offset):
                return tuple(sign[j] * v[h] - base[j] for j, h in enumerate(perm))

            token = tuple(sorted((apply(c), d) for c, d in zip(shape, counts, strict=True)))
            if best is None or token < best:
                best = token
                fn = apply
    return best, fn


def transformed(uv, iso):
    return tuple(sorted(map(iso, uv)))


def new_data(jobs, waves):
    index = collections.defaultdict(collections.deque)
    for row in open(jobs):
        i, key, shape, count, a, belt, groups = as_tuple(json.loads(row))
        label, iso = orient(shape, count, belt)
        edges = tuple(tuple(transformed(edge, iso) for edge in group) for group in groups)
        index[label].append((i, edges, a))
    norms = {}
    for path in waves:
        for line in open(path):
            i, _, blocks, _ = as_tuple(json.loads(line))
            guard(i not in norms, i)
            norms[i] = [(s, Q(v)) for s, v in blocks]
    return index, norms


def as_edge(original, iso):
    v, j = original
    u = tuple(2 * x for x in v)
    w = tuple(x + 2 * (i == j) for i, x in enumerate(u))
    return transformed((u, w), iso)


def raw_columns(row, module, belt):
    if belt:
        faces = [((i, 0, 0), 0, 1) for i in range(6)]
    else:
        faces = []
        for f in row.split():
            a, b, c, i, j = map(int, f.split(","))
            faces.append(((a, b, c), i, j))
    edges, words = module.signed_loops(faces)
    if belt:
        collapsed = [(tuple(v % 6 for v in x), axis) for x, axis in edges]
        edges = sorted(set(collapsed))
        words = [
            tuple((1 if a > 0 else -1) * (1 + edges.index(collapsed[abs(a) - 1])) for a in w)
            for w in words
        ]
    return edges, words


def inspect(index, norms, raw, nrow, part, zero_file, strict=False):
    k, roots, origin, counts, nb, amt = raw.split("|")
    belt = origin == "periodic-belt"
    count = tuple(map(int, counts))
    centres = () if belt else decode(origin)
    label, iso = orient(centres, count, belt)
    guard(index[label], (nrow, "missing or exhausted geometry"))
    task, groups, a = index[label].popleft()
    guard(a == int(roots), (nrow, "embedding count"))
    if not strict and len(norms[task]) == int(nb):
        return None
    edges, words = raw_columns(origin, part, belt)
    slots = {as_edge(edge, iso): j for j, edge in enumerate(edges, 1)}
    guard(len(slots) == sum(map(len, groups)), (nrow, task, "edge map"))
    expected = {}
    for s, y in norms[task]:
        full = tuple(
            sorted((slots[e], ell) for ell, g in zip(s, groups, strict=True) if ell for e in g)
        )
        guard(full not in expected, (nrow, "duplicate spin", full))
        expected[full] = (y, dimension_factor(groups, s))
    old = collections.defaultdict(dict)
    for monomial, c in part.solve(words, count).items():
        old[part.spins(monomial)][monomial] = c
    guard(len(old) == int(nb), (nrow, nb, len(old)))
    zero = 0
    for s, poly in old.items():
        value = part.squared_norm(poly)
        if value == 0:
            guard(s not in expected, (nrow, s, "unexpected zero"))
            zero += 1
            print(
                json.dumps([nrow, task, s, len(poly), str(value)], separators=(",", ":")),
                file=zero_file,
                flush=True,
            )
        else:
            rank = part.norm_factor(edges, s, 6 if belt else None)
            new = expected.pop(s, None)
            guard((value, rank) == new, (nrow, task, s, value, rank, new))
    guard(not expected, (nrow, task, "lost spins"))
    return len(old), zero


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old", type=Path)
    ap.add_argument("jobs")
    ap.add_argument("zeros")
    ap.add_argument("waves", nargs="+")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--shard", nargs=2, type=int, default=(0, 1))
    args = ap.parse_args()
    src = args.old.resolve()
    sys.path.insert(0, str(src))
    import clusters

    guard(Path(clusters.__file__).resolve() == src / "clusters.py", "old generator path")
    index, norms = new_data(args.jobs, args.waves)
    rows = (src / "clusters.txt").read_text().splitlines()[1:]
    count = blocks = zeros = changed = 0
    r, n = args.shard
    guard(0 <= r < n, "shard")
    with open(args.zeros, "x") as log:
        for i, row in enumerate(rows, 1):
            if (i - 1) % n != r:
                _, _, origin, counts, _, _ = row.split("|")
                belt = origin == "periodic-belt"
                label, _ = orient(() if belt else decode(origin), tuple(map(int, counts)), belt)
                index[label].popleft()
                continue
            out = inspect(index, norms, row, i, clusters, log, args.all)
            if out:
                count += 1
                blocks += out[0]
                zeros += out[1]
                if out[1]:
                    changed += 1
                if count % 200 == 0 or (not args.all and count % 10 == 0):
                    print("verified", count, "up to row", i, "zero blocks", zeros, flush=True)
    guard(not any(index.values()), "unconsumed geometry")
    print(
        "checked rows",
        count,
        "archived blocks",
        blocks,
        "positive",
        blocks - zeros,
        "zero",
        zeros,
        "rows with zeros",
        changed,
    )


if __name__ == "__main__":
    main()
