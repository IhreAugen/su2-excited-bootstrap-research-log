"""Test the run contraction. Re-solve one original geometry per template,
using one distinct SU(2) variable per edge, without compress() or template().
Unlike the historical comparison, this is a control using the same wave solver.
"""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from lattice import edge_cycles, guard
from solve import load_problems, as_tuple
from vacuum import wave_columns


def direct_key(shape, count, belt, groups):
    cycles = edge_cycles(shape, 6 if belt else 0)
    labels = {edge: i for i, group in enumerate(groups, 1) for edge in group}
    distinct = sorted({tuple(sorted(e)) for cycle in cycles for e in cycle})
    guard(set(distinct) == set(labels), ("edge partition", shape, count))
    slot = {edge: i for i, edge in enumerate(distinct, 1)}
    faces = tuple(tuple((slot[e] if e in slot else -slot[e[::-1]]) for e in w) for w in cycles)
    mapping = tuple(labels[edge] - 1 for edge in distinct)
    return (faces, count, (1,) * len(distinct)), mapping


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jobs")
    ap.add_argument("waves")
    ap.add_argument("--limit", type=int, default=6)
    ap.add_argument("--case", type=int, nargs="+")
    args = ap.parse_args()
    tasks = load_problems(args.jobs)
    actual = {}
    with open(args.waves) as data:
        for row in data:
            i, e, blocks, _ = as_tuple(json.loads(row))
            guard(i not in actual, ("duplicate task", i))
            actual[i] = (Q(e), blocks)
    guard(set(tasks) == set(actual), "wave file missing tasks")
    done = totals = 0
    size = Counter()
    for i, (key, rows) in sorted(tasks.items()):
        if sum(key[1]) > args.limit or (args.case is not None and i not in args.case):
            continue
        shape, count, a, belt, groups = rows[0]
        raw, mapping = direct_key(shape, count, belt, groups)
        computed, energy = wave_columns(raw, direct=False)
        e, blocks = actual[i]
        expected = sorted((tuple(s[k] for k in mapping), Q(v)) for s, v in blocks)
        guard(energy == e and computed == expected, (i, shape, count, "full edge solve"))
        done += 1
        size[sum(count)] += 1
        totals += len(computed)
        if done % 50 == 0:
            print("checked", done, "tasks through", i, flush=True)
    guard(done, "empty control")
    print("uncompressed tasks", done, "nonzero blocks", totals, "by degree", sorted(size.items()))


if __name__ == "__main__":
    main()
