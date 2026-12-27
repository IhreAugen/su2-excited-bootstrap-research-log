"""Final stage only. Compare with the archived upper bounds by signed-axis orbit."""

import json
import sys
import hashlib
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from lattice import weighted, guard
from solve import load_problems, as_tuple
from vacuum import cost


def terms(shape, n, a, belt):
    return (("periodic-belt",) if belt else weighted(shape, n), a)


def decode(text):
    centres = []
    for word in text.split():
        *xyz, i, j = map(int, word.split(","))
        guard(len(xyz) == 3 and 0 <= i < j < 3, word)
        centres.append(tuple(2 * x + int(d == i or d == j) for d, x in enumerate(xyz)))
    return centres


def independent(jobs, waves):
    cases = load_problems(jobs)
    checked = set()
    costs = Counter()
    blocks = Counter()
    totals = Counter()
    counts = Counter()
    nblocks = 0
    ncalc = 0
    pressures = Counter()
    for wave in waves:
        for row in open(wave):
            i, e, columns, prices = as_tuple(json.loads(row))
            guard(i not in checked, ("duplicate", i))
            checked.add(i)
            key, group = cases[i]
            guard(len(group) == len(prices), i)
            parts = [(s, Q(v)) for s, v in columns]
            ncalc += len(parts)
            for (shape, n, a, belt, edge), value in zip(group, prices, strict=True):
                k = len(shape)
                coeff = cost(edge, parts)
                guard(coeff == Q(value), (i, value, coeff))
                label = terms(shape, n, a, belt)
                costs[label, coeff] += 1
                blocks[label, coeff, len(parts)] += 1
                nblocks += len(parts)
                totals[sum(n)] += coeff * Q(a, k)
                if not belt:
                    pressures[sum(n)] += Q(e) * Q(a, k)
                if sum(n) == k and not belt:
                    counts[k] += a
    guard(checked == set(cases), "missing task")
    print("distinct algebra tasks", len(checked), "nonzero blocks by task", ncalc)
    print("individual geometries with multiplicity", sum(costs.values()), "nonzero blocks", nblocks)
    print("rooted counts", sorted(counts.items()))
    for n, c in sorted(totals.items()):
        print("sum", n, c, "vacuum per link", pressures[n])
    return costs, blocks, totals


def archived(fname):
    costs = Counter()
    blocks = Counter()
    for line in Path(fname).read_text().splitlines()[1:]:
        k, a, word, d, m, c = line.split("|")
        belt = word == "periodic-belt"
        guard(int(k) == len(d), d)
        shape = () if belt else decode(word)
        label = terms(shape, tuple(map(int, d)), int(a), belt)
        costs[label, Q(c)] += 1
        blocks[label, Q(c), int(m)] += 1
    return costs, blocks


def main():
    path, jobs, *waves = sys.argv[1:]
    actual, blk, totals = independent(jobs, waves)
    sys.stdout.flush()
    print("comparing against sha256", hashlib.sha256(Path(path).read_bytes()).hexdigest())
    target, all_blocks = archived(path)
    diff = actual - target
    miss = target - actual
    print("excess rows", sum(diff.values()), "missing rows", sum(miss.values()))
    if diff or miss:
        print("excess", list(diff.items())[:5])
        print("missing", list(miss.items())[:5])
        raise ArithmeticError("cost comparison")
    print("all weighted orbit tokens, embedding counts, and exact upper costs agree")
    print(
        "rows with different block tally",
        sum((blk - all_blocks).values()),
        "archived block total",
        sum(j * v for (_, _, j), v in all_blocks.items()),
    )
    if blk != all_blocks:
        print("example new count", list((blk - all_blocks).items())[:1])
        print("example archived count", list((all_blocks - blk).items())[:1])


if __name__ == "__main__":
    main()
