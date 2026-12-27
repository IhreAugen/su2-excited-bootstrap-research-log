"""Prepare a clean list of check problems without reading the archived ledger."""

import json
import time
import sys
from collections import Counter
from lattice import enumerate_jobs, template


def generate(limit, destination):
    seen, roots, blocks = {}, Counter(), Counter()
    ts = time.monotonic()
    with open(destination, "x") as stream:
        for i, (shape, counts, a, belt) in enumerate(enumerate_jobs(limit)):
            key, edges = template(shape, counts, belt)
            task = seen.setdefault(key, len(seen))
            print(
                json.dumps([task, key, shape, counts, a, belt, edges], separators=(",", ":")),
                file=stream,
            )
            if sum(counts) == len(shape) and not belt:
                roots[len(shape)] += a
            blocks[len(shape)] += 1
            if (i + 1) % 1000 == 0:
                print("rows", i + 1, "tasks", len(seen), round(time.monotonic() - ts, 2), flush=True)
    print("rows", sum(blocks.values()), "tasks", len(seen), "root counts", sorted(roots.items()))
    print("time", round(time.monotonic() - ts, 3))


if __name__ == "__main__":
    generate(int(sys.argv[1]), sys.argv[2])
