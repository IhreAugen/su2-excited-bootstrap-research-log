"""Read only locally generated geometry. Save unrounded spin norms independently of comparison."""

import argparse
import json
import time
from vacuum import wave_columns, cost
from lattice import guard


def as_tuple(obj):
    return tuple(map(as_tuple, obj)) if isinstance(obj, list) else obj


def load_problems(name):
    cases = {}
    for ln in open(name):
        i, key, shape, count, a, belt, edges = as_tuple(json.loads(ln))
        cache = cases.setdefault(i, (key, []))
        guard(cache[0] == key, "shape template")
        cache[1].append((shape, count, a, belt, edges))
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jobs")
    ap.add_argument("output")
    ap.add_argument("--shard", type=int, nargs=2, default=(0, 1), metavar=("ID", "N"))
    ap.add_argument("--case", type=int, nargs="+")
    ap.add_argument("--direct", type=int, default=4)
    args = ap.parse_args()
    r, n = args.shard
    guard(0 <= r < n, "shard")
    start = time.monotonic()
    with open(args.output, "x") as f:
        counter = rows = 0
        for i, (key, reps) in sorted(load_problems(args.jobs).items()):
            if i % n != r or (args.case is not None and i not in args.case):
                continue
            t = time.monotonic()
            blocks, e = wave_columns(key, sum(key[1]) <= args.direct)
            costs = tuple(str(cost(row[-1], blocks)) for row in reps)
            data = [i, str(e), [(s, str(v)) for s, v in blocks], costs]
            print(json.dumps(data, separators=(",", ":")), file=f, flush=True)
            counter += 1
            rows += len(reps)
            if counter % 20 == 0 or time.monotonic() - t > 2 or args.case is not None:
                print(
                    "case",
                    i,
                    "blocks",
                    len(blocks),
                    "first cost",
                    costs[0],
                    "time %.4f" % (time.monotonic() - t),
                    "elapsed %.2f" % (time.monotonic() - start),
                    flush=True,
                )
    print("tasks", counter, "rows", rows, "elapsed %.3f" % (time.monotonic() - start), flush=True)


if __name__ == "__main__":
    main()
