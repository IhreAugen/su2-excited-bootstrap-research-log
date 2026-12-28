"""Two alternative deletions in the lowest 147 excited ranks. No spatial projection."""

from fourth import ROOT, LAST, LOWER, Q, need, masks, nu
from operator_rows import verify, read
from spectrum import lower
from functools import cache
from pathlib import Path
import gzip
import argparse

SPECS = [(LAST, 7, Q("1.21")), (LAST, 3, Q("1.35"))]
PATH = ROOT / "pairs.gz"


@cache
def ranks():
    counts = {}
    for m in masks():
        edges = [e for e in range(54) if m & (1 << e)]
        transverse = not any(e % 3 == 0 for e in edges)
        k = 7 if transverse else 3
        counts[k] = counts.get(k, 0) + 1
    need(counts == {3: 36, 7: 18}, "rank")
    return counts


def split_head(head, R):
    need(R <= LAST and head[1][0] == 138, "partition")
    anchor = Q(".55")
    base = lower(anchor, "gt6")
    # From the anchor up to LAST, take the chord of the unshifted operator.
    result = [head[0]]
    n = 0
    v = head[1][1]
    for end, i, b in SPECS:
        need(end == LAST and base - b >= LOWER * (end - anchor) ** 2, "interpolation")
        result.append((ranks()[i] - n, v))
        n = ranks()[i]
        v = max(v, b)
    result.append((head[1][0] - n, v))
    return result + head[2:]


def model(spec, labels, levels):
    R, i, b = spec
    need(R == LAST and labels[0] == (9, 1, 6) and labels[i] == (ranks()[i], 0, 12), "labels")
    indices = [k for k in range(len(labels)) if k not in (0, i)]
    degrees = {labels[k][2] for k in indices}
    need(min(degrees) == 9 and nu(R, 38) > nu(R, 37) > b, "tail")
    return (
        indices,
        {q: Q(q, 4) + LOWER * R**2 - b for q in degrees},
        {q: Q(q, 4) + LOWER * R**2 - nu(R, q) for q in degrees},
        {q: nu(R, q) - b for q in levels},
    )


def candidates(data, output):
    from iterate import edges, propose

    graph = edges(data)
    with output.open("xb") as sink, gzip.GzipFile(filename="", fileobj=sink, mode="wb", mtime=0) as f:
        for case in SPECS:
            pairs, n, rho = propose(data, graph, case, forms=model)
            print("trial", *case, n, round(rho, 8), flush=True)
            verify(data, case, pairs, forms=model)
            f.write((" ".join([*map(str, case), *(f"{a}:{b}" for a, b in pairs)]) + "\n").encode())


def stream(path=PATH):
    with gzip.open(path, "rt") as f:
        for case, s in zip(SPECS, f, strict=True):
            a, i, b, *words = s.split()
            need(case == (Q(a), int(i), Q(b)), "case")
            yield case, [tuple(map(int, w.split(":"))) for w in words]


def rows(data, path=PATH):
    print("R omitted_orbit bound rows contact min_floor_x1e12 max_x")
    for case, entries in stream(path):
        print(*case, *verify(data, case, entries, forms=model), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path, nargs="?", default=PATH)
    p.add_argument("--design", action="store_true")
    args = p.parse_args()
    d = read()
    if args.design:
        candidates(d, args.path)
    rows(d, args.path)
