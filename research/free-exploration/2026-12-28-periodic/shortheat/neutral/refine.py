"""Two intermediate cuts at q=12 on A and an optional single-column projection. The aggregate check substitutes
balanced high weights. The second proof retains individual high vertices.
The two orbit cuts omit all single plaquettes. The column projection keeps
the orbit and uses the shared-amplitude estimate on a hyperplane.
"""

import gzip
import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from hashlib import sha256
import argparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "multiplet"))
from table import deleted, job, NEUTRAL, need, Z, COUPLING, HEIGHT
from tape import verify
from angular_fit import candidate
from lift_rows import read, included, weights
from condensed import propose, prove, check
from flow import high_neighbors, floors, factor


def select(labels, i):
    spec, *_ = job(i)
    orig = included(labels, spec)
    cut = set(deleted(i))
    if i == 20:
        need(not cut and 0 < spec[-1] < 10**5, "projected")
    else:
        need({3, 7} <= cut <= set(orig) and spec[-1] == 10**5)
    q12 = {k: labels[k][0] for k in orig if labels[k][2] == 12}
    need(
        q12 == {3: 36, 5: 18, 6: 18, 7: 18} and all(labels[k][2] >= 12 for k in orig),
        "anchors",
    )
    rank = sum(q12[k] for k in deleted(i))
    need(rank == {18: 54, 19: 72, 20: 0}[i])
    return orig, [k for k in orig if k not in cut]


def discover(root, output):
    import numpy as np
    import search
    from window_a import authenticate

    search.GRAPH = root / "A41" / "graph.txt"
    search.TAPE = root / "pa.txt"
    authenticate(search.GRAPH, 41)
    content = []
    for i in NEUTRAL:
        spec, e, b = job(i)
        task = search.setup(0, 0, 32, omit=deleted(i))
        score, r, x, y = search.search(
            task, spec, float(COUPLING), float(HEIGHT), spec[3] / 1e5, e / 1e4, b / 1e4
        )
        g = np.maximum(0, np.floor(10**6 * (1 - r))).astype(int)
        content.append(" ".join(map(str, g)) + "\n")
    with output.open("xb") as f:
        f.write(gzip.compress("".join(content).encode(), mtime=0))


def generate(data, fac, out):
    with TemporaryDirectory() as tmp:
        program = Path(tmp) / "it"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", Z / "strip_fit.cpp", "-o", program], check=True
        )
        with gzip.open(fac, "rt") as f:
            discount = [list(map(int, x.split())) for x in f]
        last, pairs = next(weights(41))
        lines = []
        for i, g in zip(NEUTRAL, discount, strict=True):
            orig, ids = select(data[1], i)
            seed = {k: p for k, p in zip(orig, pairs, strict=True)}
            a = candidate(data, i, [seed[k] for k in ids], program, g, steps=680)
            print("new pairs", i, len(ids), sha256(a.encode()).hexdigest(), flush=True)
            lines.append(a + "\n")
        with out.open("xb") as f:
            f.write(gzip.compress("".join(lines).encode(), mtime=0))


def vectors(path):
    with gzip.open(path, "rt") as f:
        for i, record in zip(NEUTRAL, f, strict=True):
            pairs = [tuple(map(int, v.split(":"))) for v in record.split()]
            need(all(0 <= b <= a and a > 0 for a, b in pairs), "weight")
            yield i, pairs


def primary(root, pairs, gains, design):
    if design:
        from crush import pieces

        targets = []
    else:
        from pieces import pieces

        with gzip.open(gains, "rt") as f:
            values = iter(map(int, f.read().split()))
    data = read(41, root / "A41")
    tape = root / "pa.txt"
    flow = high_neighbors(root / "A41" / "graph.txt", tape)
    n, scale, q, _ = flow
    buckets = list(pieces(32, tape))
    for i, p in vectors(pairs):
        _, use = select(data[1], i)
        x = dict(zip(use, p, strict=True))
        h = floors(i, x, flow)
        credit = Counter()
        count = 0
        dim = 0
        for j, d, items in buckets:
            if j not in x:
                continue

            def amount(k):
                return factor(j, k, x, h, q, n, 0)

            if design:
                g = propose(x, items, d, j, amount)
                targets.append(g)
            else:
                g = next(values)
                prove(x, items, d, j, amount, g)
            credit[j] += g
            if g:
                count += 1
                dim += d
        print("cut", i, "positive groups", count, "pivots", dim, flush=True)
        need(check(data, i, p, credit, projected=(i == 20)), "row", i)
    if design:
        with gains.open("xb") as f:
            f.write(
                gzip.compress((" ".join(map(str, targets)) + "\n").encode(), mtime=0)
            )
    else:
        need(next(values, None) is None, "end")


def second(root, pairs, gains):
    from cross_blocks import sectors
    from direct import load, raw, anchor_ids, interferences

    outputs = interferences(anchor_ids())
    sites, _ = outputs
    need(Counter(sites) == {3: 36, 7: 18}, "plaquette ids")
    data = load(root / "A41" / "graph.txt", 41)
    m, q, s, scale, K = data
    need(
        {i: m[i] for i in range(len(K)) if q[i] == 12 and not s[i]}
        == {3: 36, 5: 18, 6: 18, 7: 18}
    )
    gs = list(sectors(root / "pa.txt", 32, lambda i: True))
    with gzip.open(gains, "rt") as f:
        claims = iter(map(int, f.read().split()))
    for i, p in vectors(pairs):
        need(
            sum(m[u] for u in deleted(i)) == {18: 54, 19: 72, 20: 0}[i]
            and (not deleted(i) if i == 20 else {3, 7} <= set(deleted(i)))
        )
        raw(data, i, p, outputs, gs, claims, projected=(i == 20))
    need(next(claims, None) is None, "end")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    cli.add_argument(
        "stage", choices=["discount", "weights", "credits", "exact", "direct"]
    )
    cli.add_argument("pairs", type=Path, nargs="?")
    cli.add_argument("--discount", type=Path, default=HERE / "discount.gz")
    cli.add_argument("--credits", type=Path, default=HERE / "credits.gz")
    a = cli.parse_args()
    if a.pairs is None and a.stage != "discount":
        cli.error("supply an integer pair file")
    verify("A", a.raw / "pa.txt")
    if a.stage == "discount":
        discover(a.raw, a.discount)
    elif a.stage == "weights":
        generate(read(41, a.raw / "A41"), a.discount, a.pairs)
    elif a.stage == "direct":
        second(a.raw, a.pairs, a.credits)
    else:
        primary(a.raw, a.pairs, a.credits, a.stage == "credits")
    print("finished", a.stage)


if __name__ == "__main__":
    main()
