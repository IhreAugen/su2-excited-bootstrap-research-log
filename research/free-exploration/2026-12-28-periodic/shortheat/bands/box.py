"""One sector at a time. Discovery is floating-point, weights deterministic,
and the two row proofs use only rational arithmetic with integer matrices."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import subprocess
import sys
from table import WIDTH, COUPLING, HEIGHT, HERE, need, job, jobs, deleted
from inventory import check_tape
from window_a import authenticate
from lift_rows import included, read
from angular_fit import candidate
from condensed import check, propose, prove
from flow import high_neighbors, floors, factor


def select(labels, i):
    return [j for j in included(labels, job(i)[0]) if j not in deleted(i)]


def check_rank(labels):
    need(
        {i: m for i, (m, s, h) in enumerate(labels) if s == 0 and h == 12}
        == {3: 36, 5: 18, 6: 18, 7: 18},
        "neutral shell",
    )
    for i, rank in ((20, 0), (18, 54), (19, 72)):
        need(sum(labels[k][0] for k in deleted(i)) == rank, "rank")
    need(not deleted(20) and 0 < job(20)[0][-1] < 100000, "projection")
    need(all({3, 7} <= set(deleted(i)) <= {3, 5, 7} for i in (18, 19)), "sources")


def save(path, lines):
    with path.open("xb") as f:
        f.write(gzip.compress("".join(lines).encode(), mtime=0))


def discover(root, indices, path, *, improvements=()):
    import numpy as np
    import multiplet.search as search

    search.GRAPH, search.TAPE = root / "graph.txt", root / "pa.txt"
    authenticate(search.GRAPH, WIDTH)
    tag = graph = None
    lines = []
    for i in indices:
        spec, e, b = job(i)
        now = spec[:2], deleted(i)
        if tag != now:
            graph = None
            graph = search.setup(*spec[:2], 32, omit=deleted(i))
            tag = now
        margin, discount, x, y = search.search(
            graph,
            spec,
            float(COUPLING),
            float(HEIGHT),
            spec[3] / 1e5,
            e / 1e4,
            b / 1e4,
            improvements=improvements,
        )
        need(discount is not None, "empty band")
        g = np.maximum(0, np.floor(1e6 * (1 - discount))).astype(int)
        print(
            "discovery",
            i,
            "min margin",
            margin,
            "nonzero",
            int((g > 0).sum()),
            flush=True,
        )
        lines.append(str(i) + " " + " ".join(map(str, g)) + "\n")
    save(path, lines)


def weights(root, indices, fac, out, *, legacy=False):
    data = read(WIDTH, root)
    check_rank(data[1])
    lines = []
    with TemporaryDirectory() as tmp, gzip.open(fac, "rt") as f:
        program = Path(tmp) / "fit"
        source = HERE.parent / "strip_fit.cpp" if legacy else HERE / "normalize.cpp"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", source, "-o", program],
            check=True,
        )
        for i, line in zip(indices, f, strict=True):
            j, *discount = map(int, line.split())
            ids = select(data[1], i)
            need(j == i and len(discount) == len(ids), "factor order")
            if legacy:
                seed = [(10**7, 9 * 10**6)] * len(ids)
                record = candidate(data, i, seed, program, discount, steps=680)
            else:
                seed = [(10**15, 6 * 10**14)] * len(ids)
                record = candidate(
                    data, i, seed, program, discount, steps=560, normalized=True
                )
            print("pairs", i, len(ids), sha256(record.encode()).hexdigest(), flush=True)
            lines.append(str(i) + " " + record + "\n")
    save(out, lines)


def vectors(path, indices):
    with gzip.open(path, "rt") as f:
        for i, line in zip(indices, f, strict=True):
            j, *rest = line.split()
            pairs = [tuple(map(int, item.split(":"))) for item in rest]
            need(
                int(j) == i and all(x > 0 and 0 <= y <= x for x, y in pairs), "weights"
            )
            yield i, pairs


def primary(root, indices, pairs, gains, design=False, legacy_control=False):
    if design:
        from crush import pieces

        offers = []
    else:
        from pieces import pieces

        with gzip.open(gains, "rt") as f:
            claims = iter(map(int, f.read().split()))
    data = read(WIDTH, root)
    check_rank(data[1])
    tape = root / "pa.txt"
    flow = high_neighbors(root / "graph.txt", tape)
    n, scale, q, _ = flow
    need(n == len(data[1]) and scale == data[0] == 10**9, "header")
    groups = list(pieces(32, tape))
    passed = True
    for i, p in vectors(pairs, indices):
        x = dict(zip(select(data[1], i), p, strict=True))
        high = floors(i, x, flow)
        coeff = Counter()
        count = dim = 0
        cut = job(i)[0][1]
        for j, d, items in groups:
            if j not in x:
                continue

            def amount(k):
                return factor(j, k, x, high, q, n, cut)

            if design:
                g = propose(x, items, d, j, amount)
                offers.append(g)
            else:
                g = next(claims)
                prove(x, items, d, j, amount, g)
            coeff[j] += g
            if g:
                count += 1
                dim += d
        print("claim", i, count, dim, end=" ", flush=True)
        ok = check(
            data, i, p, coeff, projected=(i == 20), legacy_control=legacy_control
        )
        passed = passed and ok
    if design:
        save(gains, [" ".join(map(str, offers)) + "\n"])
    else:
        need(next(claims, None) is None, "extra claims")
    need(passed, "scalar inequality")


def independent(root, indices, pairs, gains, *, improvements=()):
    from cross_blocks import sectors
    from cross_local import compare
    from direct import load, raw, anchor_ids, interferences, cycles

    data = load(root / "graph.txt", WIDTH)
    m, q, s, scale, arcs = data
    need(
        scale == 10**9
        and all(
            (u % 2) == ((v // 2).bit_count() % 2) for u, v in zip(q, s, strict=True)
        ),
        "parity",
    )
    check_rank([(m[i], s[i], q[i]) for i in range(len(arcs))])
    sites = anchor_ids()
    cycles(sites)
    outputs = interferences(sites)
    need(Counter(outputs[0]) == {3: 36, 7: 18}, "columns")
    tape = root / "pa.txt"
    compare(tape)
    groups = list(sectors(tape, 32, lambda i: True))
    with gzip.open(gains, "rt") as f:
        claims = iter(map(int, f.read().split()))
    for i, p in vectors(pairs, indices):
        raw(
            data,
            i,
            p,
            outputs,
            groups,
            claims,
            projected=(i == 20),
            improvements=improvements,
        )
    need(next(claims, None) is None, "extra claims")


def main(*, improvements=()):
    root = Path(sys.argv[1])
    mode = sys.argv[2]
    path = Path(sys.argv[3])
    src = Path(sys.argv[4])
    ids = jobs(int(root.name))
    need(ids and root.name == src.name, "sector")
    check_tape(root / "pa.txt")
    if mode == "discover":
        discover(root, ids, src / "factors.gz", improvements=improvements)
    elif mode in ("weights", "legacy"):
        weights(root, ids, src / "factors.gz", path, legacy=(mode == "legacy"))
    elif mode in ("propose", "legacy-propose", "condensed"):
        primary(
            root,
            ids,
            path,
            src / "credits.gz",
            mode != "condensed",
            # For the C68 weights rho=.71 is a negative control again.
            legacy_control=mode == "legacy-propose" or bool(improvements),
        )
    elif mode == "direct":
        independent(root, ids, path, src / "credits.gz", improvements=improvements)
    else:
        raise ValueError(mode)
    print("PASS", root.name, mode)


if __name__ == "__main__":
    main()
