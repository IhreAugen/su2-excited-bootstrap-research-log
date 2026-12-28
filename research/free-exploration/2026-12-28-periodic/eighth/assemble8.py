"""Assemble exact connected overlaps by degree and test the energy identity for every word."""

from collections import defaultdict, Counter
from hashlib import sha256
from itertools import chain
from io import BytesIO
from pathlib import Path
import json
import lzma
import gzip
import sys
import argparse
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "fifth"))
from inputs5 import frozen  # noqa: E402


def require(ok, *args):
    if not ok:
        raise ValueError(args)


def read_weights(data, n):
    frame = data.splitlines()
    require(frame[0] == b"id,n,multiplicity", "weight header")
    out = []
    for i, line in enumerate(frame[1:]):
        j, k, m = map(int, line.split(b","))
        require(i == j and m >= 1 and (k == n if n >= 16 else 2 <= k <= 15), "weight", n, i)
        out.append((k, m))
    require(out, "no weights")
    return out


def table(a, b, aw, bw, match, split14):
    weights = {}
    indices = {}
    for i, (deg, mult) in enumerate(aw):
        weights[a, i] = (deg, mult, 0)
    for j, (row, (deg, mult)) in enumerate(zip(match, bw, strict=True)):
        src, k = row.split()
        key = (src.decode(), int(k))
        require(
            src in ((b"A", b"A15", b"B") if split14 else (b"A", b"B")) and int(k) >= 0, "match", row
        )
        if src == b"A15":
            require(deg == 15, "degree 15")
            key = ("A", int(k) + split14)
        elif src == b"A":
            require(deg != 15, "degree range")
        if key[0] == b:
            require(key not in weights, "duplicate extra", key)
            weights[key] = (deg, 0, mult)
        else:
            k, m, c = weights[key]
            require(k == deg and c == 0, "repeat", key)
            weights[key] = (deg, m, mult)
        indices[key] = j
    require(len(indices) == len(bw), "lost shared word")
    return weights


def digest(data):
    return sha256(data).hexdigest()


def groups(parent, source, mode):
    meta = json.loads((parent / "input.json").read_bytes())
    f = source.read_bytes()
    words = f.splitlines(keepends=True)
    n = meta["split"]
    require(
        meta == dict(split=n, source=digest(f), mode=mode, words=len(words)) and 0 < n <= len(words),
        "input",
        parent,
    )
    for i in range(n):
        root = parent / f"{i:04}"
        rec = json.loads(root.with_suffix(".json").read_bytes())
        data = root.with_suffix(".txt").read_bytes()
        ids = range(i, len(words), n)
        require(
            rec["input"] == digest(b"".join(words[i::n]))
            and rec["result"] == digest(data)
            and rec["count"] == len(ids)
            and rec["group"] == i,
            "shard",
            i,
        )
        for k, v in zip(ids, data.splitlines(keepends=True), strict=True):
            require(k == int(v.split(None, 1)[0]), "stride", k)
            yield v


def stored(n):
    return gzip.decompress((HERE.parent / "longer" / f"pressure{n}.txt.gz").read_bytes())


def prepare(base, n, direct):
    split14 = 0
    if n == 15:
        low = (
            frozen("weights.csv")
            + (HERE.parent / "longer" / "weights14.csv").read_bytes().partition(b"\n")[2]
        )
        aw = read_weights(low, 15)
        split14 = len(aw)
        aw += read_weights((HERE.parent / "longer" / "weights15.csv").read_bytes(), 15)
        b = base / "lower"
        arows = chain(*(open(base / f"eight{n}.out", "rb") for n in (13, 14, 15)))
        brows = open(base / "low460", "rb")
        acheck = chain(*(BytesIO(src) for src in (frozen("connected"), stored(14), stored(15))))
        bcheck = None
    else:
        a = base / "generated" / str(n)
        b = base / "cube3" / str(n)
        aw = read_weights((a / "weights.csv").read_bytes(), n)
        if n == 17:
            arows = open(base / "full17.heat", "rb")
            brows = open(base / "extra17.heat", "rb")
            acheck = open(base / "plain17.out", "rb")
            bcheck = open(base / "extra17.press", "rb")
        else:
            arows = groups(base / "heat_b", a / "feed.in", "8")
            brows = groups(base / "heat3", b / "extra.in", "8")
            acheck = groups(base / "press_b", a / "feed.in", "pressure") if direct else None
            bcheck = groups(base / "press3", b / "extra.in", "pressure") if direct else None
    bw = read_weights((b / "weights.csv").read_bytes(), n)
    return (
        split14,
        table("A", "B", aw, bw, (b / "match.csv").read_bytes().splitlines(), split14),
        [(arows, acheck), (brows, bcheck)],
    )


def combine(base, n, out, direct=True):
    split14, weights, inputs = prepare(base, n, direct)
    C = [defaultdict(Q), defaultdict(Q)]
    counts = Counter()
    by_order = defaultdict(Q)
    with lzma.open(HERE.parent / "tiers" / "seven.xz", "rb") as old:
        for key, (series, refs) in zip("AB", inputs, strict=True):
            label = sha256()
            pressure = sha256()
            if refs is None:
                both = ((row, None) for row in series)
            else:
                both = zip(series, refs, strict=True)
            for i, (row, check) in enumerate(both):
                require(row.endswith(b"\n"), "partial row")
                lab, *terms = row.split()
                idx = int(lab)
                label.update(row)
                ix = i if n == 15 else idx
                deg, m, m3 = weights.pop((key, ix))
                if n == 15:
                    require(idx == (ix - split14 if key == "A" and deg == 15 else ix), "reset", ix)
                counts[key, deg] += 1
                clipped = [lab]
                prev = (0, 0)
                values = {j: Q() for j in range(max(1, deg - ((n + 1) // 2)), deg // 2 + 1)}
                for entry in terms:
                    col, energy, v = entry.split(b":")
                    j, e = int(col), int(energy)
                    coeff = Q(v.decode())
                    require(
                        prev < (j, e) and j in values and e > 0 and coeff, "support", key, ix, entry
                    )
                    prev = (j, e)
                    if deg - j <= 7:
                        clipped.append(entry)
                    values[j] += e * coeff
                    for weight, box in ((m, 0), (m3, 1)):
                        if weight:
                            C[box][j, deg - j, e] += weight * coeff
                p = values[deg // 2] / 4
                require(all(x == 4 * p for x in values.values()), "derivative", key, ix)
                if n == 15 and key == "A" and deg != 15:
                    require(next(old) == b" ".join(clipped) + b"\n", "old columns", ix)
                if check is not None:
                    k, q, *_ = check.split()
                    require(k == lab and Q(q.decode()) == p, "direct", key, idx)
                pressure.update(f"{idx} {p}\n".encode())
                by_order[0, deg] += m * p
                by_order[1, deg] += m3 * p
            print(
                "rows",
                key,
                n,
                sum(v for (k, d), v in counts.items() if k == key),
                "direct",
                refs is not None,
                label.hexdigest(),
                pressure.hexdigest(),
                flush=True,
            )
        require(n != 15 or next(old, None) is None, "incomplete")
    require(not weights, "missing", len(weights))
    for i, box in enumerate("AB"):
        with (out / f"{box}{n}.txt").open("x") as f:
            for k, v in sorted(C[i].items()):
                if v:
                    print(*k, v, file=f)
        with (out / f"{box}{n}.energy").open("x") as f:
            for (j, d), v in sorted(by_order.items()):
                if i == j:
                    print(d, v, file=f)
        print(
            "entries",
            box,
            n,
            sum(bool(v) for v in C[i].values()),
            "pressure_x1e14",
            (by_order[i, n] * 10**14).floor(),
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int, nargs="+", choices=[15, 16, 17])
    p.add_argument("--skip-direct16", action="store_true")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True)
    for n in args.n:
        combine(args.base, n, args.out, not args.skip_direct16)
