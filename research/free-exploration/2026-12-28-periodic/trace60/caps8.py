"""Adapt balance/caps.py to the 53/50 pressure, the first winding sector and longer intervals."""

import argparse
import gzip
import json
import sys
from pathlib import Path
from functools import cache

ROOT = Path(__file__).resolve().parent
D = ROOT.parent
sys.path.insert(0, str(D / "lever"))
from spectrum import Q, need, lower, LOWER  # noqa: E402
from operator_rows import read, verify  # noqa: E402

REFERENCE = Q(53, 50)
UPPER = Q(9459, 100000)

CASES = (
    "1.0",
    "0.6",
    "0.7",
    "0.3",
    "0.12",
    "1.6",
    "1.12",
    "2.0",
    "2.12",
    "3.0",
    "6.0",
    "7.0",
    "8.18",
    "9.18",
    "8.26",
    "9.26",
)


@cache
def spec(path):
    raw = json.loads(Path(path).read_bytes())
    R, left, beta, lift, cap = (Q(raw[k]) for k in ["R", "left", "beta", "lift", "cap"])
    shape = {int(k): Q(v, 100000) for k, v in raw["shape_1e5"].items()}
    levels = {k: Q(v, 1000) for k, v in raw["levels_1e3"].items()}
    ref = json.loads((D / "window52/106.json").read_bytes())
    need(
        Q(ref["lambda"]) == REFERENCE and Q(ref["upper"]) == UPPER and LOWER == Q("4.469"),
        "constants",
    )
    need(
        Q(".7055") <= left < R <= Q(".8")
        and R >= Q(".71")
        and beta > 0
        and lift >= 0
        and cap > LOWER,
        "range",
    )
    need(tuple(levels) == CASES and all(v > 0 for v in levels.values()), "rank cases")
    need(levels["0.6"] <= levels["0.7"] <= levels["0.3"], "nested indices")
    return R, left, beta, lift, cap, shape, levels


def magnetic(R, q):
    return R * (Q(q, 4) + 54 * UPPER) / REFERENCE


def tail(R, q):
    return Q(q, 4) + LOWER * R**2 - magnetic(R, q)


def active(kind, i, s, q):
    if kind == "support":
        return s == 0
    code, cut = map(int, kind.split("."))
    if code in (8, 9):
        return q > cut and q % 2 == code - 8
    if code == 0 and cut in (3, 7):
        return s == 0 and i != cut
    return s == code and q > cut


def interpolation(path):
    R, left, beta, lift, cap, shape, levels = spec(path)
    for kind, b in levels.items():
        s, cut = map(int, kind.split("."))
        c = "gap" if kind == "1.0" else "gt6" if (s in (0, 1, 2) and cut != 12) else "gt12"
        a = Q(".55")
        need(a <= left and lower(a, c) - b >= LOWER * (R - a) ** 2, "chord", kind)
    # One operator chord for the whole neutral subspace. When needed, mix
    # the zero and .70 chords with one common weight, never layer by layer.
    mix = Q(json.loads(path.read_bytes()).get("mix", "1"))
    anchor = Q(".7")
    floor = lower(anchor, "gt6") - LOWER * (R - anchor) ** 2
    need(0 <= mix <= 1 and anchor <= left and mix >= 1 - R / REFERENCE, "chord slope")
    for q in list(shape) + [64]:
        h = Q(q, 4)
        sup = shape.get(q, tail(R, q))
        need(sup <= mix * (h - LOWER * R**2) + (1 - mix) * floor, "neutral chord", q)
        need(
            0 < sup + lift and (1 + beta) * (sup + lift) > beta * (h + cap * R**2 + magnetic(R, q)),
            "inverse",
            q,
        )
    need((1 + beta) * (1 - R / REFERENCE) > beta * (1 + R / REFERENCE), "inverse slope")


def form(case, labels, levels):
    R, kind, path = case
    a, _, _, _, _, shape, table = spec(path)
    need(
        a == R and labels[0] == (9, 1, 6) and labels[3] == (36, 0, 12) and labels[7] == (18, 0, 12),
        "labels",
    )
    ids = [i for i, (_, s, q) in enumerate(labels) if active(kind, i, s, q)]
    qs = {labels[i][2] for i in ids}
    need(ids and min(qs) >= 6 and (kind == "1.0" or min(qs) > 6), "deletions")
    if kind == "support":
        need(set(shape) == qs | set(range(38, 63, 2)), "finite support")
        used = range(38, 63, 2)
        hi = {q: tail(R, q) - shape[q] for q in used}
    else:
        c, cut = map(int, kind.split("."))
        need(
            min(qs) > (0 if kind == "1.0" else 6 if (c in (0, 1, 2) and cut != 12) else 12),
            "anchor",
        )
        odd = c in (2, 3, 9)
        need(all(q % 2 == odd for q in qs), "parity")
        start = 37 if odd else 38
        need(tail(R, start) > table[kind] and R < REFERENCE, "infinite tail")
        hi = {q: tail(R, q) - table[kind] for q in levels if q % 2 == odd}
    need(all(v > 0 for v in hi.values()), "high contact")
    # Other parities are disconnected. Dummy denominators enter the proposal only.
    hi.update({q: Q(1) for q in levels if q not in hi})
    P = {q: Q(q, 4) + LOWER * R**2 - (shape[q] if kind == "support" else table[kind]) for q in qs}
    return ids, P, {q: magnetic(R, q) for q in qs}, hi


def rows(path, source):
    R = spec(path)[0]
    with gzip.open(source, "rt") as f:
        for kind, line in zip(("support", *CASES), f, strict=True):
            a, k, *rest = line.split()
            need(Q(a) == R and k == kind, "order")
            yield (R, kind, path), [tuple(map(int, z.split(":"))) for z in rest]


def check(path, source, data=None):
    if data is None:
        data = read()
    interpolation(path)
    print("R case rows contact min_floor_x1e12 scale")
    for case, pairs in rows(path, source):
        ids = form(case, data[1], data[3])[0]
        need(
            all(
                not q or (q <= 62 and (q - data[1][i][2]) % 2 == 0)
                for i in ids
                for j, q, b in data[2][i]
            ),
            "contact parity",
        )
        print(*case[:2], *verify(data, case, pairs, forms=form), flush=True)


def propose_file(path, out):
    from iterate import edges, propose

    R = spec(path)[0]
    data = read()
    bonds = edges(data)
    with out.open("xb") as sink, gzip.GzipFile(filename="", fileobj=sink, mode="wb", mtime=0) as f:
        for kind in ("support", *CASES):
            case = R, kind, path
            pairs, it, rho = propose(data, bonds, case, forms=form)
            print("candidate", R, kind, it, round(rho, 8), flush=True)
            verify(data, case, pairs, forms=form)
            f.write((" ".join([str(R), kind, *[f"{x}:{y}" for x, y in pairs]]) + "\n").encode())
    check(path, out, data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("spec", type=Path)
    p.add_argument("--design", type=Path)
    args = p.parse_args()
    if args.design:
        propose_file(args.spec, args.design)
    else:
        check(args.spec, args.spec.with_suffix(".gz"))
