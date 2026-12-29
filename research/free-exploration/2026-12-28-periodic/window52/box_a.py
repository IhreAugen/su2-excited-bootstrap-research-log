"""Untruncated A=(2,3,3) comparison via the 52-window pressure at 53/50."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import gzip
import json

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("profiles", "lever")]
from rows import read, verify, need  # noqa: E402

REFERENCE = Q(53, 50)
UPPER = Q(9459, 100000)
SHIFT = Q(4469, 1000)


def targets():
    packet = json.loads((HERE / "106.json").read_text())
    need(Q(packet["lambda"]) == REFERENCE and Q(packet["upper"]) == UPPER, "comparison")
    for r, t in [("1", "1/16"), ("1.01", ".035"), ("1.022", ".005"), ("1.023", ".0025")]:
        yield Q(r), "gap", Q(t)


def support(case, labels, levels):
    r, kind, t = case
    need(0 < r < REFERENCE and kind == "gap" and t > 0, "case")

    def p(q):
        return Q(q, 4) + SHIFT * r * r - t

    def L(q):
        return (Q(q, 4) + 54 * UPPER) * r / REFERENCE

    need(p(38) - L(38) >= p(37) - L(37) > 0, "tail")
    need(all(0 < q <= 36 for _, s, q in labels) and min(levels) >= 37, "cut")
    qset = {q for _, s, q in labels}
    return (
        list(range(len(labels))),
        {q: p(q) for q in qset},
        {q: L(q) for q in qset},
        {q: p(q) - L(q) for q in levels},
    )


def records(path=HERE / "short.gz"):
    with gzip.open(path, "rt") as src:
        for case, row in zip(targets(), src, strict=True):
            r, t, *words = row.split()
            need((Q(r), "gap", Q(t)) == case, "parameters")
            yield case, words


def check(path=HERE / "short.gz"):
    data = read()
    print("R compression rows contact min_slack_x1e12 max_weight")
    for case, words in records(path):
        pairs = [tuple(map(int, pair.split(":"))) for pair in words]
        print(case[0], case[2], *verify(data, case, pairs, forms=support), flush=True)


def search(path):
    from iterate import edges, propose

    data = read()
    graph = edges(data)
    with (
        Path(path).open("xb") as dest,
        gzip.GzipFile(filename="", mode="wb", fileobj=dest, mtime=0) as gz,
    ):
        for case in targets():
            pairs, n, rho = propose(data, graph, case, forms=support)
            print(*case, n, float(rho), flush=True)
            print(*verify(data, case, pairs, forms=support), flush=True)
            row = " ".join([str(case[0]), str(case[2]), *(f"{u}:{v}" for u, v in pairs)])
            gz.write((row + "\n").encode())


def direct(raw, path=HERE / "short.gz"):
    from original import raw_graph, verify_raw

    graph = raw_graph(raw)
    print("R compression rows high min_slack_x1e12")
    for (r, k, t), words in records(path):
        out = verify_raw(
            graph, k, r, t, words, reference=REFERENCE, pressure=54 * UPPER, lower=SHIFT
        )
        print(r, t, *out, flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["search"]:
        search(*sys.argv[2:])
    elif sys.argv[1:2] == ["direct"]:
        direct(*sys.argv[2:])
    else:
        check(*sys.argv[1:])
