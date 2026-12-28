"""Original failed graph proposals and two exact obstructions to reusing earlier trial constants."""

from operator_rows import read, Q, system, verify, need, HERE
from pathlib import Path
import gzip
import sys

TRIED = ["2.48", "2.22", "1.91", "1.61", "1.31", "1.03"]


def cases():
    for i, value in enumerate(TRIED):
        yield Q(i + 11, 20), "gt12", Q(value)


def design(path):
    from iterate import edges, propose

    graph = read()
    bonds = edges(graph)
    with (
        Path(path).open("xb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out,
    ):
        for case in cases():
            pairs, _, _ = propose(graph, bonds, case, forms=system)
            row = " ".join([*map(str, case), *(f"{a}:{b}" for a, b in pairs)])
            out.write((row + "\n").encode("ascii"))


def check():
    graph = read()
    print("R kind m first_negative_row sector q diagonal_normalized_floor_x1e12")
    with gzip.open(HERE / "failed.gz", "rt") as f:
        for case, line in zip(cases(), f, strict=True):
            r, k, t, *items = line.split()
            need((Q(r), k, Q(t)) == case, "case")
            pairs = [tuple(map(int, word.split(":"))) for word in items]
            try:
                verify(graph, case, pairs, forms=system)
            except ArithmeticError as ex:
                tag, key, i, excess = ex.args[0]
                need(tag == "row" and key == case and excess < 0, "target")
                _, sector, q = graph[1][i]
                used, p, w, d = system(case, graph[1], graph[3])
                a = case[0] / graph[0]
                from math import lcm

                den = lcm(
                    *(
                        c.denominator
                        for c in [a, *p.values(), *w.values(), *(a * a / u for u in d.values())]
                    )
                )
                x = pairs[used.index(i)][0]
                print(*key, i, sector, q, excess * 10**12 // (den * x * x), flush=True)
            else:
                raise ArithmeticError("a previously rejected row passed")
    from spectrum import energy, data, trial, bilinear, SHAPE
    from uniform_gap import SHORT, LONG, support, polys

    _, N, _, _ = data()[0]
    v = trial(7, SHAPE)
    delta = energy()(Q(1)) - Q(14, 1000) * bilinear(N, v, v)(Q(1))
    need(delta < 0, "previous shift")
    print("4.483 shift at one margin_x1e12", delta * 10**12 // 1)
    a = polys(Q(".66"), Q(".057446"), amplitude=4, electric=support, short=SHORT, long=LONG)[2]
    need(a[0] < 0 < a(Q(".66")), "amplitude")
    print(
        "4 instead of 10 at .66, reduced constant and endpoint x1e12",
        a[0] * 10**12 // 1,
        a(Q(".66")) * 10**12 // 1,
    )


if __name__ == "__main__":
    if len(sys.argv) == 2:
        design(sys.argv[1])
    else:
        check()
