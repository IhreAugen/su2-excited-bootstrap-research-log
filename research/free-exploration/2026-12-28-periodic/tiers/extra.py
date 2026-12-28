"""Two more min-max comparisons using the existing, unmodified 36-quarter graph."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import gzip

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "filters"))
from support import read, verify, need, BASE, LAMBDA, COST  # noqa: E402


def cases():
    for r in (Q(".575"), Q(".67")):
        for key, c in [("gt24", Q(".095")), ("gt27", Q(".014"))]:
            yield r, key, diff(r, c)


def diff(r, c):
    return Q(37, 4) * (1 - r / LAMBDA) + BASE * r * r - 54 * COST * r / LAMBDA - c


def design(path):
    from design import connections, propose

    d = read()
    bonds = connections(d)
    with Path(path).open("x") as f:
        for p in cases():
            w = propose(d, bonds, p)
            print(*p, *verify(d, p, w), flush=True)
            print(*p, *w, file=f, flush=True)


def test(path=None):
    if path:
        from uncut import raw_graph, run

        d = raw_graph(path)
    else:
        d = read()
    with gzip.open(HERE / "low.txt.gz", "rt") as f:
        for p in cases():
            r, k, x, *row = next(f).split()
            need(p == (Q(r), k, Q(x)), "label")
            w = list(map(int, row))
            print(*p, *(run(d, *p, w) if path else verify(d, p, w)), flush=True)
        need(not f.read(), "end")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--design":
        design(sys.argv[2])
    else:
        test(sys.argv[1] if len(sys.argv) > 1 else None)
