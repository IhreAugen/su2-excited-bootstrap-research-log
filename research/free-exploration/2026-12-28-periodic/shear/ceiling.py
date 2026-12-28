"""Necessary conditions for using the 28 shifted paths with a restricted cubic trial."""

from rational import Q, HERE, book, demand, exponential, SCALE
from pathlib import Path
import sys
import csv

sys.path.insert(0, str(HERE.parent / "anchors"))
from obstruction import prove_window, choose  # noqa: E402
from geometry_guard import populations  # noqa: E402

X = Q("4.1888")
MAX = Q(".01505")
CUBE = Q(".003017")
EARLY = Q(".001876")


def specs():
    yield "cube", 6, Q(".7371"), CUBE
    yield "cube", 7, Q(".84"), CUBE
    yield "early", 6, Q(".7038"), EARLY
    yield "early", 7, Q(".8025"), EARLY


def lo(x):
    if x >= 0:
        return Q(SCALE, exponential(x)[1])
    return Q(exponential(-x)[0], SCALE)


def hi(x):
    return 1 / lo(-x)


def time():
    demand(
        populations((2, 3, 3)) == [9, 6, 6] and populations((3, 3, 3)) == [9, 9, 9],
        "line multiplicities",
    )
    demand(all(Q(r["start"]) > X and Q(r["budget"]) <= MAX for r in book()), "shift paths")
    t = 2 * MAX / (3 * CUBE)
    m = 27 * lo(-Q(9, 4) * max(2, t)) - hi(-X)
    demand(m > 0, "cube")
    print("direct margin floor_1e12", m * 10**12 // 1)
    b = 3 * EARLY / 2
    a = Q(".7832")
    demand(MAX / b < 6 and X * b / MAX > a, "slope")
    tests = []
    for i in range(30):
        v, u = Q(i + 1, 10), Q(i, 10)
        w = max(lo(-3 * v / 2), 9 * lo(-Q(3, 2) * max(v, 3)))
        w += max(2 * lo(-9 * v / 4), 12 * lo(-Q(9, 4) * max(v, 2)))
        tests.append(3 * w * lo(a * u) / 2 - 1)
    m = min(tests)
    demand(m > 0, "short intervals")
    print("first 30 margins minimum floor_1e12", m * 10**12 // 1)
    v = Q("4.485")
    # Convex minorant exp(a t)*(exp(b t)-1) plus two pure exponentials.
    data = [(a + b, Q(1)), (a, Q(-1)), (a + b - Q(3, 2), Q(27, 2)), (a + b - Q(9, 4), Q(18))]
    f = sum(c * (lo(t * v) if c > 0 else hi(t * v)) for t, c in data)
    p = sum(t * c * (lo(t * v) if t * c > 0 else hi(t * v)) for t, c in data)
    q = sum(t * c * (hi(t * v) if t * c > 0 else lo(t * v)) for t, c in data)
    demand(f > Q("1.00034") and 0 < p <= q < Q(".00006") and f - (v - 3) * q > 1, "tangent")
    print(
        "large times reference lower, derivative lower/upper in 1e-12",
        f * 10**12 // 1,
        p * 10**12 // 1,
        -(-q * 10**12 // 1),
    )


def run(file):
    time()
    print("mode order begin cost intervals")
    with file.open() as f:
        rows = csv.reader(f)
        for key, k, start, d in specs():
            a = start
            n = 0
            while a < 1:
                tag, j, m, s, *v = next(rows)
                b = Q(s)
                demand((tag, int(j), Q(m)) == (key, k, a) and a < b <= 1, "intervals")
                prove_window(k, d, a, b, list(map(int, v)))
                n += 1
                a = b
            print(key, k, start, d, n, flush=True)
        demand(next(rows, None) is None, "extra rows")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        choose(Path(sys.argv[1]), specs=specs)
    else:
        run(HERE / "vectors.csv")
