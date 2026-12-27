"""Examples where the test cannot certify the requested conclusion."""

from fractions import Fraction as Q
from dominance import graph, read, verify, require
from heat import tail
from schur import data, check


def reject(label, fn, *args):
    try:
        fn(*args)
    except (ValueError, ArithmeticError) as ex:
        print("rejected", label, str(ex)[:100])
    else:
        raise ValueError(("accepted", label))


if __name__ == "__main__":
    g = graph()
    p, w = next(read())
    require(len(w) > 2, "length")
    reject("unit weights", verify, g, p, [1] * len(w))
    reject("missing weight", verify, g, p, w[:-1])
    reject("zero", verify, g, p, [0] + w[1:])
    reject("excess slope", verify, g, (Q(16, 25), "slope", Q(1, 5)), w)
    reject("short time", tail, Q(1, 2), 1)
    reject("unit weights, Schur", check, data(), *p, [1] * len(w))
