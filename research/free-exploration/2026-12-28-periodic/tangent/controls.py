"""Limitations and failed envelope. Also check crossovers on exactly the same time grid."""

import csv
from itertools import combinations
from fourth import ROOT, Q, masks, heat, need
from damping import heat as second
from energy import polynomials
from polarized import polynomial
from enclose import verify, phi, routes


def rejected(name, call):
    try:
        call()
    except (ValueError, ArithmeticError):
        print("rejected", name)
        return
    raise RuntimeError(name)


def shortcuts():
    # H=[[2,-1],[-1,2]], M=I, S=diag(0,3/2). Both differences have determinant 0.
    # Taking a componentwise maximum gives a negative form at (1,1).
    need(1 * 1 - 1 == 0 and 2 * Q(1, 2) - 1 == 0 and 1 + Q(1, 2) - 2 < 0, "counterexample")
    print("max shortcut, quadratic form at (1,1)", Q(3, 2) - 2)
    # The same center argument fails with two short directions.
    p = masks((2, 2, 3))
    z = [x ^ y for x, y in combinations(p, 2)]
    need(len(set(z)) < len(z), "parity collision")
    print("2x2x3 unordered pairs and distinct sums", len(z), len(set(z)))


def compare():
    data = {}
    with (ROOT / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            t = list(map(Q, row))
            data[t[0]] = t
    R = Q(".7")
    _, T, t, w, e, s, g = data[R]
    need(polynomials(R, w, 0) == polynomial(R, w), "same old polynomial")
    x = routes()[s][0]
    print("R t T s", R, t, T, s)
    for tag, z in [("second", second(R, t)), ("fourth", heat(R, t, False)), ("both", heat(R, t))]:
        slack = phi(x * t / T)[0] - t * e - 3 * z / 2
        print(tag, "early_floor_x1e12", slack * 10**12 // 1)
        need((slack > 0) == (tag == "both"), tag)
    R, T, u, w, e, s, g = data[Q(".7055")]
    before = polynomials(R, w, 0)[2]
    after = polynomials(R, w)[2]
    print("R", R, "reduced origin old new floors_x1e12", *(p(0) * 10**12 // 1 for p in [before, after]))
    need(before(0) < 0 < after(0) and before(R) == after(R), "reduction")
    rejected("halved energy difference", lambda: verify(R, T, u, w, e / 2, s, g))
    rejected("doubled mass", lambda: verify(R, T, u, w, e, s, 2 * g))
    rejected("outside domain", lambda: heat(Q(".66"), u))
    rejected("too early", lambda: heat(R, Q(7)))
    rejected("using a failed row", lambda: verify(*data[Q(".706")][:-1], g))


if __name__ == "__main__":
    shortcuts()
    compare()
