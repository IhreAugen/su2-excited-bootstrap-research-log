"""Negative tests for the 13th-order overlap certificate, with all other choices fixed."""

from fractions import Fraction as Q
from pathlib import Path
import sys
from assemble import read
from bridge import check, load
from inputs import guard


def tested(work):
    state = read(work, 13)
    base = load()[0]
    for i, candidates, label in [
        (0, [".351"], "small-box Schur"),
        (1, [53, 62], "thermal"),
        (2, ["12.45"], "small-box Schur"),
        (3, [0, 1], "large-box comparison"),
        (4, [".23"], "loop Schur"),
        (5, [".287"], "larger electric"),
        (6, [".00001958"], "large-box comparison"),
    ]:
        for candidate in candidates:
            row = base.copy()
            row[i] = candidate
            try:
                bound = check(row, state, show=False)
            except ValueError as err:
                guard(label in str(err), (label, err))
                print("not certified", i, candidate, label)
            else:
                guard(label == "thermal" and bound > Q(".0039"), ("test accepted", i, candidate))
                print("not certified", i, candidate, label, "x 1e10 floor", 10**10 * bound // 1)
    print("positive times under the rational certificate, tested from 51 to 64")
    print([t for t in range(51, 65) if check([base[0], t, *base[2:]], state, show=False) < Q(".0039")])


if __name__ == "__main__":
    tested(Path(sys.argv[1]))
