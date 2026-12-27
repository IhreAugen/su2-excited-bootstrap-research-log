"""Reject corrupted witnesses and repeat a failed step-size choice."""

from copy import deepcopy
from pathlib import Path
import json

from check import verify
from fractions import Fraction as F
from design import extend, geometric


def rejection(doc, reason):
    try:
        verify(doc)
    except ArithmeticError as e:
        kind = e.args[0]
        if isinstance(kind, tuple):
            kind = kind[0]
        if kind == reason:
            return
        raise
    raise ArithmeticError("invalid mutation accepted")


if __name__ == "__main__":
    book = json.loads(Path(__file__).with_name("paths.json").read_text())
    for doc in book:
        c = deepcopy(doc)
        c["path"][0][2] = "1000"
        rejection(c, "input")
        c = deepcopy(doc)
        c["path"][0][3] = "1e-70"
        rejection(c, "output")
        c = deepcopy(doc)
        c["coverage"].pop()
        rejection(c, "missing sizes")
        c = deepcopy(doc)
        c["gap"] = "20"
        rejection(c, "tail rate")
    print(4 * len(book), "damaged witnesses rejected")

    original = deepcopy(next(c for c in book if c["start"] == 3 and c["finish"] == 5))
    schedule = geometric(5, 12, F(13, 10))
    for _ in range(7):
        schedule.append(schedule[-4] * 2)
    _, original["path"] = extend(3, 5, schedule, 0.016)
    rejection(original, "basin")
    print("3 to 5: the ratio 13/10 used to choose integer sides fails the tail test")
    # A suboptimal route with the same start: double each side immediately.
    try:
        extend(6, 12, [12 * 2**j for j in range(1, 8) for _ in range(4)], 0.041)
    except ValueError as e:
        print("6 to 12: immediate doublings stopped at", e)
    else:
        raise ArithmeticError("failure was not reproduced")
