"""Adversarial edits must not pass the rational checker."""

from copy import deepcopy
from integer import routes, verify
from fractions import Fraction as Q


def denied(change, why):
    case = deepcopy(routes()[-1])
    change(case)
    try:
        verify(case)
    except ArithmeticError as e:
        print(why, "rejected at", e)
        return
    raise ArithmeticError(("accepted", why))


def rotate_test():
    # Within a row where the selected old coordinate is not minimal, disallow
    # the permutation and check failure of that witness with the old labels.
    from integer import two

    r = routes()[-1]
    x = [(100, 2, 2, 2), (r["initial"], 3, 3, 3)]
    row = [Q(r["budget"]) * r["initial"] / 100, Q()]
    for k, (i, to, j, t, b) in enumerate(r["path"], 1):
        y = x[-1]
        w = x[j]
        if i and min(w[1:]) < w[i]:
            if w[i] == y[i] or row[j] > two(Q(t), Q(y[i], w[i]))[1]:
                print("fixed coordinate fails at step", k, "old", w, "current", y)
                return
        x.append(y[:i] + (to,) + y[i + 1 :])
        row = [val * to / y[i] + Q(b) for val in row] + [Q()]
    raise ArithmeticError("no witness for rotation")


if __name__ == "__main__":
    denied(lambda r: r.update(budget=".00815"), "excess input")
    denied(lambda r: r.update(gap=".02"), "excess gap")
    denied(lambda r: r["cover"].pop(0), "dropped sizes")
    denied(lambda r: r["path"][2].__setitem__(2, 3), "future predecessor")
    denied(lambda r: r["path"][-1].__setitem__(1, r["path"][-1][1] - 1), "short terminal step")
    denied(lambda r: r.update(initial=99), "time below T")
    rotate_test()
