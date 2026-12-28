"""Deliberately damage the low witness, physical ranges and spectral estimates."""

from support import read, records, verify, system, Q
from trace37 import tail, supports


def reject(name, f):
    try:
        f()
    except ArithmeticError as err:
        print("rejected", name, str(err.args[0][0]))
        return
    raise AssertionError(name)


if __name__ == "__main__":
    d = read()
    case, w = list(records())[3]
    reject("missing component", lambda: verify(d, case, w[1:]))
    reject("negative", lambda: verify(d, case, [-1] + w[1:]))
    reject("flat vector", lambda: verify(d, case, [1] * len(w)))
    reject("large slope", lambda: system(d, (Q(".67"), "slope", Q(".02"))))
    reject("domain", lambda: supports(Q(".671")))
    reject("time", lambda: tail(Q(".6"), Q(1)))
