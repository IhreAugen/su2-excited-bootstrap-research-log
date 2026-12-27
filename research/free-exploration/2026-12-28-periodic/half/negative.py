"""Reproduce the last insufficient cost estimates. These do not bound a true gap from above."""

from uniform import Q, compare, prove, tail, guard
from integer import routes


def reject(f, *args):
    try:
        f(*args)
    except (ValueError, ArithmeticError):
        return
    raise RuntimeError("test accepted")


if __name__ == "__main__":
    top = max(Q(p["budget"]) for p in routes())
    for r, loss, eps, t in [
        (".506", ".97339", ".00053583", "15"),
        (".507", ".97967", ".00055032", "15.1"),
    ]:
        R, q, e, T = map(Q, (r, loss, eps, t))
        prove(compare(R, q), R, e)
        delta = T * e + Q(3, 2) * sum(tail(R, T))
        guard(delta > top, "insufficient witness changed")
        print(R, T, "cost ceil x1e12", -(-delta * 10**12 // 1), "exceeds", top)
    r = Q(1, 2)
    reject(prove, compare(r, Q(".90")), r, Q(".00045675"))
    reject(prove, compare(r, Q(".93692")), r, Q(".00045"))
    print("rejected reduced loss and reduced bias at 1/2")
