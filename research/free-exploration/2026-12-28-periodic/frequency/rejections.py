"""The earlier three-power trial fails the proposed secant bound. Exercise denominator and table guards."""

from certificate import bern, P, Q, X, upper_error, compute
from rational import step, ONE, even, trial_form, pairing
from gaps import reduced, guard
from replay import identity


def unshifted():
    v = {(0, 0): ONE}, ONE
    for _ in range(3):
        v = step(v)
    h = step(v)
    vals = [pairing(v, v), pairing(v, h), pairing(h, h), pairing(h, h, True)]
    vals.extend(trial_form(v, reduced(name)) for name in ("self", "side"))
    data = {name: even(pair) for name, pair in zip("UXZGDC", vals, strict=True)}
    x, _, eps, _, res = compute(data)
    e = upper_error(0, Q(1, 8), x, eps, res)
    guard(e > Q(1, 1000), "unexpected three-power error bound")
    print("unshifted trial: error budget above 0.001, rejected")


def reject(fn, *args):
    try:
        fn(*args)
    except (ArithmeticError, ValueError):
        return
    raise ArithmeticError("accepted invalid input")


if __name__ == "__main__":
    unshifted()
    for q in (X, 1 - X, (2 * X - 1) ** 2):
        reject(bern, P([1]), q, 0, 1)
    reject(identity, b"wrong table")
    print("three pole tests and a changed table rejected")
