"""Independent point tests of the one-link Haar and character formulas.

Expand one free quaternion into four real indeterminates. Integrate monomials
on the unit sphere by their elementary Dirichlet moments. No word contraction,
Casimir rule or Fourier projection from the solver enters these expected values.
"""

from fractions import Fraction as Q
from math import prod
from characters import convolution, channels, full_haar
from lattice import guard
from vacuum import wave_columns, rounded_up


def add(a, b, scale=1):
    out = a.copy()
    for m, c in b.items():
        out[m] = out.get(m, 0) + c * scale
    return {m: c for m, c in out.items() if c}


def mul(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            w = tuple(sorted(m + n))
            out[w] = out.get(w, 0) + c * d
    return {m: c for m, c in out.items() if c}


def scalar(v):
    return {(): Q(v)} if v else {}


def quaternion(v):
    return tuple(map(scalar, v))


one = quaternion((1, 0, 0, 0))
variable = tuple({(i,): Q(1)} for i in range(4))
fixed = {1: (1, 2, 2, 4), 2: (2, -4, 1, 2), 3: (-2, 2, 4, 1), 4: (4, -1, 2, 2)}
points = {k: quaternion(Q(x, 5) for x in c) for k, c in fixed.items()}


def times(a, b):
    out = [{} for _ in range(4)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            sign = 1 if i * j == 0 or j == i % 3 + 1 else -1
            out[i ^ j] = add(out[i ^ j], mul(x, y), sign)
    return tuple(out)


def trace(word, values):
    q = one
    for e in word:
        a = values[abs(e)]
        if e < 0:
            a = (a[0],) + tuple(add({}, x, -1) for x in a[1:])
        q = times(q, a)
    return add({}, q[0], 2)


def value(m, values):
    x = scalar(1)
    for word in m:
        x = mul(x, trace(word, values))
    return x


def mean(a):
    out = Q()
    for m, c in a.items():
        powers = tuple(m.count(j) for j in range(4))
        if all(k % 2 == 0 for k in powers):
            numerator = prod(prod(range(1, k, 2)) for k in powers)
            out += c * Q(numerator, prod(range(4, len(m) + 3, 2)))
    return out


def on_point(a):
    return sum(c * value(m, points).get((), Q()) for m, c in a.items())


def check_integrals():
    tests = [
        ((1,),),
        ((1, 2, -1, -3),),
        ((-1, 2, -1, 3),),
        ((1, 2), (1, -3)),
        ((1, -2), (-1, 3)),
        ((1, 2, 1, -3, -1, 4),),
        ((-1, 2, -1, 3, 1, -2), (1, -4)),
        ((-1, 2, 1, 3), (1, -4), (-1, 2)),
        ((1, 2), (1, 2), (1, 3), (-1, 4), (1, 4), (-1, -3)),
        ((1, 2, 1, 2, -1, 3, 1, 4, -1, -2, 1, -3),),
    ]
    for k, q in points.items():
        guard(trace((k, -k), points) == scalar(2), k)
    # The variable 5 duplicates the evaluation point of link 1.
    tr = trace((-1, 5), {1: variable, 5: points[1]})
    chars = [scalar(1), tr]
    for _ in range(6):
        chars.append(add(mul(tr, chars[-1]), chars[-2], -1))
    total = 0
    for m in tests:
        degree = sum(w.count(1) + w.count(-1) for w in m)
        raw = value(m, {**points, 1: variable})
        blocks = dict(channels(m, 1))
        for j in range(degree + 1):
            projected = (j + 1) * mean(mul(raw, chars[j]))
            guard(projected == on_point(convolution(m, 1, j)), ("convolution", m, j))
            guard(projected == on_point(blocks.get(j, {})), ("top complement", m, j))
            total += 1
        guard(mean(raw) == on_point(convolution(m, 1, 0)), ("Haar", m))
    print("quaternion words", len(tests), "projection evaluations", total)


def check_vacuum():
    # For tr U on a single variable Haar S^3 the even moments count Catalan paths.
    catalan = 1
    for n in range(7):
        guard(full_haar(((1,),) * (2 * n)) == catalan, ("even", n))
        guard(full_haar(((1,),) * (2 * n + 1)) == 0, ("odd", n))
        catalan = (4 * n + 2) * catalan // (n + 2)
    rules = (((1,),), (1,), (4,))
    first, e1 = wave_columns(rules, True)
    guard(first == [((1,), Q(1, 36))] and e1 == 0, "single plaquette at first order")
    _, e2 = wave_columns((rules[0], (2,), rules[2]), True)
    guard(e2 == -Q(1, 12), "single plaquette energy at second order")
    # Two independent loops give no mixed log coefficient.
    loops = (((1,), (2,)), (2, 2), (4, 4))
    guard(wave_columns(loops, True) == ([], Q()), "disconnected cancellation")
    for u in (Q(0), Q(25, 49), Q(2, 7), Q(1, 10**44), Q(10**43 + 37, 29)):
        t = rounded_up(u)
        guard(t * t == u or ((t - Q(1, 10**14)) ** 2 < u < t * t), ("ceiling", u))
    print("even and odd scalar moments 0..13, one face, disconnected log, upper roots OK")


if __name__ == "__main__":
    check_integrals()
    check_vacuum()
