"""Formal product vacuum first. No bilinear drift recursion in this file."""

import itertools as it
from fractions import Fraction as Q
from math import isqrt
from characters import loop, plus, times, decompose, full_haar, norm2
from lattice import guard, dimension_factor


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def proper(beta):
    for v in it.product(*(range(n + 1) for n in beta)):
        if any(v) and v != beta:
            yield v


def wave_columns(key, direct=False):
    words, cap, length = key
    zero = (0,) * len(cap)
    vacuum = {zero: {(): Q(1)}}
    energy = {}
    logs = {}
    faces = [{(loop(w),): Q(1, 2)} for w in words]
    all_indices = sorted(it.product(*(range(n + 1) for n in cap)), key=sum)
    for idx in all_indices[1:]:
        parts = [(a, sub(idx, a)) for a in proper(idx)]
        rhs = {}
        for i, n in enumerate(idx):
            if n:
                prev = list(idx)
                prev[i] -= 1
                times(rhs, faces[i], vacuum[tuple(prev)])
        energy[idx] = -sum((c * full_haar(m) for m, c in rhs.items()), Q())
        log_correction = {}
        for a, b in parts:
            if energy[a]:
                plus(rhs, vacuum[b], energy[a])
            # coefficient in log(Phi) minus the coefficient in Phi
            times(log_correction, logs[a], vacuum[b], -Q(sum(a), sum(idx)))
        projected = decompose(rhs, len(length))
        phi = {}
        for s, v in projected.items():
            if any(s):
                h4 = sum(m * ell * (ell + 2) for m, ell in zip(length, s, strict=True))
                plus(phi, v, Q(4, h4))
            else:
                guard(v == {(): -energy[idx]}, (idx, "vacuum scalar", s, v, energy[idx]))
        if direct:
            guard(not sum(c * full_haar(m) for m, c in phi.items()), (idx, "mean"))
        vacuum[idx] = phi
        logp = log_correction.copy()
        plus(logp, phi)
        logs[idx] = logp
    result = []
    for s, f in decompose(logs[cap], len(length)).items():
        if not any(s):
            continue
        x = norm2(f, s)
        if direct:
            guard(x == norm2(f, s, True), (cap, s, "full scalar product"))
        if x:
            result.append((s, x))
    return sorted(result), energy[cap]


def rounded_up(r, places=14):
    p = isqrt(r.numerator)
    q = isqrt(r.denominator)
    if p * p == r.numerator and q * q == r.denominator:
        return Q(p, q)
    scale = 10**places
    # least integer z with z^2 * denominator >= scale^2 * numerator
    z = isqrt((scale**2 * r.numerator - 1) // r.denominator) + 1
    guard((z - 1) ** 2 * r.denominator < scale**2 * r.numerator <= z * z * r.denominator, "round")
    return Q(z, scale)


def cost(edges, blocks):
    total = Q()
    for sigma, square in blocks:
        factor = dimension_factor(edges, sigma)
        # (2/3)*tilde E
        weight = sum(
            len(segment) * (Q(1, 2) if ell == 1 else Q(ell * (ell + 2), 9))
            for segment, ell in zip(edges, sigma, strict=True)
        )
        total += weight * rounded_up(factor * square)
    return total
