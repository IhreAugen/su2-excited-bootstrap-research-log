"""Reconstruct the two stored L=6 witnesses without importing their generator.

The analytic assumptions of the scalar bounds are proved in audit_tail_dual.md.
This program checks exact finite arithmetic, not those analytic assumptions.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import ceil, factorial, isqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent.parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decimal(value):
    with localcontext() as context:
        context.prec = 35
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def verify(record):
    L, N, cutoff = record['L'], record['N'], record['Lambda']
    r = F(record['r'])
    require(L >= 6 and N >= 2 and cutoff == 4, 'geometric or trial support assumption')
    edges = 3 * L**3
    alpha = r / 3
    moment2 = F(edges, 4)
    moment4 = F(edges, 8) + 6 * F(edges * (edges - 1), 2) / 16
    normalization = 1 + 2 * alpha**2 * moment2 + alpha**4 * moment4 / 4
    kinetic = 3 * alpha**2 * moment2 + alpha**4 * moment4
    magnetic = 2 * alpha * moment2 + alpha**3 * moment4
    energy = (kinetic - r * magnetic) / normalization

    size = edges * alpha
    sqrt_upper = isqrt(3 * edges**2 - edges) + 1
    require(sqrt_upper**2 >= 16 * moment4, 'fourth moment square-root enclosure')
    zeta = min(F(1), 3**ceil(size) * size * alpha**2 * sqrt_upper / 12)
    nu = 4 * edges * alpha**2
    tau = 3 - 32 * r
    require(tau >= 0, 'reference gap')
    dual_u = tau if 1 - 2 * zeta >= 0 else F(0)
    dual_y = dual_u * (1 - zeta) - nu - r**4
    sum_bound = 2 * dual_y - dual_u
    ell = -nu

    index = N + 1
    vacuum_tail = F(2) * (16 * r)**index / (factorial(index) * factorial(index + 2))
    low_tail = F(1)
    for level in range(1, index + 1):
        casimir = F(level * (level + 2), 4)
        if casimir > cutoff:
            low_tail = min(F(1), low_tail * 4 * r / (casimir - cutoff))
    vacuum_denominator = 1 - edges * vacuum_tail**2
    low_denominator = 1 - edges * low_tail**2
    require(min(vacuum_denominator, low_denominator) > 0, 'two independent denominators')
    eps0 = 2 * r * edges * vacuum_tail / vacuum_denominator
    eps1 = (2 * cutoff * edges * low_tail**2 + 2 * r * edges * low_tail) / low_denominator
    d0 = energy - ell + eps0
    low_branch = sum_bound - 2 * energy - eps0 - eps1
    high_branch = cutoff - 2 * d0
    gap_bound = min(low_branch, high_branch)
    reconstructed = dict(s_A=sum_bound, ell_A=ell, U=energy, epsilon0=eps0,
                         epsilon1=eps1, d0=d0, B_L=gap_bound, u=dual_u,
                         y=dual_y, trial_norm_squared=normalization,
                         zeta=zeta, low=low_branch, high=high_branch)
    for key, value in reconstructed.items():
        require(value == F(record[key]), 'stored witness differs in ' + key)
    # Directly check the three scalar constraints and objective optimality.
    slacks = [dual_u, tau - dual_u,
              dual_u * (1 - zeta) - nu - r**4 - dual_y]
    require(min(slacks) >= 0 and sum_bound == max(-2 * nu - 2 * r**4,
                tau * (1 - 2 * zeta) - 2 * nu - 2 * r**4), 'restricted dual optimality')
    require(max(eps0, eps1) <= r**4 and d0 >= 0, 'error budget')
    return dict(L=L, r=str(r), N=N, Lambda=cutoff,
                fields={key: decimal(value) for key, value in reconstructed.items()},
                denominators={'vacuum':str(vacuum_denominator), 'low':str(low_denominator)},
                scalar_inequality_slacks=list(map(str, slacks)),
                status='all exact identities and scalar inequalities passed')


if __name__ == '__main__':
    records = json.loads((ROOT / 'stage15/core/finite_example.json').read_text())
    print(json.dumps([verify(record) for record in records], indent=2))
