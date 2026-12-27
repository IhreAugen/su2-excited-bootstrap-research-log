"""Test the same entropy certificate with each separate improvement disabled."""

import csv
from fractions import Fraction as F
from pathlib import Path
from verify import FIELD, THETA, LOG, VAC, SIGN, check_barrier, truncated_exponential as exp_lower
from thermal_audit import exp_above
from spin_check import log_upper


def cost_without_projection():
    # Scalar Peter-Weyl degeneracy at every edge, no constraints at vertices.
    z = 1 / exp_lower(F(2))
    z0 = sum((n + 1) ** 2 / exp_lower(t) for n, t in enumerate(FIELD))
    return log_upper(z0 + 49 * z**6 / (1 - F(64, 49) * z))


def minimum(y, r, s, t, f, entropy):
    coef = 1 - THETA * f / t
    q = VAC - f * THETA**2 / (2 * t)
    ratios = [r, s, y[3] / y[2], y[4] / y[3], F(1, 5)]
    linear = [
        F(n * (n + 2), 4) - h / t - coef * (c + (1 / ratios[n - 1] if n else 0)) / 2
        for n, (h, c) in enumerate(zip(FIELD, ratios))
    ]
    base = min(linear[:2])
    return base + sum((linear[n] - base) * y[n] ** 2 for n in range(2, 5)) + q - entropy / t


def main():
    naive = cost_without_projection()
    print("L T endpoint test lower bounds times 1e6 (floor)")
    print("L T full without_signs independent_links first_unverified_n_if_no_gain")
    with Path(__file__).with_name("barriers.csv").open() as file:
        for l0, t0, *values in list(csv.reader(file))[1:]:
            ell, t = int(l0), int(t0)
            y, _, hot = check_barrier(ell, t, values)
            r, s = map(F, values[:2])
            check = minimum(y, r, s, t, SIGN, LOG)
            unsigned = minimum(y, r, s, t, F(0), LOG)
            loose = minimum(y, r, s, t, SIGN, naive)
            if check != hot or min(unsigned, loose) >= hot:
                raise ArithmeticError("control")
            alpha = F(13, 9) if ell == 3 else F(22, 15)

            def valid(n):
                u = alpha * n * (n + 2) / 4 - 2 * (y[n - 1] + y[n + 1]) / y[n]
                return exp_above(u * t / 2, (n + 1) / y[n])

            print(
                ell,
                t,
                *(v * 10**6 // 1 for v in (check, unsigned, loose)),
                next((j for j in range(3, 11) if not valid(j)), None),
            )


if __name__ == "__main__":
    main()
