"""Alternative calculation. Scalar chord minima, interval polynomials, Ihara determinant and Arb."""

import csv
import json
from pathlib import Path
import sys
from functools import cache

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "sixth"))
from columns import (  # noqa: E402
    short_data,
    large_box,
    recover,
    polynomials,
    Q,
    x,
    form,
    arb,
    verify,
    sign,
    coefficients,
    exact,
    route,
)
from audit_half import counts  # noqa: E402

SHIFT = Q(2241, 500)
BASE = Q(223, 50)


@cache
def ladder():
    start = Q(1, 2)
    init = coefficients(start)
    # First three compare against the shifted energy, the fourth is unshifted.
    raw = [(start, init[:3])]
    t = []
    with (HERE / "targets.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            r, a, b, c, d = map(exact, line)
            verify(1 - BASE * r * r / 3 >= d + Q(61, 250), "zero chord")
            raw.append((r, [s + (SHIFT - BASE) * r * r for s in [a, b, c]]))
            t.append((r, d))
    return raw, t


def rates(R):
    raw, slopes = ladder()
    verify(raw[1][0] <= R <= raw[-1][0], "range")

    def infimum(samples, g):
        y = samples[0][1]
        for (left, a), (r, b) in zip(samples, samples[1:]):
            if R <= left:
                break
            c = g * (r - left) ** 2
            end = min(Q(1), (R - left) / (r - left))
            v = max(Q(0), min(end, (a + c - b) / (2 * c)))
            y = min(y, a + (b - a) * v - c * v * (1 - v))
        return y

    beta = [infimum([(r, row[i]) for r, row in raw], SHIFT) for i in range(3)]
    m = infimum(slopes, BASE / 3)
    verify(0 < beta[0] <= beta[1] <= beta[2] and m > 0, "rates")
    return beta, m


@cache
def heat_series():
    series, _, D, _ = counts()
    mult = [0] * 3
    with (HERE / "census.txt").open() as f:
        for line in f:
            s, q, n, _, m = map(int, line.split())
            verify(q <= 36 and n <= 12 and m > 0, "label")
            mult[int(q > 6) + int(q > 12)] += m
    hidden = sum(series[1:13]) - sum(mult)
    verify(hidden >= 0, "hidden")
    return series, D, mult, hidden


def tail37(R, T):
    coeff, D, m, h = heat_series()
    beta, t = rates(R)
    flow = T * (1 - R * Q(10, 9))
    shift = T * R * (Q(29229, 5000) - R * SHIFT)
    verify(
        flow > 0 and flow * 37 > 4 * shift and 2 * SHIFT * R < Q(37, 4) * Q(10, 9) + Q(29229, 5000),
        "high",
    )

    def dec(z):
        return (-arb(z)).exp()

    ratio = dec(3 * flow / 4)
    verify(10 * ratio <= 1, "radius")
    rest = arb(D) * 10**24
    for c in reversed(coeff[13:]):
        rest = c + ratio * rest
    total = h * dec(37 * flow / 4 - shift) + rest * dec(39 * flow / 4 - shift)
    return total + sum(n * dec(T * v) for n, v in zip(m, beta, strict=True))


def main():
    A, B, J = short_data(), large_box(), recover(6)
    _, N, H, W = A
    v = [x**j for j in range(6)]
    energy = x * form(W, v) - form(H, v) - SHIFT * x * x * form(N, v)
    print("Rayleigh cells", sign(energy, Q(67, 100), "short", 2))
    print("R physical_gap slope T ceil_1e12")
    for (r, _), T in zip(ladder()[1], [17, 20, 25, 33, 42, 55, 85, 180], strict=True):
        values, t = rates(r)
        print(r, values[0], t, T, (tail37(r, Q(T)) * 10**12).ceil().unique_fmpz(), flush=True)
    book = json.loads((HERE.parent / "separate" / "paths.json").read_text())

    @cache
    def period(s):
        (path,) = [p for p in book if exact(p["budget"]) == s]
        return exact(path["gap"]), route(path)

    print("R T cells delta_ceil_1e12 periods gap")
    with (HERE / "six.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            r, T, y, e, s, g = map(exact, line)
            verify(min(T, y, e) > 0, "positive")
            n = polynomials(A, B, J, r, y, e, rates(r)[1])
            d = arb(T * e) + 3 * tail37(r, T) / 2
            if s > 0:
                b, tests = period(s)
                verify(0 < g * T <= b and d < s, "budget")
            else:
                tests = 0
                verify(s == g == 0 and d > max(exact(p["budget"]) for p in book), "control")
            print(r, T, *n, (d * 10**12).ceil().unique_fmpz(), tests, g, flush=True)


if __name__ == "__main__":
    main()
