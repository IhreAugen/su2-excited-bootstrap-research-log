"""Gain and the resulting lower obstruction to the 3 -> 4 trial comparison."""

from fractions import Fraction as F
from math import ceil, isqrt
from pairs import analysis
from tilt import require, validate


def upper(x):
    return F(isqrt((10**36 * x) // 1) + 1, 10**18)


def bound(time, n, groups, single, show=False):
    # All decimals are rational, with deliberate outward rounding.
    s, t, u = map(F, (".112", ".176", ".281"))
    alpha, eps = F(".99"), F(".046")
    score = F(".722")
    radius = F("1.59")

    v = t * (t + 2 * s)
    require(alpha**2 * v > eps**2 * u, "monotonicity in V")
    gain = (alpha**2 * v - 2 * alpha * eps * upper(u * v) - eps**2 * u) / 18
    variance = n * 3 * u * u
    amplitude = n * radius**2
    mean = n * (6 * u + 42 * u * u) + single * score**2 * u**2
    sup = F()
    for (inside, _, direct, change), count in groups.items():
        g = direct * radius if inside else direct * radius**2 + change * score * upper(u) * radius
        sup += count * g * g
    require(0 < time * amplitude < 1, "positivity")
    kinetic = time**2 / 16 * (mean + time * upper(variance * mean * sup) / (1 - time * amplitude))
    net = time * n * gain - kinetic
    if show:
        for k, x in (
            ("V floor", v),
            ("per pair first variation", gain),
            ("variance", variance),
            ("maximum absolute value", amplitude),
            ("gradient mean", mean),
            ("gradient maximum", sup),
            ("density floor", 1 - time * amplitude),
            ("linear gain", time * n * gain),
            ("kinetic cost", kinetic),
            ("total improvement", net),
            ("per face", net / 192),
        ):
            print(k, "x 1e12 in", 10**12 * x // 1, ceil(10**12 * x))
    return net


def compare(net, report):
    # The pressure of the *original* trial cancels from this comparison.
    delta = F(211479647, 10**12)
    diff = 648 * net / 192 - delta / (1 - delta)
    total = F(8204727185505, 10**14) + net / 192
    if report:
        print("P4 and P3 lower x 1e14", 10**14 * total // 1)
        print("log Z3 projected - 648 p_trial lower x 1e12", 10**12 * diff // 1)
        print("required upper x 1e12", 1022450000)
        print(
            "required net improvement x 1e12",
            ceil(10**12 * F(192, 648) * (F(".00102245") + delta / (1 - delta))),
        )
    return total, diff


if __name__ == "__main__":
    validate()
    data = analysis()
    for i in (1, 2, 3):
        w = bound(F(i, 1000), *data)
        print("control", i, "/1000, gain floor x 1e12", 10**12 * w // 1)
    try:
        bound(F(4, 1000), *data)
    except ValueError as err:
        require(str(err) == "positivity", "exception")
        print("control 4 /1000, density estimate insufficient")
    else:
        raise ValueError("positivity check")
    compare(bound(F(2, 1000), *data, show=True), True)
