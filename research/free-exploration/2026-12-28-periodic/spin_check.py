"""Second check of the headline inequalities: logs by atanh, energies by barriers.

The two small rational columns below are candidate witnesses, not outcomes.
Obtained by rounding up 1+n/1000 times the energy.py envelopes at mu=0,1.
They are verified here directly, without a pivot recursion or data from energy.txt.
"""

import csv
from fractions import Fraction as Q
from pathlib import Path

ANCHORS = [
    [
        684535686963558,
        272536893787254,
        64321667008511,
        10216885376691,
        1173782201377,
        102333562528,
        7010619288,
        387615637,
        17667024,
    ],
    [
        451856376009659,
        121345411400241,
        20961080386260,
        2555993003429,
        233036162043,
        16532239656,
        940081856,
        43847478,
    ],
]


def guard(cond, msg):
    if not cond:
        raise ValueError(msg)


def log_upper(x):
    """Upper bound log(x) for a rational x>=1."""

    def series(a):
        s = (a - 1) / (a + 1)
        guard(0 <= s <= Q(1, 3), "reduced log")
        return 2 * (sum(s**k / k for k in range(1, 41, 2)) + s**41 / (41 * (1 - s * s)))

    guard(x >= 1, "argument")
    h = 0
    while x >= 2:
        x /= 2
        h += 1
    return h * series(Q(2)) + series(x)


def verify_thermal():
    found = 0
    with Path(__file__).with_name("thermal.csv").open() as f:
        for row in csv.DictReader(f):
            t = int(row["T"])
            a = Q(row["alpha"])
            z = {n: Q(int(row["y%d_times_1e23" % n]), 10**23) for n in range(1, 11)}
            z[11] = z[10] * Q(10, 143)
            guard(sum(z[n] ** 2 for n in (1, 2, 3)) >= 1, "starting mass")
            for j in range(2, 11):
                cost = a * j * (j + 2) / 4 - 2 * log_upper((j + 1) / z[j]) / t
                guard(cost * z[j] >= 2 * (z[j - 1] + z[j + 1]), (t, a, j))
                guard(j < 4 or cost >= 4, "maximum principle")
                guard(j < 10 or cost >= 25, "tail start")
            found += 1
            if (t, a) == (6, Q(22, 15)):
                bound = 648 * (
                    z[8] ** 2 + z[9] ** 2 + z[10] ** 2 + z[11] ** 2 * Q(196, 195) + 12 * z[7] * z[8]
                )
                guard(bound <= Q(43969362, 10**12), "heat budget")
                guard((1 - bound) ** 16 * Q(49, 50) > Q(47, 48), "purity")
    guard(found == 16, "incomplete")
    print("Verified 16 thermal barriers with logarithmic series.")


def verify_window(mu, data):
    start = 2 + mu
    z = dict(enumerate((Q(i, 10**15) for i in data), start))
    guard(max(z) == 10 and min(z.values()) > 0, "finite column")
    z[11] = z[10] / 20

    def h(n):
        return Q(11, 30) * n * (n + 2) - mu

    d = h(start) * z[start] - 2 * z[start + 1]
    guard(d > 0 and d * d + 4 * z[start] ** 2 > 4, "first two levels")
    for k in range(start + 1, 11):
        guard(h(k) >= 4 and h(k) * z[k] >= 2 * (z[k - 1] + z[k + 1]), ("comparison", mu, k))
    guard(h(11) >= 2 * (20 + Q(1, 20)), "geometric tail")
    p = 648 * (z[8] ** 2 + z[9] ** 2 + z[10] ** 2 * Q(400, 399))
    guard(p < 1, "rank")
    error = 1296 * z[7] * z[8] / (1 - p)
    guard(error < Q(1 + 4 * mu, 10**6), ("spectral error", mu))
    if not mu:
        c = 4 * (sum(z[n] * z[n - 1] for n in range(8, 11)) + z[10] ** 2 * Q(20, 399))
        guard(c < Q(3, 10**9), "per-link reset")
    print("mu", mu, "L=6 K=8 energy error at most", error)


if __name__ == "__main__":
    verify_thermal()
    for mu, col in enumerate(ANCHORS):
        verify_window(mu, col)
        bad = col.copy()
        bad[-2] = bad[-2] * 9 // 10
        try:
            verify_window(mu, bad)
        except ValueError:
            continue
        raise ValueError("decreased witness accepted")
    print("Backward pivots not used. Two decreased energy witnesses rejected.")
