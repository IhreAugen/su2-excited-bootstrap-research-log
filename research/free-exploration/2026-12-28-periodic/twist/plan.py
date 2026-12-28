"""Search for paths using a magnetic cost at most three quarters of the ordinary one."""

import sys
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shear"))
from search import d, Shift, grid, store  # noqa: E402


def tighter(p, q, cost, H, x, gamma=0.75):
    C = np.expm1(cost / p)
    off = np.expm1(2 * H / p)
    z = np.exp(-p * x)
    delta = (1 - gamma) * cost / (2 * p)

    def cap(z):
        m = C + (1 + C) * np.expm1(np.log1p(z) / p)
        E = off + (1 + off) * np.expm1(np.log1p(z) / p)
        F = E * (2 + E)
        hi = F / (1 + np.sqrt(np.maximum(0, 1 - F)))
        lo = np.maximum(0, (m - E) / 2)
        up = np.minimum(m, (m + hi) / 2)
        terms = []
        for b in (lo, up):
            a = m - b
            for w, v in ((delta, 0), (0, delta), (a, 0), (0, b), (a, b)):
                terms.append(
                    np.array(
                        [
                            np.maximum(a - w, 0),
                            np.maximum(b - v, 0) / 2,
                            np.broadcast_to(w / 2, a.shape),
                            np.broadcast_to(v / 4, a.shape),
                        ]
                    )
                )
        return m, lo, up, np.array(terms)

    def moment(t, v):
        return v[:, 0] ** t + 2 * v[:, 1] ** t + 2 * v[:, 2] ** t + 4 * v[:, 3] ** t

    ok = np.ones(len(z), bool)
    for _ in range(8):
        m, lower, u, v = cap(z)
        ok &= (delta < lower) & (delta < m - u)
        z = np.minimum(z, np.max(moment(p, v), axis=0))
    m, lower, u, v = cap(z)
    ok &= (delta < lower) & (delta < m - u)
    ok &= p - 1 - m**p > (p * q - 1) * (1 + m**p) ** 2 * m ** (p * (q - 1)) + 1e-6
    end = q * np.log1p(moment(p, v)) - np.log1p(moment(p * q, v))
    return np.where(ok, np.max(end, axis=0) * (1 + 3e-9), d.BIG)


class Slim(Shift):
    def __init__(self, s, ratio=0.75):
        super().__init__(s)
        self.ratio = ratio

    def estimate(self, p, q, cost):
        if len(self.vol) != 1:
            return super().estimate(p, q, cost)
        value, x = d.shifted(p, q, cost)
        before = np.searchsorted(d.T, d.T / 2, side="right") - 1
        heat = self.heat[-1][np.maximum(before, 0)]
        used = np.where((before >= 0) & (heat < 0.2) & (value < 1) & (x > 1.0e-4) & (x < 100))[0]
        new = tighter(p, q, cost[used], heat[used], x[used], self.ratio)
        which = used[new < value[used] * (1 - 1.0e-5)]
        x[which] *= -1
        value[used] = np.where(new < value[used] * (1 - 1e-5), new, value[used])
        return value, x


# Only the first direction of the first cube has interchangeable transverse periods.
SPECS = [
    (0.01455, 0.17, 352),
    (0.0147, 0.14, 503),
    (0.01485, 0.108, 503),
    (0.015, 0.07, 1028),
    (0.01505, 0.05, 1028),
    (0.01508, 0.042, 1470),
    (0.0151, 0.035, 1470),
    (0.01511, 0.031, 2102),
    (0.01512, 0.026, 2102),
    (0.01513, 0.021, 3006),
    (0.01514, 0.015, 4299),
]


def plan(s, g, last):
    d.T = grid(47)
    y = Slim(s)
    for length in d.schedule(5, 7, 1.43, last)[1:]:
        y.cube(length)
    if y.sizes[-1] != (last, last, last):
        raise ArithmeticError("schedule")
    y.cube(2 * last)
    tail, _ = y.tail()
    if min(tail, min(v for v, _ in y.cover[:-1])) <= g:
        raise ArithmeticError("goal")
    item = d.extract(y, g)
    print(
        s,
        g,
        last,
        len(item["energy"]),
        len(item["heat"]),
        len(item["space"]),
        item["energy"][0][3],
        flush=True,
    )
    return item


if __name__ == "__main__":
    store(Path(sys.argv[1]), [plan(*row) for row in SPECS])
