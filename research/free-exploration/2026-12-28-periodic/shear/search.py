"""Search for spatial witnesses with a half-period time shift. Not a verifier."""

import argparse
import copy
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "separate"))
import design as d  # noqa: E402


def grid(n):
    # Half of each sample after the first octave is exactly an earlier sample.
    return np.array([round(2 ** (i / n), 7) * 2**j for j in range(14) for i in range(n)])


def improve(p, q, cost, H, x):
    """Bound the residual mass and optimize the two extremes of the half-shift."""
    extra = np.expm1(cost / p)
    off = np.expm1(2 * H / p)
    z = np.exp(-p * x)

    def cap(z):
        growth = np.expm1(np.log1p(z) / p)
        M = extra + growth * (1 + extra)
        e = off + growth * (1 + off)
        slack = e * (2 + e)
        b = slack / (1 + np.sqrt(np.maximum(1 - slack, 0)))
        lo, hi = np.maximum(0, (M - e) / 2), np.minimum(M, (M + b) / 2)
        return M, lo, hi

    for _ in range(8):
        m, a, b = cap(z)

        def moment(y):
            return np.maximum(m - y, 0) ** p + 2 * (y / 2) ** p

        z = np.minimum(z, np.maximum(moment(a), moment(b)))
    m, a, b = cap(z)
    safe = p - 1 - m**p > (p * q - 1) * (1 + m**p) ** 2 * m ** (p * (q - 1)) + 1e-6

    def end(y):
        u = np.maximum(0, m - y)
        return q * np.log1p(u**p + 2 * (y / 2) ** p) - np.log1p(u ** (p * q) + 2 * (y / 2) ** (p * q))

    return np.where(safe, np.maximum(end(a), end(b)) * (1 + 3e-9), d.BIG)


class Shift(d.Trial):
    def estimate(self, p, q, cost):
        value, x = d.shifted(p, q, cost)
        if p > 2:
            return value, x
        before = np.searchsorted(d.T, d.T / 2, side="right") - 1
        heat = self.heat[-1][np.maximum(0, before)]
        used = np.where((before >= 0) & (heat < 0.2) & (value < 1) & (x > 1e-4) & (x < 100))[0]
        new = improve(p, q, cost[used], heat[used], x[used])
        which = used[new < value[used] * (1 - 1e-5)]
        # A negative label instructs the writer to record the earlier temperature.
        x[which] *= -1
        value[used] = np.where(new < value[used] * (1 - 1e-5), new, value[used])
        return value, x


def route(s, lengths, goal=None, freq=25, start=None):
    d.T = grid(freq)
    y = Shift(s)
    if start is not None:
        y.heat[0] = d.h(d.T * start)
    best = 0.0
    chosen = None
    for a, b in zip(lengths, lengths[1:]):
        if a >= 4:
            try:
                test = copy.deepcopy(y)
                test.cube(2 * a)
                tail, i = test.tail()
                g = min(*(v for v, _ in y.cover), tail)
                if g > best and g * d.T[i] >= 20:
                    best, chosen = g, test
                    if goal is not None and best > goal:
                        break
            except ArithmeticError:
                pass
        try:
            y.cube(b)
        except ArithmeticError:
            break
        if chosen is not None and min(v for v, _ in y.cover) <= best:
            break
    if chosen is None:
        return 0, None
    gap = goal if goal is not None and goal < best else best * 0.99
    item = d.extract(chosen, gap)
    if start is not None:
        item["start"] = d.digits(start * (1 - 1e-10))
    return best, item


def plan(s, goal=None, n=25, ratio=1.43, mid=6, next_mid=9):
    lengths = d.schedule(mid, next_mid, ratio, 4800)
    score, a = route(s, lengths, goal, n)
    if not a:
        print(s, ratio, n, "failed", flush=True)
        return
    print(
        s,
        ratio,
        n,
        round(score, 8),
        a["gap"],
        a["sides"][-2],
        a["tail"],
        sum(len(row) == 6 for row in a["space"]),
        min(float(row[1]) for row in a["space"] if row[2] == -1),
        flush=True,
    )
    return a


def store(file, rows):
    with file.open("x") as f:
        print("[", file=f)
        print(",\n".join(json.dumps(item, separators=(",", ":")) for item in rows), file=f)
        print("]", file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("budget", type=float, nargs="+")
    p.add_argument("--freq", type=int, default=25)
    p.add_argument("--ratio", type=float, default=1.43)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    items = [plan(v, n=a.freq, ratio=a.ratio) for v in a.budget]
    if a.out:
        store(a.out, [v for v in items if v])
