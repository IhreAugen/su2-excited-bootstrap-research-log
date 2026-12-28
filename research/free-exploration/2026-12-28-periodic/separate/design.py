"""Floating-point search for sparse spatial, energy and heat witnesses. No proof decisions."""

import argparse
import json
from math import expm1, log
from pathlib import Path

import numpy as np

T = np.round(1.028 ** np.arange(310), 6)
BIG = 1e10
LN2 = log(2)


def h(x):
    return np.log1p(np.exp(-x))


def two(y, x):
    return y * h(x) - h(y * x)


def digits(x):
    return str(float(f"{x:.13g}"))


def inverse(a):
    return -np.log(np.maximum(1e-180, np.expm1(np.minimum(a, LN2))))


def rate(a):
    return np.minimum(140, inverse(a) * (1 - 1e-9)) / T


def shifted(p, q, cost):
    low = np.zeros(len(T))
    high = np.clip(3 - np.log(np.maximum(cost / p, 1e-180)), 1, 140)
    for _ in range(35):
        mid = (low + high) / 2
        good = two(p, mid) > cost
        low = np.where(good, mid, low)
        high = np.where(good, high, mid)
    x = low * (1 - 1e-9)
    return np.where(x > 1e-5, two(q, p * x), BIG), x


def increment(K, parent):
    """Find a strict secant witness for a candidate energy increment d."""

    def test(d):
        speeds = rate(parent + T * d)
        prev = np.roll(np.maximum.accumulate(speeds), 1)
        prev[0] = 0.0
        needed = np.where(prev > 0, (K + h(T * prev)) / T, BIG)
        i = needed.argmin()
        if not i or needed[i] >= d:
            return None
        j = speeds[:i].argmax()
        return i, j, speeds[j] * T[j]

    limit = np.maximum.accumulate(rate(parent))
    high = max(1e-52, 1.01 * min((K + h(T * limit)) / T))
    while test(high) is None:
        high *= 1.145
        if high >= 1:
            raise ArithmeticError("secant")
    low = 0.0
    for _ in range(27):
        mid = (high + low) * 0.5
        if test(mid) is not None:
            high = mid
        else:
            low = mid
    d = float(digits(max(1e-52, high) * (1 + 2e-7)))
    pair = test(d)
    if pair is None:
        raise ArithmeticError("no rounding margin")
    return d, pair


class Trial:
    def __init__(self, s):
        self.s = s
        self.sizes = [(3, 3, 3)]
        self.vol = [27]
        self.heat = [h(-T * log(expm1(s)) * (1 - 1e-10))]
        self.rate = [None]
        self.cumulative = [0.0]
        # For predecessor -1 and all actual predecessors through k.
        self.cost = [T * s, 0 * T]
        self.at = [np.zeros(len(T), dtype=int)] * 2
        self.energy = []
        self.space = []
        self.cover = []

    def estimate(self, p, q, cost):
        return shifted(p, q, cost)

    def step(self, to, staggered=False):
        k = len(self.vol) - 1
        x, y, z = self.sizes[k]
        q = to / x
        v = to * y * z
        candidates = [(-1, 2)] + [
            (j, a)
            for j, (a, b, c) in enumerate(self.sizes)
            if a < x and (c <= x or (staggered and b <= y and c <= z)) and x <= 4 * a
        ]
        K = np.full(len(T), BIG)
        choice = np.full((len(T), 3), 0.0)
        for j, a in candidates:
            value, xi = self.estimate(x / a, q, self.cost[j + 1])
            mask = value < K
            choice[mask, 0] = j
            choice[mask, 1] = self.at[j + 1][mask]
            choice[mask, 2] = xi[mask]
            K = np.minimum(K, value)
        parent = q * self.heat[k]
        d, pair = increment(K, parent)
        raw = parent + T * d
        speeds = rate(raw)
        grown = h(T * np.maximum.accumulate(speeds))
        self.rate.append(speeds)
        self.heat.append(np.minimum(raw, np.where(np.maximum.accumulate(speeds) > 0, grown, BIG)))
        self.energy.append((d, pair))
        self.space.append(choice)
        self.cumulative = [q * c + d for c in self.cumulative]
        for index in range(k + 2):
            j = index - 1
            at_new = T * self.cumulative[max(0, j)] + v * (
                T * self.s / 27 if j < 0 else self.heat[j] / self.vol[j]
            )
            forward = q * self.cost[index] + K
            self.at[index] = np.where(at_new < forward, k + 1, self.at[index])
            self.cost[index] = np.minimum(forward, at_new)
        self.cumulative.append(0.0)
        self.cost.append(T * 0)
        self.at.append(np.full(len(T), k + 1, dtype=int))
        self.vol.append(v)
        self.sizes.append(tuple(sorted((y, z, to))))
        return self

    def cube(self, to):
        for _ in range(3):
            self.step(to)
        j = len(self.vol) - 4
        n = (to - 1) ** 3
        val = n * (self.heat[j] / self.vol[j] + T * self.cumulative[j] / self.vol[-1])
        a = inverse(val) / T
        self.cover.append((a.max(), a.argmax()))
        return self

    def tail(self):
        bound = 16 * self.heat[-4] + 2 * T * self.cumulative[-4]
        a = np.where(bound < 1 / 512, -np.log(np.maximum(72 * bound, 1e-200)) / T, -1)
        return a.max(), a.argmax()


def choices(s, sides, verbose=False, first=None):
    import copy

    curve = Trial(s)
    best = 0.0
    selected = None
    for a, b in zip(sides, sides[1:]):
        if a >= 4:
            test = copy.deepcopy(curve)
            try:
                test.cube(2 * a)
                tail, ix = test.tail()
                g = min([tail] + [v for v, _ in curve.cover])
                if verbose:
                    print("tail", a, round(tail, 7), round(g, 7), T[ix], flush=True)
                if g > best:
                    best = g
                    selected = test
                if first is not None and g >= first:
                    break
            except ArithmeticError:
                pass
        try:
            curve.cube(b)
        except ArithmeticError:
            if verbose:
                print("fail", b, flush=True)
            break
        if verbose:
            print(
                "block",
                a,
                b,
                *[round(v[0], 11) for v in curve.energy[-3:]],
                round(curve.cover[-1][0], 7),
            )
        if selected is not None and min(v for v, _ in curve.cover) <= best:
            break
    return best, selected


def schedule(a, b, c, maximum=3000):
    lengths = [3, 4, a, b]
    while lengths[-1] < maximum:
        lengths.append(max(round(c * lengths[-1]), lengths[-1] + 1))
    return lengths


def extract(trial, g):
    """Keep only nodes required by the energy comparisons, intervals and tail."""
    spaces = {}
    heat = {}

    def t(i):
        return digits(T[i])

    def add_heat(k, i):
        if k == 0 or (k, i) in heat:
            return
        speeds = trial.rate[k]
        u = speeds[: i + 1].argmax()
        if speeds[u] <= 0 or u == i:
            u = i
            xi = "0"
        else:
            xi = digits(T[u] * speeds[u])
        add_heat(k - 1, u)
        heat[k, i] = [k, t(i), t(u), xi]

    def add_space(a, i):
        if (a, i) in spaces:
            return
        k = a - 1
        j, b, x = trial.space[k][i]
        j, b = int(j), int(b)
        if j >= 0 and j < b:
            add_heat(j, i)
        for step in range(b + 1, a):
            add_space(step, i)
        row = [a, t(i), j, b, digits(abs(x))]
        if x < 0:
            m = int(np.searchsorted(T, T[i] / 2, side="right")) - 1
            if m < 0:
                raise ArithmeticError("no half-period")
            add_heat(k, m)
            row.append(t(m))
        spaces[a, i] = row

    energies = []
    for k, (d, (i, j, z)) in enumerate(trial.energy):
        add_heat(k, j)
        add_space(k + 1, i)
        energies.append([t(j), t(i), digits(z), digits(d)])
    ends = []
    for k, (_, j) in enumerate(trial.cover[:-1]):
        add_heat(3 * k, j)
        ends.append(t(j))
    _, i = trial.tail()
    add_heat(len(trial.sizes) - 4, i)
    return dict(
        budget=digits(trial.s),
        gap=digits(g),
        start=digits(-log(expm1(trial.s)) * (1 - 1e-10)),
        sides=[x for x, _, _ in trial.sizes[::3]],
        energy=energies,
        heat=[heat[k] for k in sorted(heat)],
        space=[spaces[k] for k in sorted(spaces)],
        cover=ends,
        tail=t(i),
    )


def make(spec, path):
    data = []
    for s, g in spec:
        score, curve = choices(s, schedule(6, 9, 1.43), first=g)
        if score < g:
            raise ArithmeticError((s, g, score))
        item = extract(curve, g)
        print(s, g, score, item["sides"][-2], len(item["heat"]), len(item["space"]), flush=True)
        data.append(item)
    with path.open("x") as f:
        f.write("[\n" + ",\n".join(json.dumps(item, separators=(",", ":")) for item in data) + "\n]")
        f.write("\n")


TARGETS = [
    (0.001, 3.3),
    (0.002, 2.5),
    (0.003, 2.0),
    (0.004, 1.6),
    (0.0045, 1.45),
    (0.005, 1.3),
    (0.0055, 1.14),
    (0.006, 1.0),
    (0.0065, 0.85),
    (0.007, 0.71),
    (0.00725, 0.64),
    (0.0075, 0.56),
    (0.00775, 0.48),
    (0.0079, 0.43),
    (0.008, 0.4),
    (0.0081, 0.36),
    (0.0082, 0.33),
    (0.0084, 0.25),
    (0.0085, 0.2),
    (0.0086, 0.16),
    (0.00871, 0.09),
    (0.00875, 0.06),
    (0.00878, 0.03),
    (0.00879, 0.015),
]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    make(TARGETS, parser.parse_args().output)
