"""Floating-point diagnostic without a half-shift. No proof depends on this search."""

import sys
from pathlib import Path
from math import log, expm1

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "separate"))
from design import BIG, T, h, rate, increment, schedule  # noqa: E402
from triples import sharp  # noqa: E402


class Whole:
    def __init__(self, s, x=None, extent=3, maxd=4):
        self.s = s
        self.i = 0
        self.L = [(3, 3, 3)]
        self.V = [27]
        if x is None:
            x = -log(expm1(s))
        self.rate = [0 * T + x]
        self.H = [h(x * T)]
        self.D = [{0: 0}]
        self.K = [{-1: s * T, 0: 0 * T}]
        self.extent, self.maxd = extent, maxd
        self.last = None

    def step(self, b, diag=False):
        i = self.i
        x, y, z = self.L[i]
        q = b / x
        a = i + 1
        vol = b * y * z
        U = np.full(len(T), BIG)
        cand = {}
        for j in self.K[i]:
            r = self.L[j][0] if j >= 0 else 2
            if r >= x or x > self.maxd * r:
                continue
            cand[j] = sharp(x / r, q, self.K[i][j])
            U = np.minimum(U, cand[j])
        K = {a: 0 * T}
        D = {a: 0}
        raw = np.full(len(T), BIG)
        adv = []
        for j in range(i, -1, -1):
            # here small range
            if self.L[j][0] * self.maxd < b:
                break
            R = vol / self.V[j]
            K[j] = self.K[i][j] * q + U
            breaks = [
                D[mid] + vol / self.V[mid] * self.D[mid][j]
                for mid in range(j + 1, a)
                if j in self.D[mid]
            ]
            known = min(breaks, default=BIG)
            d = BIG
            if a - j <= self.extent:
                try:
                    d, which = increment(K[j], R * self.H[j])
                except ArithmeticError:
                    pass
            if d < known and a - j > 1:
                adv.append((j, round(d / known, 5)))
            D[j] = min(d, known)
            base = R * self.H[j] + T * D[j]
            K[j] = np.minimum(K[j], base)
            raw = np.minimum(raw, base)
        if -1 in self.K[i] and b <= 2 * self.maxd:
            K[-1] = q * self.K[i][-1] + U
            if 0 in D:
                K[-1] = np.minimum(K[-1], T * (self.s * vol / 27 + D[0]))
        speed = np.maximum.accumulate(rate(raw))
        fixed = np.minimum(raw, np.where(speed > 0, h(T * speed), BIG))
        self.H.append(fixed)
        self.D.append(D)
        self.K.append(K)
        self.L.append((y, z, b))
        self.V.append(vol)
        self.i = a
        self.rate.append(speed)
        if diag:
            print("d", a, round(speed[-1], 8), adv, flush=True)

    def cube(self, b, d=False):
        for _ in range(3):
            self.step(b, d)


def trial(s, ratio=1.43, x=None, extent=3, diag=False, seq=None):
    y = Whole(s, x, extent)
    for b in (seq or schedule(6, 9, ratio, 3200))[1:]:
        y.cube(b, diag)
        if y.rate[-1][-1] <= 1e-7 or y.rate[-1][-1] * b > 50:
            break
    print(s, ratio, extent, b, round(y.rate[-1][-1], 8), flush=True)
    return y


if __name__ == "__main__":
    for e in (1, 3, 6, 9):
        for s in (0.00879, 0.0088, 0.00882, 0.0089, 0.009, 0.0095, 0.01):
            trial(s, extent=e, diag=s == 0.009 and e == 6)
