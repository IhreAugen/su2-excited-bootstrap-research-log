"""Search only. The inequalities on the frozen route use no floating point."""

from pathlib import Path
import sys
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "shear"))
from search import d, grid, Shift  # noqa: E402


def balanced(p, q, C, H, x, gamma):
    z = np.exp(-p * x)

    def cap(z):
        h = np.log1p(z)
        m = np.expm1((C + h) / p)
        e = np.expm1((2 * H + h) / p)
        e = e * (2 + e)
        e = np.minimum(m, e / (1 + np.sqrt(np.maximum(0, 1 - e))))
        delta = np.exp((h + gamma * C) / p) * np.expm1(C * (1 - gamma) / p) / 2
        v = []
        for a in (delta, np.maximum(e, delta), np.maximum(m - e, delta), m):
            for y in (np.maximum(0, a + e - m), np.minimum(a, e)):
                v.append([(m - a + e - y) / 2, (m - a - e + y) / 4, (a + y) / 2, (a - y) / 4])
        return m, np.maximum(np.array(v), 0)

    def moment(n, v):
        # Columns 2 and 3 contain the sum of the two equal magnetic characters.
        return v[:, 0] ** n + 2 * v[:, 1] ** n + 2 ** (1 - n) * (v[:, 2] ** n + 2 * v[:, 3] ** n)

    for _ in range(8):
        m, v = cap(z)
        z = np.minimum(z, np.max(moment(p, v), axis=0))
    m, v = cap(z)
    good = p - 1 - m**p > (p * q - 1) * (1 + m**p) ** 2 * m ** (p * (q - 1)) + 1e-6
    end = q * np.log1p(moment(p, v)) - np.log1p(moment(p * q, v))
    return np.where(good, np.max(end, axis=0) * (1 + 1e-8), d.BIG)


class Joint(Shift):
    def __init__(self, s, ratio):
        super().__init__(s)
        self.ratio = ratio

    def estimate(self, p, q, cost):
        if len(self.vol) != 1:
            return super().estimate(p, q, cost)
        v, x = d.shifted(p, q, cost)
        last = np.searchsorted(d.T, d.T / 2, side="right") - 1
        H = self.heat[-1][np.maximum(last, 0)]
        ind = np.where((last >= 0) & (H < 0.2) & (v < 1) & (x > 1e-4) & (x < 100))[0]
        new = balanced(p, q, cost[ind], H[ind], x[ind], self.ratio)
        use = ind[new < v[ind] * (1 - 1e-6)]
        x[use] *= -1
        v[ind] = np.where(new < v[ind] * (1 - 1e-6), new, v[ind])
        return v, x


def make(s, gamma, speed, last=3006, resolution=51):
    d.T = grid(resolution)
    y = Joint(s, gamma)
    for b in d.schedule(5, 7, 1.43, last)[1:]:
        y.cube(b)
    y.cube(last * 2)
    if b != last or min(y.tail()[0], *(t[0] for t in y.cover[:-1])) <= speed:
        raise ArithmeticError("search failed")
    item = d.extract(y, speed)
    item["ratio"] = str(gamma)
    return item


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x") as out:
        print(json.dumps(make(0.0152, 0.68, 0.033), separators=(",", ":")), file=out)
