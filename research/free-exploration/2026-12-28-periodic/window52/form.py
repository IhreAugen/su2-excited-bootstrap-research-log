"""Rank-two vacuum estimate using a separate diagonal lower bound at each electric energy."""

from fractions import Fraction as Q
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = HERE.parent
CUBE = D / "cube2"
sys.path.insert(0, str(CUBE))
from moments import data, projected, IDS  # noqa: E402
from support22 import need  # noqa: E402

CUT = 52
STAR = Q(3, 2)
STAR_ENERGY = 24 * Q(30931, 100000)


def input_data(name):
    o = json.loads((HERE / (name + ".json")).read_text())
    c, b = Q(o["lambda"]), Q(o["upper"])
    need(0 < c < STAR and b > 0, "parameters")
    S = {int(q): Q(t, 10**7) for q, t in o["support_1e7"].items()}
    need(min(S.values()) > 0 and min(S) >= 12 and all(q % 2 == 0 for q in S), "support")
    trial = [Q(0)] + [Q(z, 10**9) for z in o["trial_1e9"]] + [Q(0)]
    need(len(trial) == 8 and trial[1] == 1, "trial")
    return c, b, S, trial


def diag(lam, b, S, q):
    h = Q(q, 4)
    L = lam * (h + STAR_ENERGY) / STAR
    need(q % 2 == 0 and q >= 12 and (q > CUT or q in S), "label", q)
    s = S.get(q, h + 24 * b - L)
    need(s > 0, "positive support", q)
    return h + 24 * b - s, L, s


def residual(key):
    c, b, S, u = key
    p, N, H, W, T = data()
    Dq = projected(p, T)
    value = sum(u[i] * u[j] * (H[i, j] - c * W[i, j] + 24 * b * N[i, j]) for i in IDS for j in IDS)
    w = sum(p[i + 1] * u[i] for i in IDS)
    need(w != 0, "plaquette")
    room = value - c * c * w * w / (24 * b)
    levels = sorted({q for i, j, q in Dq})
    loss = Q()
    for q in levels:
        t = [Q()] + [
            Q(q, 4) * (u[i] - c * u[i - 1])
            + 24 * b * u[i]
            - c * sum(p[j + 1 - i] * u[j] for j in range(i + 1, 7))
            for i in range(1, 8)
        ]
        norm = sum(t[i] * t[j] * Dq.get((i, j, q), 0) for i in IDS for j in IDS)
        need(norm >= 0, "norm")
        loss += norm / diag(c, b, S, q)[2]
    return levels, w, room, loss


def cost(key):
    levels, w, room, loss = residual(key)
    need(room > loss > 0, "vacuum", key[0])
    return len(levels), *[t * 10**12 // 1 for t in [abs(w), room, loss, room - loss]]


def pairs(name):
    with gzip.open(HERE / (name + ".gz"), "rt") as f:
        return [tuple(map(int, entry.split(":"))) for entry in f.read().split()]


if __name__ == "__main__":
    for name in sys.argv[1:]:
        item = input_data(name)
        print(*item[:2], *cost(item))
