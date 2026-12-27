"""Propose rational envelopes, with time in units T/100. No floating-point acceptance tests."""

from math import prod, log
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from design import cost, inverse, defects  # noqa:E402

# Each layer grows the three spatial lengths and then the temporal one.
TIMES = [212, 275, 458, 681, 1147, 1619, 2709, 3749, 6396, 9078, 13798, 20013, 30420, 46238]
PERIODS = [3, 4, 6, 9, 13, 19, 29, 41, 62, 90, 132, 193, 281, 411]


def propose(s, times=TIMES, sides=PERIODS, order=(1, 2, 3, 0)):
    boxes = [(100, 2, 2, 2), (times[0], 3, 3, 3)]
    seed = float(s) * times[0] / 100
    history = [seed, 0.0]
    path = []
    growth = [(i, (h if i else t)) for t, h in list(zip(times, sides, strict=True))[1:] for i in order]
    for i, to in growth + [(i, 0) for i in (order * 2)[:7]]:
        y = boxes[-1]
        if to == 0:
            to = 2 * y[i]
        q = to / y[i]
        proposals = []
        for a, old in enumerate(boxes):
            z = min(old[1:]) if i else old[0]
            if z >= y[i]:
                continue
            p = y[i] / z
            t = inverse(history[a], p)
            if t > 0:
                proposals.append((cost(p * t, q), a, p, t))
        _, j, p, t = min(proposals)
        lower = format(t * (1 - 1e-9), ".14g")
        upper = format(cost(p * float(lower), q) * (1 + 1e-9), ".14g")
        if not 0 < float(upper) < 0.2:
            raise ValueError("outside design range")
        path.append([i, to, j, lower, upper])
        history = [q * z + float(upper) for z in history] + [0.0]
        boxes.append(y[:i] + (to,) + y[i + 1 :])
    # Volumes for inference from the virtual index are never used by defects.
    # For its initial transition the accumulated cost is exactly seed.
    loss = defects(boxes, [seed] + [float(k[-1]) for k in path])
    first = 3
    end = len(boxes) - 8
    last_period = boxes[end][1]
    M = max(loss[j, j + 4] for j in range(end, end + 4))
    if M >= 1 / 32:
        raise ValueError("tail")
    g = -log(8 * M) * 100 / boxes[end][0]
    covered = []
    for hi in sorted({min(last_period - 1, min(y[1:])) for y in boxes}):
        if hi < first:
            continue
        candidates = []
        for j, y in enumerate(boxes):
            if max(y[1:]) > first:
                break
            for k in range(j + 1, len(boxes)):
                z = boxes[k]
                if z[0] <= y[0] or min(z[1:]) < hi:
                    continue
                t = inverse(loss[j, k] * hi**3 / prod(z[1:]), z[0] / y[0])
                candidates.append((100 * t / y[0], j, k))
        m, a, b = max(candidates)
        g = min(g, m)
        covered.append([first, hi, a, b])
        first = hi + 1
    return g, dict(budget=s, initial=times[0], path=path, cover=covered)


def variant(s, q, a, n):
    ts = [round(100 * a * q**j) for j in range(n + 1)]
    sizes = [3]
    for j in range(1, n + 1):
        sizes.append(max(sizes[-1] + 1, round(3 * q**j)))
    return propose(s, ts, sizes)


def proposals():
    return [
        (".0045", ".65", 7),
        (".005", ".56", 7),
        (".0055", ".48", 7),
        (".006", ".4", 7),
        (".0065", ".31", 7),
        (".007", ".24", 11),
        (".00725", ".20", 11),
        (".0075", ".16", 11),
        (".00775", ".11", 11),
        (".0079", ".08", 11),
        (".008", ".056", 12),
        (".0081", ".027", 13),
        (".00814", ".009", 13),
        (".008145", ".005", 13),
    ]


if __name__ == "__main__":
    import json

    records = []
    for s, g, n in proposals():
        score, w = propose(s, TIMES[: n + 1], PERIODS[: n + 1])
        if score <= float(g):
            raise ValueError("proposal")
        records.append(dict(w, gap=g))
    with Path(sys.argv[1]).open("x") as stream:
        print(json.dumps(records, separators=(",", ":")), file=stream)
