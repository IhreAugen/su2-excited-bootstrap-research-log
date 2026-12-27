"""Direct checking of the incoming and outgoing two-point distributions with Arb.
Only the physical periods 3,4,... are enumerated.
"""

from pathlib import Path
import json
import sys
from flint import ctx, arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from interval import moment, exact, check  # noqa: E402

ctx.prec = 448


def control(c):
    check((c["start"], c["finish"]) == (2, 3), "inputs")
    s = exact(c["cap"])
    g = exact(c["gap"])
    check(s > 0 and g > 0, "target")
    path = [[2] * 4, [3] * 4]
    # row[j] is an enclosure for the sum of log defects propagated
    # from j to the current endpoint, in current endpoint units.
    row = [s, arb(0)]
    D = [[arb(0)], row]
    for k, (new, j, a, b) in enumerate(c["path"]):
        x = path[-1]
        u = k % 4
        check(0 <= j < len(path) - 1 and new > x[u] > path[j][u], "step")
        y = x.copy()
        y[u] = path[j][u]
        if j == 0:
            check(y[u] == 2 and min(y[:u] + y[u + 1 :]) >= 3, "one thin side")
        p = arb(x[u]) / y[u]
        q = arb(new) / x[u]
        r = (-exact(a)).exp()
        bound = exact(b)
        check(0 < r < 1 and bound > 0 and (-row[j]).exp() > moment(r, p), "incoming")
        check((-bound).exp() < moment(r**p, q), "outgoing")
        y[u] = new
        path.append(y)
        row = [q * d + bound for d in row] + [arb(0)]
        D.append(row)
    tail = len(path) - 8
    check(tail >= 1 and tail % 4 == 1, "dyadic index")
    v = path[tail]
    end = v[1]
    check(v[2] == v[3] == end, "dyadic cube")
    for k in range(tail, tail + 4):
        check(path[k + 4] == [2 * t for t in path[k]], "dyadic stretch")
        d = D[k + 4][k]
        check(0 < d <= arb(1) / 32 and 8 * d * (g * v[0] / 2).exp() < 1, "dyadic rate")
    seen = set()
    for lo, hi, i, j in c["coverage"]:
        check(3 <= lo <= hi and 0 <= i < j < len(path), "range")
        x, y = path[i], path[j]
        for length in range(lo, hi + 1):
            check(length not in seen and max(x[1:]) <= length <= min(y[1:]) and y[0] > x[0], "period")
            d = D[j][i]
            for n in y[1:]:
                d = d * length / n
            check((-d).exp() > moment((-g * x[0] / 2).exp(), arb(y[0]) / x[0]), "gap")
            seen.add(length)
    check(seen == set(range(3, end)), "coverage")
    return len(seen)


if __name__ == "__main__":
    docs = json.loads((HERE / "paths.json").read_text())
    periods = [control(c) for c in docs]
    print(ctx.prec, "bits", len(docs), "paths", sum(len(c["path"]) for c in docs), "steps")
    print("physical finite periods", sum(periods), "by route", *periods)
