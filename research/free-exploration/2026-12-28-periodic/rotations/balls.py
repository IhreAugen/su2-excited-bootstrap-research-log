"""Check every step and each finite size by moments of probability vectors."""

from itertools import permutations
import json
from pathlib import Path
import sys
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from interval import check, exact, moment  # noqa:E402

ctx.prec = 448


def audit(item):
    threshold, g = map(exact, (item["budget"], item["gap"]))
    a = item["initial"]
    check(a > 100 and g > 0 and threshold > 0, "start")
    path = [[100, 2, 2, 2], [a, 3, 3, 3]]
    row = [threshold * a / 100, arb(0)]
    history = [[], row]
    axes = []
    for u, to, j, t, amount in item["path"]:
        v = path[-1]
        check(0 <= u <= 3 and to > v[u] and 0 <= j < len(path) - 1, "direction")
        # Try all physically allowed relabellings, with no temporal permutations.
        before = path[j]
        trial = []
        for orientation in permutations(before[1:]):
            p = [before[0], *orientation]
            if all(p[k] <= v[k] for k in range(4) if k != u):
                trial.append(p[u])
        z = min(trial)
        if j == 0:
            w = v.copy()
            w[u] = z
            check(w[0] >= 100 and min(w[1:]) >= 2 and sorted(w[1:])[1] >= 3, "precursor")
        check(v[u] > z, "earlier length")
        p = arb(v[u]) / z
        q = arb(to) / v[u]
        x = (-exact(t)).exp()
        b = exact(amount)
        check(0 < x < 1 and b > 0, "positive")
        check((-row[j]).exp() > moment(x, p), "moment constraint")
        check(moment(x**p, q) > (-b).exp(), "next moment")
        row = [d * q + b for d in row] + [arb(0)]
        history.append(row)
        axes.append(u)
        w = v.copy()
        w[u] = to
        path.append(w)
    check(len(axes) >= 7 and len(set(axes[-7:-3])) == 4 and axes[-7:-4] == axes[-3:], "terminal cycle")
    end = len(path) - 8
    v = path[end]
    check(end >= 1 and v[1] == v[2] == v[3], "last cube")
    for j in range(end, end + 4):
        for i in range(j, j + 4):
            u = axes[i - 1]
            check(path[i + 1][u] == 2 * path[i][u], "binary")
        hit = history[j + 4][j]
        check(0 < hit <= arb(1) / 32 and 8 * hit < (g * (-v[0]) / 100).exp(), "exponential tail")
    seen = set()
    for start, stop, j, k in item["cover"]:
        check(3 <= start <= stop and 0 <= j < k < len(path), "coverage")
        y, w = path[j], path[k]
        p = arb(w[0]) / y[0]
        check(p > 1, "time")
        for L in range(start, stop + 1):
            check(L not in seen and max(y[1:]) <= L <= min(w[1:]), "integer")
            seen.add(L)
            b = history[k][j]
            for length in w[1:]:
                b = b * L / length
            check((-b).exp() > moment((-g * y[0] / 100).exp(), p), "probability")
    check(seen == set(range(3, v[1])), "no holes")
    return len(seen)


if __name__ == "__main__":
    cert = json.loads((HERE / "paths.json").read_text())
    sizes = [audit(r) for r in cert]
    print(ctx.prec, "bits", len(sizes), "paths", sum(len(r["path"]) for r in cert), "steps")
    print(sum(sizes), "finite periods", *sizes)
