"""Check the arithmetic of the article, independently of the cluster generator.

Input: archived rational *upper bounds*, not the claimed final gap or full.txt.
This does not verify the individual trace reductions. For that, run verify.py --full.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "research/free-exploration/2026-12-26-gap/clusters.txt"


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def coefficients(path):
    """Group by total insertion order, with one root per distinct face."""
    costs, roots = Counter(), Counter()
    rows = path.read_text(encoding="utf-8").splitlines()[1:]
    belts = 0
    for row in rows:
        size, multiplicity, faces, counts, blocks, cost = row.split("|")
        k, a = int(size), int(multiplicity)
        n = sum(map(int, counts))
        require(1 <= k == len(counts) <= n <= 6 and "0" not in counts, row)
        require(a > 0 and int(blocks) >= 0 and Q(cost) >= 0, row)
        if faces == "periodic-belt":
            belts += 1
            require((a, k, n, int(blocks)) == (2, 6, 6, 64), row)
        else:
            require(len(faces.split()) == k, row)
            if k == n:
                roots[k] += a
        costs[n] += Q(a, k) * Q(cost)
    require(belts == 1 and len(rows) == 8365, "incomplete ledger")
    print("clusters.txt sha256", sha256(path.read_bytes()).hexdigest())
    print("rows", len(rows), "including periodic belts", belts)
    print("rooted counts before L=6 identification", [roots[i] for i in range(1, 7)])
    require(costs[1] == Q(4, 3), "single face")
    hand = Q(2, 27) * (Q(9, 4) * Q(2, 3) + 6 * Q(3, 2) * (1 + Q(35, 39)))
    require(costs[2] == hand, "pair calculation in Appendix A")
    # Preserve the paper's directed rounding: orders 3..5 to 0.001, order 6 to 0.01.
    a = dict(costs)
    for n, scale in ((3, 1000), (4, 1000), (5, 1000), (6, 100)):
        a[n] = Q(ceil(costs[n] * scale), scale)
    for n in range(1, 7):
        print("order", n, "sum", costs[n], "ceiling", a[n])
    return a


def budget(a, r):
    """Use s - [s^2]_{<=6} rather than summing omitted products as in the text."""
    items = {i: c * r**i for i, c in a.items()}
    s = sum(items.values())
    low = sum(v * w for i, v in items.items() for j, w in items.items() if i + j <= 6)
    return s, s - low


def check_gap(a):
    # d is a proposed supersolution, not an input spectral estimate.
    for r, d in ((Q(1, 5), Q("0.370")), (Q("0.21"), Q("0.406")),
                 (Q("0.22"), Q("0.460")), (Q(2, 9), Q("0.491"))):
        s, c = budget(a, r)
        margin = d * (1 - d) - c
        require(s < d < Q(1, 2) and margin >= 0, (r, d, s, margin))
        print("r <=", r, "s", s, "d", d, "margin", margin, "gap >=", 3 * (1 - 2*d))
    for r in (Q("0.223"), Q(1, 4)):
        excess = budget(a, r)[1] - Q(1, 4)
        require(excess > 0, ("recheck failure record", r))
        print("r", r, "no six-order supersolution, excess over 1/4", excess)


def check_bridge():
    """Uniform elementary bounds used in Appendix B, with b >= 1."""
    # pi < 22/7 and log(2) < 7/10 give the heat comparison.
    heat = Q(3, 2) * 3 * Q(7, 10) + Q(8, 7) * Q(22, 7)**2
    # log(2) > 2(1/3 + (1/3)^3 / 3) by the positive atanh series.
    log2_lower = 2 * (Q(1, 3) + Q(1, 81))
    require(heat < 15 and 8 * 30 < 16**2, heat)
    require(67 * log2_lower > 46, log2_lower)
    require(Q(16, 256) + Q(8, 128) <= Q(1, 8), "cell")
    # exp(x) <= 1/(1-x) with x=xi*tau <= 1/512.
    require(Q(512, 511) < Q(9, 8), "weight")
    visible = 1 + 2 * Q(9, 8) / (1 - Q(9, 16))
    hidden = 4 + Q(32, 3)
    require(visible < 8 and hidden < 16, (visible, hidden))
    require(4 * 12 * 16 <= 4096 and Q(2*4*12*8, 4096) <= Q(1, 2), "sweep")
    print("heat upper constant", heat, "visible sum <=", visible,
          "hidden sum times p*tau <=", hidden, "sweep factor <=", Q(1, 2))


if __name__ == "__main__":
    check_gap(coefficients(LEDGER))
    check_bridge()
