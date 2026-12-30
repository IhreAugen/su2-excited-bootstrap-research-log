"""Optional FLINT / Arb cross-check against the recorded table.

This path uses the same rational input integrals as orders.py.
"""

from pathlib import Path
import json
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "eighth"))
from flint import arb, ctx, fmpq as Q, fmpq_mat
from rebuild_wave import recover

ctx.prec = 320
ref = Path(__file__).with_name("orders.txt").read_text().splitlines()
cubes = [recover("A", j, 8)[0] for j in range(3)]
big = recover("B", 0, 8)[0]


def positive(box, k, bound):
    _, n, h, w = box
    index = range(k, -1, -1)
    a = fmpq_mat([[h[i, j] - w[i, j] + bound * n[i, j] for j in index] for i in index])
    if not (a == a.transpose()):
        raise ArithmeticError("a == a.transpose()")
    # Since a is real symmetric, det(tI+a) has all coefficients positive iff a > 0.
    return all(c > 0 for c in (-a).charpoly().coeffs())


for k in range(4, 9):
    degree, left, right, lo, hi = map(int, ref[k - 3].split())
    if not (
        k == degree
        and (lo, hi) == (3 * left - 2 * (right + 1), 3 * (left + 1) - 2 * right)
    ):
        raise ArithmeticError(
            "k == degree and (lo,hi) == (3*left-2*(right+1),3*(left+1)-2*right)"
        )
    for box, tick in [(cubes[0], left), (big, right)]:
        if not (not positive(box, k, Q(tick, 10**11))):
            raise ArithmeticError("not positive(box,k,Q(tick,10**11))")
        if not (positive(box, k, Q(tick + 1, 10**11))):
            raise ArithmeticError("positive(box,k,Q(tick+1,10**11))")
for row, n in zip(ref[7:13], (10, 12, 14, 15, 16, 17), strict=True):
    vals = [Q(3, 2) * sum(box[0][: n + 1]) - sum(big[0][: n + 1]) for box in cubes]
    if not (
        [n] + [int((v * 10**13).floor()) for v in vals] == list(map(int, row.split()))
    ):
        raise ArithmeticError(
            "[n]+[int((v*10**13).floor()) for v in vals] == list(map(int,row.split()))"
        )
print("PASS Ritz brackets and three formal pressure tables")

row = json.loads((root / "trace60/path775.json").read_bytes())
x, s, gamma = [arb(row[k]) for k in ("start", "budget", "ratio")]
p = arb(3) / 2
T = arb(5)
a, b, c = [(T * arb(z) / p).exp() for z in ("0.003", "0.0012", "0.0001")]
A = arb("1.02") * a
F = 2 * s - arb("0.03") - p * arb("0.02") ** 2
F2 = 2 * gamma * s - arb("0.001") - p * arb("0.02") ** 2
if not (F > 0 and F2 > 0):
    raise ArithmeticError("F > 0 and F2 > 0")
for plus, expected in [("0.003", 1), ("0.004", -1)]:
    D = (1 + arb(plus)) * (a + 2 * b + c) / 4
    E = 1 + (-x).exp() - D**p - (A - D) ** p
    if not (1 < D < A < 2 * D and expected * E > 0):
        raise ArithmeticError("1 < D < A < 2*D and expected*E > 0")
    print("Conditional U+", plus, "E F F2", *[v.str(15) for v in (E, F, F2)])
if not (arb(7).log() * 212 / 9 > arb("45.83699462")):
    raise ArithmeticError('arb(7).log()*212/9 > arb("45.83699462")')
if not ((arb(3507) / 200).exp() < 58_500_000):
    raise ArithmeticError("(arb(3507)/200).exp() < 58_500_000")
wind = 12 * (-arb(45) / 4).exp()
total = wind + 9 * (-arb(15) / 2).exp()
if not (arb("0.00513384") < total < arb("0.00513385")):
    raise ArithmeticError('arb("0.00513384") < total < arb("0.00513385")')
if not (arb("0.00015608") < wind < arb("0.00015609")):
    raise ArithmeticError('arb("0.00015608") < wind < arb("0.00015609")')
print(
    "PASS elementary comparisons. Untwisted winding lower bounds",
    total.str(12),
    wind.str(12),
)
