"""Two time tests and the half-period route. All steps of verification use rationals."""

from fourth import FIRST, LAST, Q, ROOT, RHO, preparation, heat, need, geometry, ORDER, LARGE
from energy import propose, polynomials
from polarized import prove
from model import routes, propagated
from prove import phi
from pathlib import Path
import csv
import sys


def cost(R, e, t):
    return t * e + Q(3, 2) * heat(R, t)


def design(R):
    from math import exp, log, expm1

    loss, e = propose(R)
    rows, cs, m, k = preparation(R)
    data = [(float(z), float(a), float(b)) for z, a, b in rows]
    samples = []
    for i in range(1600, 3401):
        u = i / 200
        z = exp(-float(k) * u)
        if z >= float(RHO):
            continue
        rem = 2 / float(RHO) ** ORDER
        for a in reversed(cs):
            rem = a + rem * z
        upper = float(LARGE) * rem * exp(-u * float(m)) + sum(
            (a + b * u) * exp(-u * v) for v, a, b in data
        )
        f = u * float(e) + 1.5 * upper
        if f < 0.6:
            samples.append((u, -log(expm1(f))))
    options = []
    for s, (x, g, _) in routes().items():
        t, u = min((max(u, u * float(x) / speed), u) for u, speed in samples)
        T = Q(int(1000 * t) + 1, 1000)
        ok = cost(R, e, 2 * T) < 2 * s
        options.append((not ok, -g / T if ok else -s, T, Q(round(200 * u), 200), s))
    failed, minus, T, u, s = min(options)
    return R, T, u, loss, e, s, Q() if failed else -minus


def verify(R, T, u, w, e, s, g):
    need(FIRST < R <= LAST and T >= u >= 8 and min(w, e, s) > 0 and g <= Q(75, 1136), "domain")
    p = prove(polynomials(R, w), R, e)
    x, speed, early = propagated(s)
    need(early >= 2, "first call")
    a = phi(x * u / T)[0] - cost(R, e, u)
    b = 2 * s - cost(R, e, 2 * T)
    need(a > 0 and ((g > 0 and speed == T * g and b > 0) or (not g and b < 0)), "verdict", R)
    return p, a, b


def run(path):
    geometry()
    print("R T early floors_x1e12 (lower upper polarized norm value energy early late) budget gap")
    previous = Q()
    with path.open() as f:
        for fields in list(csv.reader(f))[1:]:
            row = list(map(Q, fields))
            R, T, u, w, e, s, g = row
            p, a, b = verify(*row)
            need(previous < R, "order")
            print(R, T, u, *(v * 10**12 // 1 for v in [*p, a, b]), s, g, flush=True)
            previous = R


if __name__ == "__main__":
    if sys.argv[1:2] == ["--design"]:
        print("R,T,early,loss,eps,budget,gap")
        for key in sys.argv[2:]:
            print(*design(Q(key)), sep=",", flush=True)
    else:
        run(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "table.csv")
