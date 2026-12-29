"""Hold the route and the two physical times fixed. Test strictly weaker inputs."""

from fractions import Fraction as Q
from pathlib import Path
import json
import sys
from parity_heat import times, terms, raised, exp_up, trial, exponential, SCALE, up
from route import read, verify, refine, demand
from route import joint
from functools import partial


def check(path):
    meta = json.loads(path.read_bytes())
    T, t = map(Q, meta["times"])
    row = read(path.with_name("path" + path.name))
    s, x, gamma = map(Q, (row["budget"], row["start"], row["ratio"]))
    u, v, good, *_ = times(path, T, t, s, x, gamma)
    w = [exp_up(t * Q(2 * e, 3 * 10**9)) for e in trial(path)["delta_1e9"]]
    total = (1 + u) * w[0]
    target = 1 + Q(exponential(t * x / T)[0], SCALE)

    def early(z):
        a = (1 + z) * (w[0] + 2 * w[1] + w[2]) / 4
        demand(total / 2 <= a <= total, "peak")
        return target - raised(a) - raised(total - a)

    nocharge = early(u)
    first = next(v0 for v0, n, b, skip in terms(path)[0] if skip and n == 9)
    nine = early(u - 9 * up(t * first))
    print("early corner margins x1e12", *[k * 10**12 // 1 for k in (nocharge, nine, good)])
    demand(nocharge < nine < 0 < good and early(v) == good, "electric ablation")
    for fun in [None, partial(joint, gamma=gamma, mixed=False)]:
        try:
            verify(row, refine=refine, first=fun)
        except ArithmeticError as exc:
            demand(exc.args[0] == ("secant", 1), "unexpected failure")
            print("rejected", "ordinary half" if fun is None else "uncoupled magnetic", exc)
        else:
            raise AssertionError("comparison passed")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
