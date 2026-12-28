"""Counterexamples to two shortcuts, an input ablation and deliberately spoiled certificates."""

from fractions import Fraction as Q
from pathlib import Path
import csv
import gzip
import tempfile
from certify_gap import HERE, MAX, polynomial, verify
from supporting import need, check, ALPHA, BETA
from damping import heat
from occupation import thermal
from prove import phi, exponential, SCALE
from model import routes
from contextlib import redirect_stdout
from io import StringIO


def rejected(fn, where):
    try:
        with redirect_stdout(StringIO()):
            fn()
    except (ArithmeticError, ValueError) as exc:
        print("rejected", where, type(exc).__name__)
    else:
        raise RuntimeError(where)


def examples():
    # H=S+K with S=diag(0,6), K=[[1,-1],[-1,1]].
    # lambda_low=4-sqrt(10)<1. Second-component probability (1-3/sqrt(10))/2>1/40.
    # Hence (exp(-H))22 > 1/120 while exp(-6)(exp(-K))22 < 1/120.
    need(
        9 < 10
        and 9 * 400 < 10 * 19**2
        and 3 * exponential(Q(1))[0] > SCALE > 120 * exponential(Q(6))[1],
        "diagonal",
    )
    print("two by two diagonal counterexample, strict separator 1/120")
    # At x=alpha and y=1 the Young inequality is exact. A larger coefficient fails.
    need(ALPHA**2 + BETA * (1 - ALPHA) ** 2 == ALPHA, "tangent")
    print("sharp scalar coefficient", ALPHA)
    # Replacing the temperature-dependent bound by the mean can go in the wrong direction.
    need(exponential(Q(4))[0] > 0 and 2 * exponential(Q(2))[1] < SCALE, "moment")
    print("equal masses at 0 and 4, mean 2, heat at time one exceeds 1/2")


def rows():
    with (HERE / "table.csv").open() as f:
        return [list(map(Q, row)) for row in list(csv.reader(f))[1:]]


def mutations():
    spec = rows()[-1]
    R, T, u, w, e, s, g = spec
    need(R == MAX, "test extent")
    rejected(lambda: verify(R, T, u, w / 2, e, s, g), "half remainder allowance")
    rejected(lambda: verify(R, T, u, w, e / 2, s, g), "half energy difference")
    rejected(lambda: verify(R, T, u, w, e, s, g * 2), "doubled gap")
    rejected(lambda: heat(R, Q(7)), "early time")
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder) / "bad.gz"
        with gzip.open(HERE / "pairs.gz", "rt") as f:
            lines = f.readlines()
        words = lines[0].split()
        words[3] = "0:0"
        lines[0] = " ".join(words) + "\n"
        with gzip.open(p, "wt") as f:
            f.writelines(lines)
        rejected(lambda: check(p), "missing comparison row")
    # The first trial envelope failed near zero. The value is after removing r^14.
    bad = polynomial(R, w, amplitude=10)[2](0)
    need(bad < 0, "failed prototype")
    print("original envelope at zero after division, floor x1e12", bad * 10**12 // 1)


def comparison():
    (row,) = [r for r in rows() if r[0] == Q(".70")]
    R, T, u, w, e, s, g = row
    with (HERE.parent / "shear" / "table.csv").open() as f:
        (old,) = [Q(a["eps"]) for a in csv.DictReader(f) if Q(a["R"]) == R]
    x, _, _ = routes()[s]
    print("fixed R,T,u,budget", R, T, u, s)
    print("input  energy_difference early_slack late_slack floors_x1e12")
    for tag, eps, fn in (
        ("old", old, thermal),
        ("heat", old, heat),
        ("energy", e, thermal),
        ("both", e, heat),
    ):
        a = phi(x * u / T)[0] - u * eps - Q(3, 2) * fn(R, u)
        b = 2 * (s - eps * T) - Q(3, 2) * fn(R, 2 * T)
        print(tag, eps, *(z * 10**12 // 1 for z in (a, b)))
        need((min(a, b) > 0) == (tag == "both"), "same path", tag)


if __name__ == "__main__":
    examples()
    mutations()
    comparison()
