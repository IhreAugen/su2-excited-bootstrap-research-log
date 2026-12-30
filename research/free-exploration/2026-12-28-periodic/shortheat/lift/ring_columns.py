"""Independent four-edge kernels at physical field. All column
ceilings at a scale of 10^17 are verified by the fixed point code as well."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z))
from flint import arb, ctx
from ring import charges, thermal

TIME = 171000


def rows():
    ctx.prec = 192
    t = arb(TIME) / 100000
    for a, basis in sorted(charges().items()):
        v = thermal(a, basis, t, t, include_two=True)
        yield " ".join(map(str, (*a, len(basis), *v)))


if __name__ == "__main__":
    with (HERE / "kernel.txt").open("x") as f:
        for line in rows():
            print(line, file=f)
