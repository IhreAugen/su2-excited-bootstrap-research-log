"""Apply both C pressure proofs at q<=68 to the same angular tape."""

from pathlib import Path
import sys
import gzip
import json
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z / "vertex"))
from digests import verify


def check(case, raw, tape, mode):
    spec = json.loads((case / "case.json").read_text())
    if Q(spec["lambda"]) != Q("1.19") or Q(spec["upper"]) != Q("0.120682"):
        raise ArithmeticError("pressure point for the trace")
    checks = verify(raw)
    if mode == "alternate":
        from cross_blocks import run
        from cross_local import compare

        compare(tape)
        run(Z, raw, case, 32, tape, gradient=True, cut=68, checks=checks)
        return
    from case import inputs

    data = inputs(Z, raw, case, gradient=True, cut=68, checks=checks)
    if mode == "propose":
        from assign import propose

        with (case / "target.gz").open("xb") as f:
            f.write(gzip.compress(propose(32, tape, *data), mtime=0))
    elif mode == "primary":
        from exact import proof

        proof(32, tape, case / "target.gz", *data)
    else:
        raise ValueError("propose, primary or alternate")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    check(
        Path(sys.argv[3]) if len(sys.argv) > 3 else HERE / "1190",
        root,
        root / "pc.txt",
        sys.argv[2],
    )
