"""Rebuild scalar certificates and finite Taylor coefficients, then compare archives."""

import argparse
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def run(name, *args):
    return subprocess.check_output(
        [sys.executable, "-BOS", str(ROOT / name), *map(str, args)], text=True
    )


def compare(name, s):
    if (ROOT / name).read_text() != s:
        raise ValueError(("archive mismatch", name))


def rows(s, start, column):
    pairs = [line.split() for line in s.splitlines()[start:]]
    values = {int(r[0]): Fraction(r[column]) for r in pairs}
    if len(pairs) != len(values):
        raise ValueError("duplicate size")
    return values


def main(full):
    with TemporaryDirectory() as td:
        csv = Path(td) / "thermal.csv"
        run("thermal.py", csv)
        compare("thermal.csv", csv.read_text())
        compare("thermal.txt", run("thermal_audit.py", csv))
        compare("energy.txt", run("energy.py"))
        compare("spin_check.txt", run("spin_check.py"))
        print("Thermal and spectral truncation bounds verified in two ways.", flush=True)
        path = Path(td) / "bounds.csv"
        first = run("purity.py", "--save", path)
        compare("purity.txt", first)
        compare("bounds.csv", path.read_text())
        independent = run("independent.py")
        compare("independent.txt", independent)
        print(independent.splitlines()[0], flush=True)
        signed = run("belt.py", *range(3, 9))

        # For portability ignore just the two decimal diagnostics.
        def exact(s):
            return [r.split()[:3] + r.split()[5:] for r in s.splitlines()[1:]]

        if exact(signed) != exact((ROOT / "belt.txt").read_text()):
            raise ValueError("endpoint table changed")
        b = rows(signed, 1, 2)
        if sorted(b) != list(range(3, 9)) or b != rows(independent, 2, 2):
            raise ArithmeticError("two interval integrations disagree")
        print("Signed exponential and positive marked histories agree at L=3..8.", flush=True)
        sizes = range(3, 7 if full else 5)
        w = run("wave_check.py", *sizes)
        archived = (ROOT / "wave.txt").read_text()
        if w.splitlines() != archived.splitlines()[: len(sizes) + 1]:
            raise ValueError("Haar calculation changed")
        if rows(archived, 1, 3) != {i: b[i] for i in range(3, 7)}:
            raise ArithmeticError("wave and time representations disagree")
        print(
            "Independent Haar calculation rebuilt at",
            list(sizes),
            "; all four archived fractions agree.",
        )
        print("No r=1 heat-trace ratio supplied or certified.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true", help="also recompute wave coefficients for L=5,6")
    main(ap.parse_args().full)
