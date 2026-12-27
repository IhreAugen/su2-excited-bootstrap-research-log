"""Generate, validate, and only then compare to files and rounded claims."""

from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import json

from local import area, guard, pairs, patch, residual, square, trial, weight
from masks import cycles
from bounds import estimate, label_table
import independent

BASE = Path(__file__).resolve().parent


def run(name, *args):
    command = [sys.executable, "-BOS", name + ".py", *args]
    result = subprocess.check_output(command, cwd=BASE)
    guard(result == (BASE / (name + ".txt")).read_bytes(), ("transcript", name, result))


def main():
    with TemporaryDirectory() as root:
        test = Path(root) / "trial.json"
        run("local", "--save", test)
        run("masks")
        values, fourier, layer, counts, tail = independent.run(test)
        w = weight()
        masks, _ = cycles(4)
        guard(residual(trial()) == values and tuple(fourier) == w, "local Haar moments")
        guard(
            layer
            == (
                area(square(w), 16) / area(w, 16) ** 2,
                *pairs(w, 16),
                patch(w, 16, 1),
                patch(w, 16, 2),
            ),
            "2D layer",
        )
        guard(masks == counts and label_table(w, masks)[::2] == tail, "HS majorant")
        lo, hi = estimate(False)
        guard(F(8204727185505, 10**14) <= lo < hi <= F(8204763364184, 10**14), "quoted interval")
        guard((hi - lo) * 648 < F(102245, 10**8), "trial integration tolerance")
        run("bounds")
        run("independent", test)
        guard(test.read_bytes() == (BASE / "trial.json").read_bytes(), "serialized trial")
        data = json.loads(test.read_text())
        for i in (0, 1, 4, 8):
            bad = json.loads(json.dumps(data))
            bad["integers"][i] += 10**13
            test.write_text(json.dumps(bad))
            try:
                independent.run(test)
            except ValueError:
                continue
            raise ValueError(("corrupted wave accepted", i))
    print("PASS exact layer data, two tail moments, quoted interval and four corruption controls")


if __name__ == "__main__":
    main()
