"""Five Bernstein checks, full thermal error, and covering paths."""

from sumgrams import BASE, guard, small
from bounds import check_energy, cap, pedestal
from fractions import Fraction as Q
from paths import verify
import csv
import json


def run(data, entries):
    paths = json.loads((BASE.parent / "thin" / "paths.json").read_text())
    print("R T 5_Bernstein_minima_floor_x1e12 S_ceil_x1e12 gap")
    for d in entries:
        R, pen, eps, s, g = map(Q, (d["R"], d["loss"], d["eps"], d["cap"], d["gap"]))
        k, T = int(d["k"]), int(d["T"])
        guard(R > 0 and T > 0 and g > 0, "row")
        margins = check_energy(data, k, R, pen, eps)
        excess = cap(R, T, eps)
        guard(0 < excess < s, "defect")
        (path,) = [p for p in paths if Q(p["cap"]) == s]
        verify(path)
        guard(T * g <= Q(path["gap"]), "gap")
        print(R, T, *(v * 10**12 // 1 for v in margins), -(-excess * 10**12 // 1), g)


if __name__ == "__main__":
    values = small()
    print("independent trial floor at R=.57 x1e12", pedestal(values, 4, Q(".57")) * 10**12 // 1)
    with (BASE / "entries.csv").open() as f:
        run(values, csv.DictReader(f))
