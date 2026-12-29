"""Combine one pressure certificate, the two thermal times and a verified spatial route."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import json

from parity_heat import geometry, times, need, spec
from route import read, check_route
from forms_check import check


def prove(path):
    R, left, *_ = spec(path)
    item = path.with_name("path" + path.name)
    row = read(item)
    T, u = map(Q, json.loads(path.read_bytes())["times"])
    s, x, gamma, g = map(Q, [row[k] for k in ("budget", "start", "ratio", "gap")])
    print("geometry", *geometry())
    check(path)
    a = times(path, T, u, s, x, gamma)
    print("R T u full plus early late double (floor x1e12)")
    print(R, T, u, *[k * 10**12 // 1 for k in a], flush=True)
    need(min(a) > 0, "two thermal times")
    check_route(item)
    need(left == Q(".707") and g / T <= Q(21, 5591), "overlap")
    print("range", 0, R, "gap", g / T)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        prove(Path(name))
