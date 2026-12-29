"""Combine the two-time inputs with an accepted joint transport certificate."""

from pathlib import Path
import sys
import json
from trace8 import geometry, times, Q, D, need, spec
from forms8 import check
from route import read, check_route  # imported from balance


def route_file(path):
    name = json.loads(path.read_bytes())["route"]
    if name == "path710.json":
        return D / "balance" / name
    need(name == "path" + path.name, "route file")
    return path.with_name(name)


def arguments(path):
    item = route_file(path)
    row = read(item)
    T, u = map(Q, json.loads(path.read_bytes())["times"])
    s, x, gamma, g = map(Q, [row[k] for k in ("budget", "start", "ratio", "gap")])
    return T, u, s, x, gamma, g


def prove(path):
    R, left, *_ = spec(path)
    T, u, s, x, gamma, g = arguments(path)
    print("geometry", *geometry())
    check(path)
    a = times(path, T, u, s, x, gamma, detail=True)
    print("R T u full plus early late double (ceil x1e12 traces, floor x1e12 margins)")
    print(
        R,
        T,
        u,
        *[-(-v * 10**12 // 1) for v in a[:2]],
        *[v * 10**12 // 1 for v in a[2:]],
        flush=True,
    )
    need(min(a) > 0, "thermal conditions")
    check_route(route_file(path))
    # Inputs below the tested interval. The last two use the preceding case.
    prior = {
        Q(".707"): Q(21, 5591),
        Q(".7055"): Q(140, 11099),
        Q(".77"): Q(1, 80),
        Q(".774"): Q(1, 150),
    }
    need(left in prior and g > 0, "start")
    print("local gap", g / T, "range", 0, R, "gap", min(g / T, prior[left]))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        prove(Path(name))
