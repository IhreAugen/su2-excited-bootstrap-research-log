"""Verify rejection of broken propagation witnesses."""

from copy import deepcopy
from prove import verify, paths


def reject(data, reason):
    try:
        verify(data)
    except ArithmeticError as error:
        msg = str(error)
        if reason not in msg:
            raise
        print("rejected", reason)
        return
    raise RuntimeError("accepted " + reason)


if __name__ == "__main__":
    original = paths()[-1]
    d = deepcopy(original)
    d["budget"] = "0.0088"
    reject(d, "start")
    d = deepcopy(original)
    d["space"][0][-1] = "40"
    reject(d, "stretch")
    d = deepcopy(original)
    d["energy"][0][-1] = "0.0000001"
    reject(d, "increment")
    d = deepcopy(original)
    d["energy"][0][2] = "100"
    reject(d, "secant")
    d = deepcopy(original)
    d["energy"][0][0] = d["energy"][0][1]
    reject(d, "secant data")
    d = deepcopy(original)
    d["cover"].pop()
    reject(d, "missing interval")
    d = deepcopy(original)
    d["sides"][-1] -= 1
    reject(d, "geometry")
    d = deepcopy(original)
    d["gap"] = "0.016"
    reject(d, "tail")
