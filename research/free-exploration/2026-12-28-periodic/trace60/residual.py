"""Hold v,u and the pressure polynomial fixed. Drop only the last-layer correction."""

from pathlib import Path
import sys
import json
from forms8 import Q, load_data, spec, trial, trial_columns, polynomials, Poly, layer_gain, need


def test(path):
    need(json.loads(path.read_bytes()).get("last_layer", False), "control")
    R = spec(path)[0]
    t = trial(path)
    print("R sign original layer_term improved (floor x1e12 at R)")
    for sign in range(3):
        (p, _, _, _), M, _ = load_data(path, sign)
        v, u, _ = trial_columns(path, sign)
        b = Poly(p) + Q(t["offset_1e9"][sign], 10**9)
        extra = layer_gain(path, sign, b, v, u, M)(R)
        new = polynomials(path, sign)[2](R)
        old = new - extra
        need(new > 0 and extra >= 0, "residual")
        print(R, sign, *[z * 10**12 // 1 for z in (old, extra, new)], flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        test(Path(name))
