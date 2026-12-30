"""Select supporting lines in floating point. No input to the proofs beyond lines.txt."""

import math
from scipy.optimize import minimize_scalar


def trial(u, p, printit=False):
    v = [
        math.exp((b - 4.472518 * 4 / 9) * u)
        for b in (2.0050344, 1.993456, 1.982421, 1.971895)
    ]
    z = v[0] * math.exp(-1.5 * u)
    Q = [(v[i] + 2 * v[i + 1] + v[i + 2]) / 4 for i in range(2)]
    end = [v[0] + 4 * z, (v[0] + v[1]) / 2 + 2 * z, v[1], (v[1] + v[2]) / 2]
    widths = [4 + p * 0.5, 3 + p * 0.25, 4, 2]
    a = [math.sqrt(q) for q in Q]
    b = [math.sqrt((x - Q[k // 2]) / widths[k]) for k, x in enumerate(end)]
    P = [a[k // 2] ** 3 + widths[k] * t**3 for k, t in enumerate(b)]
    y = sum(P) / 4
    w = sum(P[:2]) / 2
    m = [math.sqrt(y), math.sqrt((w - y) / (1 + p * 0.5)), math.sqrt(P[0] - w)]
    params = [int(t * 1e5 + 0.5) for t in a + b + m]
    val = m[0] ** 3 + (1 + p * 0.5) * m[1] ** 3 + m[2] ** 3 - 1
    if printit:
        print(u, p, params, val)
    return (val, params)


for t in (2.98, 3.26, 3.27, 4.1, 5, 5.5, 6):
    for p in range(2):
        trial(t, p, True)
u = minimize_scalar(lambda x: trial(x, 1)[0], bounds=(3, 4), method="bounded").x
trial(u, 1, True)
