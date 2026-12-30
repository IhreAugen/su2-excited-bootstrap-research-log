"""Strip comparison with fixed rational multipliers on A, width 41.
Generate integer witnesses from lift41 and certify them by clearing all
denominators in the eliminated rows. The raw-graph check is independent.
"""

import argparse
import gzip
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from lift_rows import (
    DEN,
    HERE,
    ORIGIN,
    included,
    special,
    reference,
    read,
    specs,
    weights,
    need,
    check_blocks,
)
from strip import COEF, gain

# In the order of the established min-max projections in lift_rows.py.
# m in 1e-5, epsilon and b in 1e-4. Keep sectors 2,3,6,7 at their old
# (strong enough) exactly checked bounds.
PLANS = [
    (17047, 10, 60),
    (20790, 29, 120),
    (9215, 14, 90),
    (9370, 14, 90),
    (9540, 14, 90),
    (9725, 14, 90),
    (9910, 14, 90),
    (10110, 14, 90),
    (10340, 15, 90),
    (10610, 15, 90),
    (11198, 16, 90),
    (16700, 22, 120),
    (18755, 29, 120),
]


def plan(i):
    trial = list(specs(41))[i]
    if i >= len(PLANS):
        return trial, 0, 0
    floor, e, b = PLANS[i]
    return (*trial[:3], floor, trial[4]), e, b


def setup(i, levels):
    trial, e, b = plan(i)
    lam, B = reference(trial)

    def N(q):
        return (Q(q, 4) + B) / lam

    def p(q):
        return Q(q, 4) + ORIGIN - Q(trial[3], DEN)

    need(trial[0] in (0, 1), "even kinetic parity only")
    a, h = gain(Q(e, 10000), Q(b, 10000), Q(1, 2))
    d = {
        q: p(q)
        - N(q)
        + (a * N(q) - h * q * COEF[(q - 42) // 2] if q < 54 else -Q(b, 10000) * N(q))
        for q in levels
        if q % 2 == 0
    }
    need(
        all(d[q] > 0 for q in range(42, 55, 2)) and 10000 * lam > 10000 + b,
        "all higher levels",
    )
    return p, N, d


def candidate(data, i, seed, program, steps=210):
    unit, labels, rows, levels = data
    trial, e, b = plan(i)
    p, N, d = setup(i, levels)
    ids = {u: k for k, u in enumerate(included(labels, trial))}
    C = 10**12
    coeff = {h: C / (unit**2 * v) for h, v in d.items()}
    out = [f"{len(ids)} {10000 - e} {steps}"]
    for u, (x, y) in zip(ids, seed, strict=True):
        q = labels[u][2]
        r = []
        for j, h, w in rows[u]:
            if j not in ids:
                continue
            if h:
                k = 1 if h < 54 else 2
                t = coeff[h]
                value = w * t.numerator // t.denominator
            else:
                k = 0
                value = (
                    C
                    * w
                    * (trial[-1] if special(u, j, labels) else DEN)
                    // (DEN * unit)
                )
            r.append(f"{ids[j]} {k} {value}")
        out.append(f"{x} {y} {int(C * p(q))} {int(C * N(q))} {len(r)}")
        out.extend(r)
    v = subprocess.check_output([program], input=("\n".join(out) + "\n").encode())
    return v.decode().strip()


def write(data, path):
    with TemporaryDirectory() as root:
        program = Path(root) / "fit"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", HERE / "strip_fit.cpp", "-o", program],
            check=True,
        )
        with (
            path.open("xb") as file,
            gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as f,
        ):
            for i, (_, pairs) in enumerate(weights(41)):
                if i == len(PLANS):
                    break
                out = candidate(data, i, pairs, program)
                record = (str(i) + " " + out + "\n").encode()
                print("proposal", i, sha256(record).hexdigest(), flush=True)
                f.write(record)


def records(path):
    with gzip.open(path, "rb") as f:
        for i, line in zip(range(len(PLANS)), f, strict=True):
            fields = line.split()
            need(int(fields[0]) == i, "id")
            pairs = [tuple(map(int, p.split(b":"))) for p in fields[1:]]
            need(all(x > 0 and 0 <= y <= x for x, y in pairs), "weights")
            yield i, pairs


def check(data, i, pairs):
    trial, e, b = plan(i)
    s, c, nu, m, rho = trial
    need(
        0 < rho <= DEN
        and (nu < 0 or (s == 1 and c == 0 and 8 * rho * rho >= (8 - nu) * DEN**2)),
        "line",
    )
    unit, labels, rows, levels = data
    p, N, d = setup(i, levels)
    G = {q: 1 / (unit**2 * slope * 10000**2) for q, slope in d.items()}
    den = lcm(
        unit * DEN,
        *(v.denominator for v in G.values()),
        *(f(q).denominator for f in [p, N] for q in range(42)),
    )
    V = {q: int(v * den) for q, v in G.items()}
    P = [int(p(q) * den) for q in range(42)]
    L = [int(N(q) * den) for q in range(42)]
    K = den // (unit * DEN)
    x = dict(zip(included(labels, trial), pairs, strict=True))
    margin = []
    for k, (u, v) in x.items():
        q = labels[k][2]
        z = P[q] * u * u - L[q] * v * v
        for j, h, w in rows[k]:
            if j not in x:
                continue
            a, t = x[j]
            if h:
                eta = 10000 - e if h < 54 else 10000
                z -= V[h] * w * (10000 * u - eta * v) * (10000 * a - eta * t)
            else:
                z -= K * w * (rho if special(k, j, labels) else DEN) * (u * a - v * t)
        margin.append(z * 10**12 // (den * u * u))
    if (s, c) == (0, 0):
        check_blocks(data, x, rho, DEN, N(0))
    print(*trial, e, b, len(x), min(margin), flush=True)
    need(min(margin) > 0, "integer slack")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("pairs", type=Path)
    ap.add_argument("--generate", action="store_true")
    args = ap.parse_args()
    data = read(41, args.raw)
    if args.generate:
        write(data, args.pairs)
    print("sector cut nu gap rho e b rows margin_x1e12")
    for i, pairs in records(args.pairs):
        check(data, i, pairs)
    print("PASS both kinetic subsums and shared targets")


if __name__ == "__main__":
    main()
