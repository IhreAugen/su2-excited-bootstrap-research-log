"""Deterministic proposal from the compressed graph and stored discounts."""

import subprocess
import gzip
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from table import deleted, job, setup, need, DEN, Z, WIDTH
from lift_rows import read, weights, included, special


def candidate(data, i, seed, program, discount, steps=420, *, normalized=False):
    unit, labels, rows, levels = data
    trial, e, b = job(i)
    p, N, d = setup(i, levels)
    use = [u for u in included(labels, trial) if u not in deleted(i)]
    ids = {u: k for k, u in enumerate(use)}
    C = 10**12
    coeff = {h: C / (unit**2 * v) for h, v in d.items()}
    out = [f"{len(ids)} {10000 - e} {steps}"]
    for u, (x, y), g in zip(ids, seed, discount or [0] * len(ids), strict=True):
        need(0 <= g < 10**6, "discount")
        T = C * 10**6 // (10**6 - g)
        q = labels[u][2]
        r = []
        for j, h, w in rows[u]:
            if j not in ids:
                continue
            if h:
                k = 1 if h < WIDTH + 13 else 2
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
        force = f"{T} " if normalized else ""
        out.append(f"{x} {y} {int(T * p(q))} {int(T * N(q))} {force}{len(r)}")
        out.extend(r)
    v = subprocess.check_output([program], input=("\n".join(out) + "\n").encode())
    return v.decode().strip()


def generate(data, fac, path):
    with TemporaryDirectory() as root:
        program = Path(root) / "fit"
        subprocess.run(
            ["c++", "-std=c++17", "-O2", Z / "strip_fit.cpp", "-o", program], check=True
        )
        with gzip.open(fac, "rt") as f:
            factors = [list(map(int, item.split())) for item in f]
            need(len(factors) == 13, "factors")
        with (
            path.open("xb") as file,
            gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as f,
        ):
            for i, (_, pairs) in enumerate(weights(41)):
                s = candidate(data, i, pairs, program, factors[i] if i < 13 else None)
                record = (str(i) + " " + s + "\n").encode()
                print("weight", i, sha256(record).hexdigest(), flush=True)
                f.write(record)


def records(path):
    with gzip.open(path, "rt") as f:
        for i, record in zip(range(18), f, strict=True):
            j, *fields = record.split()
            pairs = [tuple(map(int, item.split(":"))) for item in fields]
            need(int(j) == i and all(a > 0 and 0 <= b <= a for a, b in pairs), "record")
            yield i, pairs


if __name__ == "__main__":
    from table import HERE

    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--factors", type=Path, default=HERE / "factors.gz")
    args = cli.parse_args()
    generate(read(41, args.raw), args.factors, args.output)
