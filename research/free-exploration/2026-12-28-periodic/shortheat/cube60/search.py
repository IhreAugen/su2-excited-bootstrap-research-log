"""Exploration on a larger neutral pressure window. Never certifies an inequality."""

import sys
import time
import json
import gzip
from pathlib import Path
from check import WINDOW, once, setup, verify_raw, TemporaryDirectory

t0 = time.monotonic()


def log(*s):
    print(*s, "t=%.2f" % (time.monotonic() - t0), flush=True)


def trial(a, b, out, rounds=3):
    from generate import Cmodel, preset, np, brentq

    c = Cmodel(a, b)
    log("start", a, b, len(c.q), len(c.hq), "Dmin", min(c.D[c.hi]))
    for k in range(rounds):
        r = c.tune(115, True, False, 2e-10)
        log("round", k, *map(float, r))
        if k >= 1 and min(1 - r[0], r[1]) < -0.05 and r[0] > 1.004:
            log("unfitted", a, b)
            return
    rho, m, o = c.tune(200, False, False, 1e-8)
    log("hold", rho, m, o)
    # Keep all the diagonal supports positive. Raising b with fixed supports also
    # improves every row, but must still be charged in the vacuum residual.
    top = max(0.0, -m / 24)
    if top > 0.006:
        log("infeasible at chosen cost", top)
        return

    def residual(B):
        return preset(a, B)(c.S + 24 * (B - b - top))[1]

    try:
        root = (
            b + top
            if residual(b + top) > 0
            else brentq(residual, b + top, b + top + 0.03)
        )
    except ValueError:
        log("Schur bracket failed", a, b)
        return
    height = np.ceil((root + 0.000001) * 10**6) / 10**6
    v = 24 * (height - b - top)
    # if min margin is <=0, buy a small additional uniform slack
    if m < 0.0001:
        height += 0.000006
    height = round(float(height), 6)
    log(
        "fit",
        a,
        root,
        height,
        "D37",
        4.47 + 37 / 4 - (37 / 4 + 54 * height) / a,
        "D42",
        4.47 + 42 / 4 - (42 / 4 + 54 * height) / a,
    )
    row = np.rint((c.S + v) * 10**7).astype(int)
    g, e, u = preset(a, height)(row / 1.0e7)
    candidate = {
        "lambda": str(a),
        "upper": str(height),
        "support_1e7": {str(q): int(row[q]) for q in np.r_[c.low, c.hi]},
        "trial_1e9": [round(float(t) * 1e9) for t in u],
    }
    out.mkdir()
    (out / "case.json").write_text(json.dumps(candidate, indent=2) + "\n")
    coords = (
        " ".join(
            f"{round(float(x) * 1e13)}:{round(float(y) * 1e13)}"
            for x, y in zip(c.x, c.y, strict=True)
        )
        + "\n"
    )
    (out / "case.gz").write_bytes(gzip.compress(coords.encode(), mtime=0))
    log("rounded", e, min(candidate["support_1e7"].values()), min(c.x), out)


def main():
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--probes", action="store_true")
    cli.add_argument("--original", action="store_true")
    args = cli.parse_args()
    args.out.mkdir()
    points = [(1.065, 0.09532), (1.072, 0.0969)]
    if args.probes:
        points += [
            (1.07, 0.09646),
            (1.074, 0.09736),
            (1.075, 0.09735),
            (1.076, 0.09785),
            (1.078, 0.0984),
            (1.08, 0.099),
            (1.085, 0.09932),
            (1.095, 0.10103),
            (1.10, 0.10236),
        ]
    with TemporaryDirectory() as folder:
        root = Path(folder)
        verify_raw(root, args.raw, None)
        setup(root)
        source = (WINDOW / "generate.py").read_text()
        if not args.original:
            source = once(
                source,
                "z = np.minimum(r, factor * w / L)",
                """v = factor * w / L
            clamp = v > r
            diff = h - S[q] - L
            if np.any(diff[clamp]<=0):raise ValueError("nonpositive clamp")
            r[clamp]=(factor[clamp]*(p[clamp]-w[clamp])+eps)/diff[clamp]
            z = np.minimum(r, v)""",
            )
            source = once(source, "1e-12), 0.05", "1e-27), 0.05")
        (root / "generate.py").write_text(source)
        sys.path.insert(0, str(root))
        for a, b in points:
            trial(a, b, args.out / str(round(1000 * a)))


if __name__ == "__main__":
    main()
