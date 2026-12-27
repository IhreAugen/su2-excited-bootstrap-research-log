"""Verify harmonic products, pressure and connected Gram coefficients."""

import argparse
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from pathlib import Path
import gzip
import subprocess
import sys
from build import HERE, compile_tool

SLAB = HERE.parent / "slab"


def guard(cond, what):
    if not cond:
        raise ValueError(what)


def rotor(degree):
    # Direct characters of one plaquette. E_n = n(n+2), W_{n,n+1}=1/2.
    wave = [[Q(0)] * (degree + 2) for _ in range(degree + 1)]
    wave[0][0] = Q(1)
    p = [Q(0)] * (degree + 1)
    for m in range(1, degree + 1):
        p[m] = wave[m - 1][1] / 2
        for j in range(1, m + 1):
            v = (wave[m - 1][j - 1] + wave[m - 1][j + 1]) / 2
            wave[m][j] = (v - sum(p[i] * wave[m - i][j] for i in range(2, m + 1))) / (j * (j + 2))
    # Convolution logarithm by the ordinary Taylor expansion log(1+x).
    rest = {
        (i, j): sum(a * b for a, b in zip(wave[i], wave[j], strict=True))
        for i in range(1, degree)
        for j in range(1, degree + 1 - i)
    }
    logn = {k: Q() for k in rest}
    v = {(0, 0): Q(1)}
    for exponent in range(1, degree // 2 + 1):
        t = {}
        for (i, j), a in rest.items():
            for (k, m), b in v.items():
                if i + j + k + m <= degree and a * b:
                    pair = (i + k, j + m)
                    t[pair] = t.get(pair, Q()) + a * b
        for pair, b in t.items():
            logn[pair] += (-1) ** (exponent + 1) * b / exponent
        v = t
    src, answer = [], []
    for d in range(2, degree + 1, 2):
        src.append([d, 0, d] + [1, 2, -3, -4] * d)
        answer.append([d, p[d]] + [logn[j, d - j] for j in range(1, 1 + d // 2)])

    def lines(data):
        return "".join(" ".join(map(str, w)) + "\n" for w in data).encode()

    return lines(src), lines(answer)


def archived(folder, name):
    return gzip.decompress((folder / name).read_bytes())


def selected(s, indices):
    a = s.splitlines(keepends=True)
    return b"".join(a[i] for i in indices)


def renamed(feed):
    # Apply a bijection of unsigned labels, invert some link variables,
    # and reverse all face cycles. Preserve equal plaquette multiplicities.
    lines = []
    for raw in feed.splitlines():
        i, d, n, *u = map(int, raw.split())
        y = []
        for j in range(n):
            for e in reversed(u[4 * j : 4 * j + 4]):
                y.append((61 - abs(e)) * (-1 if e > 0 else 1) * (-1 if e % 2 else 1))
        lines.append(" ".join(map(str, [i, d, n, *y])) + "\n")
    return "".join(lines).encode()


def run(work, sanitize, sample):
    word, gram = rotor(16)
    feed = archived(SLAB, "feed.txt.gz")
    pressure = archived(SLAB, "eleven.txt.gz")
    buf = archived(HERE, "sample.txt.gz")
    values = archived(HERE, "pressure.txt.gz")
    if sample:
        rows = [0, 1, 2, 7, 17, 33, 50, 70, 107, 185, 299, 410, 411]
        feed, pressure = selected(feed, rows), selected(pressure, rows)
        buf, values = selected(buf, [0, 9, 18]), selected(values, [0, 9, 18])
    for name in ("propagate", "trace_gram", "trace"):
        exe = compile_tool(work, name, sanitize)
        if name != "trace":
            opts = [exe] + (["--gram"] if name == "propagate" else [])
            for case, raw, out in [
                ("one face", word, gram),
                ("slab", feed, pressure),
                ("renamed", renamed(word), gram),
            ]:
                guard(subprocess.check_output(opts, input=raw) == out, (name, case))
        if name != "trace_gram":
            guard(subprocess.check_output([exe], input=buf) == values, (name, "fourteen"))
        if name == "propagate":
            small = selected(feed, [0, len(feed.splitlines()) // 2, -1])
            check = selected(pressure, [0, len(feed.splitlines()) // 2, -1])
            guard(subprocess.check_output([exe, "--gram"], input=renamed(small)) == check, "labels")
            for line in [
                "0 0 2 1 2 3 4 1 2 3 5",
                "0 0 2 1 1 3 4 1 1 3 4",
                "0 0 17",
                "0 0 2 1 2 3 61 1 2 3 61",
            ]:
                test = subprocess.run([exe], input=line.encode(), capture_output=True, cwd=work)
                guard(test.returncode and not test.stdout, "malformed")
        print("PASS", name, "sanitized", sanitize, flush=True)
    print("slab log rows", len(feed.splitlines()), "degree-14 pressures", len(buf.splitlines()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true", help="all 412 and 19 rows")
    cli.add_argument(
        "--sanitize", action="store_true", help="also test representatives under ASan and UBSan"
    )
    opt = cli.parse_args()
    with TemporaryDirectory() as d:
        run(Path(d), False, not opt.full)
        if opt.sanitize:
            run(Path(d), True, True)
    sys.exit(0)
