"""Regenerate pressure data for the 2 x 3 x 3 torus from oriented faces."""

from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
import csv
import argparse
import sys
import subprocess
from coefficient import report, demand, content, HERE
from extend import generate, reduce

sys.path[:0] = [str(HERE.parent / p) for p in ("spinors", "fullgram", "fifth")]
from build import compile_tool  # noqa: E402
from inputs5 import frozen  # noqa: E402
from seventh import prepare  # noqa: E402


def merged(name):
    extension = content(
        {"reps": "orbits14.txt.gz", "feed.in": "feed14.txt.gz", "weights.csv": "weights14.csv"}[name]
    )
    return frozen(name) + (extension.partition(b"\n")[2] if name == "weights.csv" else extension)


def geometry(root, sanitize):
    generate(root, sanitize)
    for src, name in (
        ("reps", "orbits15.txt.gz"),
        ("feed.in", "feed15.txt.gz"),
        ("weights.csv", "weights15.csv"),
    ):
        demand((root / "15" / src).read_bytes() == content(name), src)
    work = root / "14"
    demand((work / "reps").read_bytes() == merged("reps"), "geometry prefix")
    reduce(work, 14)
    for name in ("feed.in", "weights.csv"):
        demand((work / name).read_bytes() == merged(name), name)
    subprocess.run(
        [root / "witness", work / "reps", work / "feed.in", work / "weights.csv"], check=True
    )
    print("matched geometry and orientations", flush=True)


def shared(work):
    prepare(work)
    seen = {}
    with (work / "feed.in").open("rb") as words, (work / "resolvent.out").open("rb") as values:
        for row, out in zip(words, values, strict=True):
            k, s = row.split(maxsplit=1)
            i, q, *_ = out.split()
            demand(i == k and s not in seen, "cube words")
            seen[s] = q
    skip = set()
    for w, v in zip(
        content("feed14.txt.gz").splitlines(keepends=True),
        content("pressure14.txt.gz").splitlines(),
        strict=True,
    ):
        i, key = w.split(maxsplit=1)
        j, q = v.split()
        demand(i == j, "short keys")
        if key in seen:
            demand(seen[key] == q, "overlap between geometries")
            skip.add(i)
    print("shared words", len(skip), flush=True)
    return skip


def solve(root, sanitize, skip, alltrace):
    for name in ("propagate", "trace"):
        tool = compile_tool(root, name, sanitize)
        for order in (15, 14):
            inp = content(f"feed{order}.txt.gz").splitlines(keepends=True)
            raw = content(f"pressure{order}.txt.gz").splitlines(keepends=True)
            if sanitize:
                indices = [0, len(inp) // 2, len(inp) - 1]
            elif order == 14 and name == "trace" and not alltrace:
                indices = [i for i, r in enumerate(inp) if r.split(maxsplit=1)[0] not in skip]
            else:
                indices = range(len(inp))
            got = subprocess.check_output([tool], input=b"".join(inp[i] for i in indices))
            demand(got == b"".join(raw[i] for i in indices), (name, order))
            print("exact", name, order, len(indices), "sanitized", sanitize, flush=True)


def prefixes():
    columns = [content(f).splitlines(keepends=True) for f in ("feed14.txt.gz", "pressure14.txt.gz")]
    lo = int(columns[0][0].split()[0])
    with (HERE / "prefixes.csv").open() as f:
        for row in csv.DictReader(f):
            a, b = int(row["first"]), int(row["last"])
            demand(
                b >= a >= lo and b - a + 1 == int(row["count"]) and int(row["exit"]) == 143,
                "interruption",
            )
            for key, v in zip(("input_sha256", "output_sha256"), columns, strict=True):
                demand(
                    sha256(b"".join(v[a - lo : b - lo + 1])).hexdigest() == row[key], (row["job"], key)
                )
            print("checkpoint", row["job"], a, b, flush=True)


def quick():
    prefixes()
    for d in (14, 15):
        output = StringIO()
        with redirect_stdout(output):
            report(d)
        demand(output.getvalue() == (HERE / f"result{d}.txt").read_text(), "coefficient")
        print(
            output.getvalue().splitlines()[0],
            sha256(content(f"pressure{d}.txt.gz")).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for flag in ("geometry", "full", "sanitize", "all-trace"):
        ap.add_argument("--" + flag, action="store_true")
    opt = ap.parse_args()
    quick()
    with TemporaryDirectory() as d:
        root = Path(d)
        skip = shared(root / "cross")
        if opt.geometry or opt.full:
            geometry(root, opt.sanitize)
        if opt.full:
            solve(root, False, skip, opt.all_trace)
        if opt.sanitize:
            solve(root, True, skip, True)
