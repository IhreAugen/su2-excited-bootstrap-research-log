"""Replay the independent checks using Python 3.10+ and only the standard library.

Default: restore frozen norms and recompute costs plus controls.
--rebuild: also construct all coefficients directly and solve one uncompressed
geometry per template. --full: rebuild, then regenerate historical spin blocks.
No files in the checkout are opened for writing.
"""

import argparse
from collections import Counter
from fractions import Fraction
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
FILES = HERE / "evidence"
OLD = HERE.parent / "2026-12-26-gap"
BULK = HERE.parent / "2026-12-26-boundary" / "bulk"


def guard(ok, message):
    if not ok:
        raise ArithmeticError(message)


def run(module, *args, match=None, last=False, echo=True):
    argv = [sys.executable, "-BS", str(HERE / "check" / (module + ".py")), *map(str, args)]
    print("running", module, flush=True)
    result = subprocess.run(argv, text=True, stdout=subprocess.PIPE)
    if result.returncode:
        print(result.stdout, file=sys.stderr)
        result.check_returncode()
    output = result.stdout
    if last:
        output = output.splitlines()[-1] + "\n"
    if echo:
        print(output, end="", flush=True)
    if match is not None:
        saved = (FILES / (match + ".txt")).read_text()
        guard(output == saved, (module, "different output", output))
    return output


def check_pressure(lines):
    # Independent wave energy at each order vs the negative of the old pressure.
    computed = {
        int(p[1]): Fraction(p[-1]) for row in lines.splitlines() if (p := row.split()) and p[0] == "sum"
    }
    with (BULK / "energy.csv").open() as inp:
        reference = {
            int(r["n"]): -Fraction(r["P"])
            for r in csv.DictReader(inp)
            if r["kind"] == "all" and int(r["n"]) <= 6
        }
    guard(set(reference) == {2, 4, 6}, "pressure coverage")
    guard(all(x == reference.get(i, 0) for i, x in computed.items()), "pressure cross-check")
    print("energy and pressure agree through order six, excluding the finite belt")


def check_zeros(actual, expected):
    with actual.open() as a, expected.open() as b:
        guard(Counter(a) == Counter(b), "zero-channel mismatch")
    totals = Counter()
    for raw in actual.read_text().splitlines():
        i, task, spin, count, square = json.loads(raw)
        guard(count > 0 and Fraction(square) == 0, "not a zero channel")
        totals[i] += 1
    print("zero channels in", len(totals), "rows, total", sum(totals.values()))


def replay(path, rebuild, full):
    jobs, waves = path / "jobs.jsonl", path / "waves.jsonl"
    if rebuild:
        run("generate", 6, jobs, echo=False)
        run("solve", jobs, waves, "--direct", 6, echo=False)
    else:
        print("restoring frozen independent geometry and spin norms", flush=True)
        for f in (jobs, waves):
            with gzip.open(FILES / (f.name + ".gz")) as source:
                f.write_bytes(source.read())

    # Read the saved fingerprints and other comparison inputs only *after* the solve.
    hashes = {f: h for h, f in (s.split() for s in (FILES / "raw.sha256").read_text().splitlines())}
    for f in (jobs, waves):
        digest = sha256(f.read_bytes()).hexdigest()
        guard(digest == hashes[f.name], (f.name, "raw hash", digest))
        if rebuild:
            with gzip.open(FILES / (f.name + ".gz")) as source:
                guard(f.read_bytes() == source.read(), (f.name, "archive mismatch"))
        print(f.name, digest)
    for name in ("selftest", "geometry", "windows"):
        run(name, match=name)
    run("budget", jobs, waves, match="budget")
    if rebuild:
        run("plain", jobs, waves, match="plain", last=True)
    compared = run("compare", OLD / "clusters.txt", jobs, waves, match="compare")
    check_pressure(compared)
    if full:
        zero = path / "zeros.jsonl"
        run("by_spin", OLD, jobs, zero, waves, "--all", match="spin", last=True)
        check_zeros(zero, FILES / "zeros.jsonl")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--full", action="store_true")
    options = parser.parse_args()
    with TemporaryDirectory() as folder:
        replay(Path(folder), options.rebuild or options.full, options.full)
    print("completed", "full" if options.full else "rebuild" if options.rebuild else "ledger")
