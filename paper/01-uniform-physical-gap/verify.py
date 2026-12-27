"""Replay Paper I with Python 3.10+ and its standard library.

Default re-prices unrounded archived squares. --full also regenerates
the two series from the model, expands product links, and compares
each spin block. The only optional permanent write is --save FILE.
"""

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import audit
from bounds import check, evaluate
from ledger import analyze

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "research" / "free-exploration"
CAS = BASE / "2026-12-26-gap"
WAVE = BASE / "2026-12-27-independent"
RAW = WAVE / "evidence"


def tool(name, *args):
    print("Running", name, flush=True)
    argv = [sys.executable, "-BS", str(WAVE / "check" / (name + ".py")), *map(str, args)]
    result = subprocess.run(argv, text=True, stdout=subprocess.PIPE)
    if result.returncode:
        print(result.stdout, file=sys.stderr)
        result.check_returncode()
    print(result.stdout.strip().splitlines()[-1], flush=True)
    return result.stdout


def casimir(ledger):
    print("Running full Casimir recursion", flush=True)
    with ledger.open("xb") as out:
        subprocess.run([sys.executable, "-BS", str(CAS / "clusters.py")], stdout=out, check=True)


def restore(path):
    with gzip.open(RAW / (path.name + ".gz")) as src:
        return src.read()


def compare_raw(jobs, waves, archive):
    hashes = {
        name: key for key, name in (s.split() for s in (RAW / "raw.sha256").read_text().splitlines())
    }
    for f in jobs, waves:
        blob = f.read_bytes()
        check(sha256(blob).hexdigest() == hashes[f.name] and blob == restore(f), ("raw input", f.name))
    check(archive.read_bytes() == (CAS / "clusters.txt").read_bytes(), "Casimir archive")
    print("Both ledgers match their saved files.", flush=True)


def excluded_terms(file):
    items = Counter()
    for s in file.read_text().splitlines():
        row, task, sigma, n, square = json.loads(s)
        check(n > 0 and F(square) == 0, "zero-channel list")
        items[row] += 1
    return len(items), sum(items.values())


def calculate(folder, full):
    jobs, waves, archive = [folder / s for s in ("jobs.jsonl", "waves.jsonl", "clusters.txt")]
    if full:
        tool("generate", 6, jobs)
        tool("solve", jobs, waves, "--direct", 6)
        casimir(archive)
    else:
        print("Loading frozen geometry and Haar squares. Use --full to regenerate both series.")
        for f in jobs, waves:
            f.write_bytes(restore(f))
        archive.write_bytes((CAS / "clusters.txt").read_bytes())
    totals, info = analyze(jobs, waves)
    result = evaluate(totals)
    result["geometry"] = info
    audit.audit(result, archive)
    print("Independent integer checks passed.", flush=True)
    compare_raw(jobs, waves, archive)
    tool("selftest")
    if full:
        run = tool("geometry").splitlines()
        for side in (6, 7):
            counts = info["roots"].copy()
            if side == 6:
                counts[-1] -= 10
            check(f"rooted torus counts {side} {counts}" in run, ("direct periodic count", side))
        print(*run[:2], sep="\n")
        out = tool("plain", jobs, waves)
        check(out.splitlines()[-1] == (RAW / "plain.txt").read_text().strip(), "uncompressed run")
        out = tool("compare", archive, jobs, waves)
        for line in out.splitlines():
            if line.startswith(("excess rows", "rows with different")):
                print(line)
        zero = folder / "zeros.jsonl"
        tool("by_spin", CAS, jobs, zero, waves, "--all")
        check(
            Counter(zero.read_text().splitlines())
            == Counter((RAW / "zeros.jsonl").read_text().splitlines()),
            "zero spin mismatch",
        )
    else:
        zero = RAW / "zeros.jsonl"
    print("Zero channels (rows, blocks)", excluded_terms(zero))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument(
        "--save", type=Path, help="write a new JSON certificate instead of testing the frozen one"
    )
    options = parser.parse_args()
    with TemporaryDirectory() as tmp:
        data = calculate(Path(tmp), options.full)
    print("Geometry", data["geometry"])
    print("Outward-rounded constants", *data["rounded"])
    for r, record in [("hand", data["analytic"]), *data["weighted"].items()]:
        print(r, record["status"], "lower bound in thousandths", record.get("floor_thousandths", "-"))
    if options.save:
        with options.save.open("x") as out:
            json.dump(data, out, indent=2)
            print(file=out)
    else:
        check(
            json.loads((HERE / "certificate.json").read_text()) == data,
            "published certificate mismatch",
        )
        print("Published certificate verified.", flush=True)


if __name__ == "__main__":
    main()
