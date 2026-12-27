"""Replay the exact checks. --full adds a fresh path proposal and independent Arb checks."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess

BASE = Path(__file__).resolve().parent


def run(name, *args, compare=True):
    output = subprocess.check_output(
        [sys.executable, "-BO" if name == "interval" else "-BOS", name + ".py", *args], cwd=BASE
    )
    if compare and output != (BASE / (name + ".txt")).read_bytes():
        raise RuntimeError(("different output", name, output.decode()))
    print("verified", name, "stored log" if compare else "new data", flush=True)


def main(full):
    for program in ("check", "entry", "tests"):
        run(program)
    if full:
        run("interval")
        with TemporaryDirectory() as work:
            target = Path(work) / "proposal.json"
            run("design", target, compare=False)
            fresh = json.loads(target.read_text())
            stored = json.loads((BASE / "paths.json").read_text())
            names = ["start", "finish", "cap", "gap"]
            if [[c[k] for k in names] for c in fresh] != [[c[k] for k in names] for c in stored]:
                raise ValueError("changed claim list")
            for program in ("check", "interval"):
                run(program, target, compare=False)
            print(
                "new and archived witnesses identical",
                target.read_bytes() == (BASE / "paths.json").read_bytes(),
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true")
    main(ap.parse_args().full)
