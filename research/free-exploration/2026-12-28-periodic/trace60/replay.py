"""Recheck the seventh-order proof and, on request, rebuild its inputs."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "715.json"


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", ROOT / (name + ".py"), *args])


def compare(name, target, *args):
    actual = run(name, *args)
    if actual != (ROOT / (target + ".txt")).read_bytes():
        raise ArithmeticError((name, "regenerated output", actual.decode()))
    print("PASS", name, flush=True)
    return actual.decode().splitlines()


def replay(opts):
    compare("caps8", "caps715", SPEC)
    proof = compare("proof", "proof715", SPEC)
    compare("ablate", "controls715", SPEC)
    if opts.alternate:
        result = compare("cross", "cross715", SPEC)[-1].split()
        primary = next(s.split() for s in proof if s.startswith("143/200 165/16 "))
        if (
            any(
                int(x) - int(y) not in [0, 1]
                for x, y in zip(primary[3:5], result[3:5], strict=True)
            )
            or primary[5:] != result[5:8]
            or proof[-1].split()[-1] != result[-1]
        ):
            raise ArithmeticError("different thermal bounds, margins or gap")
        print("PASS matched traces (ceil vs floor), margins and gap", flush=True)
    if opts.geometry:
        for key in ("covers", "flux"):
            compare(key, key)
    with TemporaryDirectory() as td:
        temp = Path(td)
        if opts.raw or opts.graph:
            sys.path.insert(0, str(ROOT.parent / "filters"))
            from rebuild import run as rebuild, compare as compare_graph, channels

            if opts.graph:
                path = opts.graph.resolve()
                compare_graph(path, temp)
            else:
                path = rebuild(temp, False)
                channels(temp, path)
            compare("raw8", "raw715", path, SPEC)
        if opts.design:
            run("caps8", SPEC, "--design", temp / "new.gz")
            if gzip.decompress((temp / "new.gz").read_bytes()) != gzip.decompress(
                SPEC.with_suffix(".gz").read_bytes()
            ):
                print("Rebuilt weights passed the inequalities but differ from the archived ones.")
            else:
                print("PASS regenerated integer weights", flush=True)
            trial = temp / "trials715.json"
            run("vectors", SPEC, "7", "950", trial)
            if json.loads(trial.read_bytes()) != json.loads((ROOT / trial.name).read_bytes()):
                print("Trial proposal changed. The proof above used the archived rational vector.")
            else:
                print("PASS regenerated trial vectors", flush=True)
    if opts.upstream:
        for key in ["window52", "balance"]:
            subprocess.run(
                [
                    sys.executable,
                    "-BO",
                    ROOT.parent / key / "replay.py",
                    "--upstream",
                    *(["--alternate"] if opts.alternate else []),
                ],
                check=True,
            )
            print("PASS upstream", key, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["geometry", "alternate", "design", "upstream"]:
        p.add_argument("--" + name, action="store_true")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--raw", action="store_true")
    group.add_argument("--graph", type=Path)
    replay(p.parse_args())
