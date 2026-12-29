"""Recheck a selected pressure and heat proof and, on request, rebuild its inputs."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
# (degree of trials, rounding safety increment for the vector proposal)
CASES = {"715": (7, 950), "716": (7, 175), "774": (8, 175)}


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", ROOT / (name + ".py"), *args])


def compare(name, target, *args):
    actual = run(name, *args)
    if actual != (ROOT / (target + ".txt")).read_bytes():
        raise ArithmeticError((name, "regenerated output", actual.decode()))
    print("PASS", name, flush=True)
    return actual.decode().splitlines()


def replay(opts):
    name = opts.case
    degree, safety = CASES[name]
    spec = ROOT / f"{name}.json"
    compare("caps8", "caps" + name, spec)
    proof = compare("proof", "proof" + name, spec)
    compare("ablate", "controls" + name, spec)
    if name != "715":
        compare("residual", "residual" + name, spec)
    if opts.alternate:
        if name != "715":
            compare("../eighth/rebuild_wave", "../eighth/wave" + str(degree), str(degree))
        result = compare("cross", "cross" + name, spec)[-1].split()
        line = next(i for i, s in enumerate(proof) if s.startswith("R T u full plus "))
        primary = proof[line + 1].split()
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
            compare("raw8", "raw" + name, path, spec)
        if opts.design:
            run("caps8", spec, "--design", temp / "new.gz")
            if gzip.decompress((temp / "new.gz").read_bytes()) != gzip.decompress(
                spec.with_suffix(".gz").read_bytes()
            ):
                print("Rebuilt weights passed the inequalities but differ from the archived ones.")
            else:
                print("PASS regenerated integer weights", flush=True)
            trial = temp / f"trials{name}.json"
            run("vectors", spec, str(degree), str(safety), trial)
            if json.loads(trial.read_bytes()) != json.loads((ROOT / trial.name).read_bytes()):
                print("Trial proposal changed. The proof above used the archived rational vector.")
            else:
                print("PASS regenerated trial vectors", flush=True)
            if degree == 8:
                sys.path.insert(0, str(ROOT.parent / "balance"))
                from propose import make

                booked = json.loads(spec.read_bytes())["route"]
                route = json.loads((ROOT / booked).read_bytes())
                found = make(*(float(route[key]) for key in ("budget", "ratio", "gap")))
                if found == route:
                    print("PASS regenerated route", flush=True)
                else:
                    print("New floating route differs. The proof used the archived route.")
    if opts.upstream:
        if degree == 8:
            subprocess.run(
                [sys.executable, "-BO", ROOT.parent / "eighth/replay16.py", "--upstream"],
                check=True,
            )
        elif name != "715":
            subprocess.run(
                [
                    sys.executable,
                    "-BO",
                    ROOT.parent / "eighth/replay_prefix.py",
                    "--prefix",
                    "--signs",
                ],
                check=True,
            )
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
    p.add_argument("--case", choices=tuple(CASES), default="715")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--raw", action="store_true")
    group.add_argument("--graph", type=Path)
    replay(p.parse_args())
