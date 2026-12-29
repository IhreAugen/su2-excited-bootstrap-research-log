"""Recheck a selected pressure and heat proof and, on request, rebuild its inputs."""

import argparse
from fractions import Fraction
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
# (degree of trials, rounding safety increment for the vector proposal)
CASES = {
    "715": (7, 950),
    "716": (7, 175),
    "774": (8, 175),
    "770": (8, 175),
    "774s": (8, 175),
    "775": (8, 45),
}


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", ROOT / (name + ".py"), *args])


def compare(name, target, *args):
    actual = run(name, *args)
    if actual != (ROOT / (target + ".txt")).read_bytes():
        raise ArithmeticError((name, "regenerated output", actual.decode()))
    print("PASS", name, flush=True)
    return actual.decode().splitlines()


def verify_case(opts, name, graph):
    degree, safety = CASES[name]
    spec = ROOT / f"{name}.json"
    data = json.loads(spec.read_bytes())
    # The overlap is a theorem input, checked here against the previous result.
    a = Fraction(data["left"])
    earlier = {
        "774s": ("770", Fraction(77, 100), Fraction(1, 80)),
        "775": ("774s", Fraction(387, 500), Fraction(1, 150)),
    }
    if name in earlier:
        predecessor, end, bound = earlier[name]
        if a != end or verify_case(opts, predecessor, graph) != (end, bound):
            raise ArithmeticError("missing overlap")
        print("PASS overlap at", a, flush=True)
    else:
        with (ROOT.parent / "twist/table.csv").open() as f:
            prior = {Fraction(row["R"]): Fraction(row["gap"]) for row in csv.DictReader(f)}
        bound = prior[a]
        if bound <= 0:
            raise ArithmeticError("unverified starting value")
    # The shorter 774s interval uses exactly the same positive operator data.
    cap_name, cap_spec = name, spec
    if name == "774s":
        cap_name, cap_spec = "774", ROOT / "774.json"
        previous = json.loads(cap_spec.read_bytes())
        changed = {key: data[key] for key in ("times", "route", "left")}
        if data != (previous | changed) or a < Fraction(previous["left"]):
            raise ArithmeticError("operator inputs changed")
    compare("caps8", "caps" + cap_name, cap_spec)
    proof = compare("proof", "proof" + name, spec)
    answer = Fraction(proof[-1].split()[-1])
    if not 0 < answer <= bound:
        raise ArithmeticError("insufficient earlier bound")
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
    if graph is not None:
        compare("raw8", "raw" + cap_name, graph, cap_spec)
    with TemporaryDirectory() as td:
        temp = Path(td)
        if opts.design:
            run("caps8", spec, "--design", temp / "new.gz")
            if gzip.decompress((temp / "new.gz").read_bytes()) != gzip.decompress(
                cap_spec.with_suffix(".gz").read_bytes()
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
    return Fraction(data["R"]), answer


def replay(opts):
    name = opts.case
    degree = CASES[name][0]
    if opts.geometry:
        for key in ("covers", "flux"):
            compare(key, key)
    with TemporaryDirectory() as td:
        temp = Path(td)
        path = None
        if opts.raw or opts.graph:
            sys.path.insert(0, str(ROOT.parent / "filters"))
            from rebuild import run as rebuild, compare as compare_graph, channels

            if opts.graph:
                path = opts.graph.resolve()
                compare_graph(path, temp)
            else:
                path = rebuild(temp, False)
                channels(temp, path)
        verify_case(opts, name, path)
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
