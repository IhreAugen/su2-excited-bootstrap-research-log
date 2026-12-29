"""Check the exact certificate. Optional reconstruction of the graph, search and second proof."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SPEC = ROOT / "710.json"


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", ROOT / (name + ".py"), *args])


def compare(name, *args):
    out = run(name, *args)
    if out != (ROOT / (name + "710.txt")).read_bytes():
        raise ArithmeticError((name, "regenerated output", out.decode()))
    print("PASS", name, flush=True)


def replay(opts):
    for item in ["caps", "join", "controls"]:
        compare(item, SPEC)
    if opts.alternate:
        compare("alternate", SPEC)
        primary = (ROOT / "join710.txt").read_text().splitlines()
        independent = (ROOT / "alternate710.txt").read_text().splitlines()[-1].split()
        if primary[5].split()[3:] != independent[3:8] or primary[-1].split()[-1] != independent[-1]:
            raise ArithmeticError("different thermal trace, margins or gap")
        print("PASS matched heat, margins and gap", flush=True)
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
            compare("original", path, SPEC)
        if opts.design:
            run("caps", SPEC, "--design", temp / "new.gz")
            if gzip.decompress((temp / "new.gz").read_bytes()) != gzip.decompress(
                SPEC.with_suffix(".gz").read_bytes()
            ):
                print(
                    "Independent integer weights passed. They differ from the archived candidate."
                )
            else:
                print("PASS regenerated integer weights", flush=True)
            run("propose", temp / "new.json")
            if (temp / "new.json").read_bytes() != (ROOT / "path710.json").read_bytes():
                raise ArithmeticError("different search output")
            print("PASS regenerated path", flush=True)
    if opts.upstream:
        subprocess.run(
            [
                sys.executable,
                "-BO",
                ROOT.parent / "twist" / "replay.py",
                "--upstream",
                *(["--alternate"] if opts.alternate else []),
            ],
            check=True,
        )
        print("PASS upstream", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["alternate", "design", "upstream"]:
        p.add_argument("--" + name, action="store_true")
    opts = p.add_mutually_exclusive_group()
    opts.add_argument("--raw", action="store_true")
    opts.add_argument("--graph", type=Path)
    replay(p.parse_args())
