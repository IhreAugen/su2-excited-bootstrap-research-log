"""Measure a signed lift graph, using separate random streams for diagnostics."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "neutral"))
from torus_run import geometry

# L, seed, total open time, burn, saved records, stride, Haar start, layers
CASES = {
    "tiny": (6, 180012, 8, 4, 3, 1, 0, 2),
    "pilot": (6, 180013, 8, 80, 24, 3, 1, 2),
}
for L, T, samples in [(6, 8, 384), (6, 16, 256), (8, 8, 320), (8, 16, 160), (10, 8, 224)]:
    for i, name in enumerate("ab"):
        CASES[f"s{L}t{T}{name}"] = (L, 182000+100*L+2*T+i, T, 1000, samples, 6, i, 3)


def start(program, folder, name):
    args = CASES[name]
    path = folder/(name+".csv")
    partial = folder/(name+".partial")
    if path.exists():
        raise FileExistsError(path)
    print("starting", name, *args, flush=True)
    now = time.monotonic()
    with partial.open("xb") as out, (folder/(name+".log")).open("xb") as log:
        subprocess.run([str(program.resolve()), *map(str, args)], input=geometry(args[0]),
                       stdout=out, stderr=log, check=True)
    partial.rename(path)
    print("finished", name, "seconds", round(time.monotonic()-now, 2), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--program", type=Path)
    parser.add_argument("--compiler", default="clang++")
    parser.add_argument("out", type=Path)
    parser.add_argument("names", choices=tuple(CASES), nargs="+")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        program = args.program
        if program is None:
            program = Path(tmp)/"graphs"
            subprocess.run([args.compiler, "-O3", "-std=c++17", str(HERE/"graphs.cpp"),
                            "-o", str(program)], check=True)
        for name in args.names:
            start(program, args.out, name)


if __name__ == "__main__":
    main()
