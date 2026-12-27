"""Reproduce comparisons in a fresh directory, without writing the source tree."""

from pathlib import Path
import argparse
import gzip
import os
import shlex
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def same(a, b):
    if a != b:
        raise ValueError("different bytes")


def run(*cmd):
    return subprocess.run(cmd, stdout=subprocess.PIPE, check=True).stdout


def tests(opt):
    with tempfile.TemporaryDirectory() as tmp:
        for task in ["dominance", "heat", "negative"] + (
            ["channels", "schur", "local"] if opt.full else []
        ):
            buf = run(sys.executable, "-BOS", HERE / (task + ".py"))
            same(buf, (HERE / (task + ".txt")).read_bytes())
            print("PASS", task, flush=True)
        if opt.full or opt.sanitize:
            compiler = shlex.split(os.environ.get("CXX", "c++"))
            for flags in ([["-O3"]] if opt.full else []) + (
                [["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]]
                if opt.sanitize
                else []
            ):
                for method in ("count", "edges"):
                    binary = Path(tmp) / method
                    run(
                        *compiler,
                        "-std=c++17",
                        "-Wall",
                        "-Wextra",
                        *flags,
                        HERE / (method + ".cpp"),
                        "-o",
                        binary,
                    )
                    if method == "count":
                        same(run(binary), (HERE / "census.txt").read_bytes())
                    else:
                        same(run(binary, "32"), gzip.decompress((HERE / "graph.txt.gz").read_bytes()))
                    print("PASS", method, *flags, flush=True)
        if opt.design:
            path = Path(tmp) / "low-weights"
            run(sys.executable, "-BO", HERE / "design.py", path)
            print(
                "All new proposals passed dominance. Same bytes as archive:",
                path.read_bytes() == gzip.decompress((HERE / "weights.txt.gz").read_bytes()),
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for arg in ["full", "sanitize", "design"]:
        ap.add_argument("--" + arg, action="store_true")
    tests(ap.parse_args())
