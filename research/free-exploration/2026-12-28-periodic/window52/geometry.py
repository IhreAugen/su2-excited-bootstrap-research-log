"""Reproduce the neutral cube at q <= 52 and check the orbits from highest weights.

Use the predecessor's sources verbatim except for their literal cutoff. Build in
a disposable tree. Neither the old 44 data nor the supplied 52 data are edited.
"""

import argparse
import gzip
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "cube2"


def replace_one(s, a, b):
    if s.count(a) != 1:
        raise ValueError(a)
    return s.replace(a, b)


def rebuild(folder):
    for filename in ("graph", "count"):
        source = (OLD / (filename + ".cpp")).read_text()
        if filename == "graph":
            source = replace_one(source, "cut==44", "cut==52")
            source = replace_one(source, "energy(states[i])<=44", "energy(states[i])<=52")
        else:
            source = replace_one(source, "limit=44;", "limit=52;")
        temp = folder / (filename + ".cpp")
        temp.write_text(source)
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-O3",
                temp,
                "-o",
                folder / filename,
            ],
            check=True,
        )
    for key, cmd in [
        ("graph.txt.gz", ["graph", "52"]),
        ("corners.gz", ["graph", "52", "--corners"]),
        ("census.txt", ["count"]),
    ]:
        data = subprocess.check_output([folder / cmd[0], *cmd[1:]])
        target = (HERE / key).read_bytes()
        if data != (gzip.decompress(target) if key.endswith(".gz") else target):
            raise ValueError(key)
        print("match", key, len(data), flush=True)


def independent(folder):
    code = (OLD / "validate.py").read_text()
    code = replace_one(code, "if limit == 44:", "if limit == 52:")
    code = replace_one(
        code, "HERE = Path(__file__).resolve().parent", "HERE = Path(sys.argv[1]).resolve().parent"
    )
    path = folder / "weights52.py"
    path.write_text(code)
    subprocess.run([sys.executable, "-BS", path, HERE / "graph.txt.gz", "52"], check=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--only", choices=["rebuild", "independent"])
    args = cli.parse_args()
    with TemporaryDirectory() as temp:
        for routine in [rebuild, independent]:
            if args.only is None or routine.__name__ == args.only:
                routine(Path(temp))
