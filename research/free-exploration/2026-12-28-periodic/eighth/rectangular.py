"""Generate and independently count the two additional orders on the short torus."""

from pathlib import Path
import argparse
import os
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SLAB = HERE.parent / "slab"
sys.path.insert(0, str(SLAB))
from reduce import reduce, require  # noqa: E402


def compile_one(work, name, sanitize):
    text = (SLAB / (name + ".cpp")).read_text()
    changes = {
        "shapes": [("n<=14", "n<=17")],
        "enumerate": [("long long,15", "long long,18"), ("limit<=14", "limit<=17")],
        "witness": [("n<=14", "n<=17")],
    }
    for a, b in changes[name]:
        require(text.count(a) == 1, (name, a))
        text = text.replace(a, b)
    source = work / (name + ".cpp")
    source.write_text(text)
    tool = work / name
    flags = (
        ["-g", "-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    subprocess.run(
        [*shlex.split(os.environ.get("CXX", "c++")), "-std=c++17", *flags, source, "-o", tool],
        check=True,
    )
    return tool


def generate(work, sanitize=False):
    work = work.resolve()
    work.mkdir(exist_ok=True, parents=True)
    shapes, audit, witness = [
        compile_one(work, name, sanitize) for name in ("shapes", "enumerate", "witness")
    ]
    with (work / "all.txt").open("xb") as f:
        subprocess.run([shapes, "17"], stdout=f, check=True)
    subprocess.run([audit, work / "all.txt", "17"], check=True)
    for n in (16, 17):
        d = work / str(n)
        d.mkdir()
        with (work / "all.txt").open("rb") as src, (d / "reps").open("xb") as f:
            for line in src:
                if int(line.split()[0]) == n:
                    f.write(line)
        reduce(d, 17)
        subprocess.run([witness, d / "reps", d / "feed.in", d / "weights.csv"], check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--sanitize", action="store_true")
    opt = p.parse_args()
    generate(opt.root, opt.sanitize)
