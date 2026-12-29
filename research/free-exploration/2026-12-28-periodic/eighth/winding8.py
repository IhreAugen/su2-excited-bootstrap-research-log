"""Resolve magnetic classes by orbit before coalescing identical Haar integrals."""

import argparse
from collections import Counter, defaultdict
import gzip
from io import BytesIO
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "twist"))
from charges import wind, require, squares, canonical  # noqa: E402


def archive(degree, src, name):
    if degree == 16:
        return (src / "generated" / "16" / name).read_bytes()
    require(degree == 17, "degree")
    return gzip.decompress((HERE / "seventeen" / ("short-" + name + ".gz")).read_bytes())


def regroup(work):
    src = (HERE / "encode.cpp").read_text().split("int main(")[0]
    body = (HERE.parent / "twist" / "stacks.cpp").read_text()
    require(body.count("n <= 15") == 1, "cutoff")
    (work / "stacks.cpp").write_text(src + body.replace("n <= 15", "n <= 17"))
    tool = work / "stacks"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-O3",
            "-std=c++17",
            work / "stacks.cpp",
            "-o",
            tool,
        ],
        check=True,
    )
    return tool


def independent(data, degree):
    # All translated stacks must agree; re-encode every charged orbit using the Python search.
    cells = squares()
    seen = defaultdict(Counter)
    for line in BytesIO(data):
        n, s, *f = map(int, line.split())
        require(n == degree == len(f) and 0 < s <= 288 and not 288 % s, "stabilizer")
        require(min(f) >= 0 and max(f) < 54, "faces")
        k = wind(f)
        if k:
            code = tuple(a for p in canonical(tuple(cells[x] for x in f)) for a in p)
            seen[code][k] += 288 // s
    return seen


def calculate(src, degree, tool, cross):
    data = archive(degree, src, "reps")
    feed = BytesIO(archive(degree, src, "feed.in"))
    weights = BytesIO(archive(degree, src, "weights.csv"))
    require(next(weights).strip() == b"id,n,multiplicity", "header")
    tab = BytesIO(subprocess.check_output([tool], input=data))
    other = independent(data, degree) if cross else {}
    rows, mixed, count = {}, 0, 0
    totals = [0, 0, 0]
    for i, (a, b, c) in enumerate(zip(feed, weights, tab, strict=True)):
        k, zero, n, word = a.split(None, 3)
        sid, d, m = map(int, b.split(b","))
        t, x, y, z, rep = c.split(None, 4)
        group = tuple(map(int, [x, y, z]))
        require(i == int(k) == sid and zero == b"0" and int(t) == int(n) == d == degree, "index")
        require(
            word == rep and min(group) >= 0 and sum(group) == m > 0 and not group[1] % 2, "mass"
        )
        if cross:
            v = other.pop(tuple(map(int, word.split())), Counter())
            require((v[1], v[2]) == group[1:], "independent signs")
        if group[1] + group[2]:
            rows[i] = group[1:]
        mixed += sum(a > 0 for a in group) >= 2
        for k, c in enumerate(group):
            totals[k] += c
        count += 1
    require(not other and count > 0, "lost words")
    print(degree, count, len(rows), mixed, *totals, flush=True)
    return "".join(f"{i} {j} {k}\n" for i, (j, k) in rows.items())


def run(src, dest=None, cross=False):
    print("degree words charged mixed instances_zero one both")
    with TemporaryDirectory() as name:
        exe = regroup(Path(name))
        for n in [16, 17]:
            result = calculate(src, n, exe, cross)
            f = f"charges{n}.txt"
            if dest is not None:
                with (dest / f).open("x") as out:
                    out.write(result)
            else:
                require(result == (HERE / "sixteen" / f).read_text(), f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("src", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--cross", action="store_true")
    opts = p.parse_args()
    run(opts.src, opts.out, opts.cross)
