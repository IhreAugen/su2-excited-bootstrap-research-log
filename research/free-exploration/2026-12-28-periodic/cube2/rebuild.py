"""Generate the neutral graph and all face words on the two-period cube."""

from pathlib import Path
from hashlib import sha256
import subprocess
import os
import shlex
import sys
import gzip
from words import require, reduce

HERE = Path(__file__).resolve().parent


def pack(path, raw):
    with (
        path.open("xb") as out,
        gzip.GzipFile(filename="", fileobj=out, mode="wb", mtime=0, compresslevel=6) as f,
    ):
        f.write(raw)


def build(folder, tool, sanitize):
    if tool == "witness":
        original = HERE.parent / "slab" / "witness.cpp"
        code = original.read_text()
        for a, b, n in [
            ("x[0]%2*3+x[1]%3)*3+x[2]%3", "x[0]%2*2+x[1]%2)*2+x[2]%2", 1),
            ("f/27,(f/9)%3,(f/3)%3", "f/12,(f/6)%2,(f/3)%2", 1),
            ("288", "384", 2),
            ("54", "24", 2),
        ]:
            require(code.count(a) == n, ("witness", a))
            code = code.replace(a, b)
        src = folder / "witness.cpp"
        src.write_text(code)
    else:
        src = HERE / (tool + ".cpp")
    flags = (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    path = folder / tool
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *flags,
            src,
            "-o",
            path,
        ],
        check=True,
    )
    return path


def generate(folder, sanitize=False):
    def run(name, *args, stdin=None):
        return subprocess.check_output([build(folder, name, sanitize), *args], input=stdin)

    graph = run("graph", "44")
    census = run("count")
    require(census == (HERE / "census.txt").read_bytes(), "census")
    require(graph == gzip.decompress((HERE / "graph.txt.gz").read_bytes()), "graph")
    print("graph", sha256(graph).hexdigest(), flush=True)
    from validate import compare

    cuts = subprocess.check_output([folder / "graph", "44", "--corners"])
    require(cuts == gzip.decompress((HERE / "corners.gz").read_bytes()), "corner list")
    compare(HERE / "graph.txt.gz", corners=cuts)
    reps = run("shapes", "14")
    (folder / "reps").write_bytes(reps)
    cover = run("coverage", stdin=reps)
    print("covered", cover.decode().replace("\n", " / ").rstrip(" /"), flush=True)
    reduce(folder)
    feed = folder / "feed.in"
    weights = folder / "weights.csv"
    for path in (feed, weights):
        require(
            path.read_bytes() == gzip.decompress((HERE / (path.name + ".gz")).read_bytes()), path.name
        )
        print(path.name, sha256(path.read_bytes()).hexdigest(), flush=True)
    print(run("witness", folder / "reps", feed, weights).decode().strip())


if __name__ == "__main__":
    target = Path(sys.argv[1]).resolve()
    target.mkdir()
    generate(target, "--sanitize" in sys.argv)
