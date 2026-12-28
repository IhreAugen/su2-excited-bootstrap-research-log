"""Cubic three-torus geometry, direct orbit census and common signed trace words."""

from rectangular import HERE, SLAB, require
from pathlib import Path
from collections import Counter
import argparse
import os
import shlex
import subprocess


def compile_one(root, name, sanitize=False):
    path = HERE / (name + ".cpp")
    if name == "witness":
        src = (SLAB / "witness.cpp").read_text()
        for a, b, n in [
            ("55>", "82>", 2),
            ("std::abs(e)<=54", "e>=-81 && e<=81", 1),
            ("f<54", "f<81", 1),
            ("x[0]%2", "x[0]%3", 1),
            ("n<=14", "n<=17", 1),
            ("288", "1296", 2),
            ("std::uint64_t taken", "__uint128_t taken", 1),
            ("std::uint64_t(1)<<", "__uint128_t(1)<<", 1),
            ("while(reps>>n>>st){", 'while(reps>>n>>st){must(n>=2 && n<=17,"degree");', 1),
        ]:
            require(src.count(a) == n, ("audit patch", a))
            src = src.replace(a, b)
        path = root / "witness.cpp"
        path.write_text(src)
    exe = root / (name + ("_san" if sanitize else ""))
    opts = (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *opts,
            path,
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


def encode(exe, d, n, length):
    with (d / "reps").open("rb") as src, (d / "codes").open("xb") as target:
        subprocess.run([exe, str(length), str(n)], stdin=src, stdout=target, check=True)
    with (
        (d / "codes").open("rb") as raw,
        (d / "weights.csv").open("x") as weights,
        (d / "feed.in").open("xb") as feed,
    ):
        print("id,n,multiplicity", file=weights)
        for i, line in enumerate(raw):
            count, w = line.split(b" ", 1)
            require(int(count) > 0 and len(w.split()) == 4 * n, "code")
            print(i, n, int(count), sep=",", file=weights)
            feed.write(f"{i} 0 {n} ".encode() + w)


def audit(tool, d):
    subprocess.run([tool, d / "reps", d / "feed.in", d / "weights.csv"], check=True)


def entries(folder, n):
    seen = {}
    with (folder / "feed.in").open("rb") as f:
        for k, line in enumerate(f):
            i, d, b, word = line.split(b" ", 3)
            require(word not in seen and int(b) == n and int(i) == k and d == b"0", "key")
            seen[word] = k
    require(seen, "empty")
    return seen


def union(short, cube, n):
    # Same literal canonical word => the same connected polynomial. Multiplicities stay separate.
    a = entries(short, n)
    b = entries(cube, n)
    count = Counter()
    with (cube / "match.csv").open("x") as match, (cube / "extra.in").open("xb") as extra:
        for word in b:
            if word in a:
                print("A", a[word], file=match)
                count["A"] += 1
            else:
                print("B", count["B"], file=match)
                extra.write(f"{count['B']} 0 {n} ".encode() + word)
                count["B"] += 1
    print(n, len(a), len(b), "common", count["A"], "additional", count["B"], flush=True)


def generate(root, short=None, sanitize=False):
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    create, count, pack, check = [
        compile_one(root, x, sanitize) for x in ("cubes", "count3", "encode", "witness")
    ]
    with (root / "all").open("xb") as f:
        subprocess.run([create, "17"], stdout=f, check=True)
    subprocess.run([count, root / "all"], check=True)
    for n in (14, 15, 16, 17):
        d = root / str(n)
        d.mkdir()
        with (root / "all").open("rb") as src, (d / "reps").open("xb") as out:
            for line in src:
                if int(line.split(b" ", 1)[0]) == n:
                    out.write(line)
        encode(pack, d, n, 3)
        audit(check, d)
        if short and n >= 16:
            union(short / str(n), d, n)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--short", type=Path)
    p.add_argument("--sanitize", action="store_true")
    a = p.parse_args()
    generate(a.root, a.short, a.sanitize)
