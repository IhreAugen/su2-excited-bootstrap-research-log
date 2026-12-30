"""Signed multiplicities for a closed multiset of C plaquettes.
This program performs no word integration and reads no target energy.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, subprocess, lzma, os, shlex

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "cube2"
sys.path.insert(0, str(C))
import words
import moments


def need(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def kraw(n, j):
    return sum((-1) ** i * comb(n, i) * comb(3 - n, j - i) for i in range(j + 1))


def flux(faces):
    s = 0
    for f in faces:
        base, axis = divmod(f, 3)
        if base & ~(4 >> axis) == 0:
            s ^= 1 << axis
    return s


def count(src):
    fs = words.squares()
    book = defaultdict(Counter)
    with Path(src).open() as f:
        for line in f:
            n, st, *faces = map(int, line.split())
            if n > 14:
                break
            need(n == len(faces) and n % 2 == 0 and 384 % st == 0)
            w = tuple(fs[h] for h in faces)
            need(
                all(y % 2 == 0 for y in Counter(abs(e) for a in w for e in a).values())
            )
            book[words.canonical(w)][flux(faces).bit_count()] += 384 // st
    for w, hist in sorted(book.items(), key=lambda r: (len(r[0]), r[0])):
        mult = []
        for j in range(4):
            k = sum(m * kraw(h, j) for h, m in hist.items())
            q = comb(3, j)
            need(k % q == 0, "orbit")
            mult.append(k // q)
        yield tuple(z for p in w for z in p), mult


def shapes(root):
    exe = root / "shapes"
    raw = root / "reps"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-O3",
            C / "shapes.cpp",
            "-o",
            exe,
        ],
        check=True,
    )
    with raw.open("xb") as f:
        subprocess.run([exe, "14"], stdout=f, check=True)
    return raw


def agree(path, data):
    need(path.read_text() == data, path.name)


def signed(raw):
    result = []
    for i, (old, (w, m), (n, mult)) in enumerate(
        zip(moments.feed(), count(raw), moments.weights(), strict=True)
    ):
        need(m[0] == mult and tuple(map(int, old.split())) == (i, 0, n, *w), "word", i)
        result.append(m)
    return result


def logs(values):
    data = [defaultdict(Q) for _ in range(4)]
    with lzma.open(C / "waves.xz") as f:
        for i, (line, cmd, coef) in enumerate(
            zip(f, moments.feed(), values, strict=True)
        ):
            n = int(cmd.split()[2])
            key, *fields = line.split()
            need(int(key) == i, "index")
            for field in fields:
                a, e, c = field.decode().split(":")
                a, e, c = int(a), int(e), Q(c)
                need(0 < a <= n - a <= 7 and c)
                for j, m in enumerate(coef):
                    if m:
                        data[j][a, n - a, e] += m * c
    for j, rows in enumerate(data):
        output = "".join(
            f"{a} {b} {e} {w}\n" for (a, b, e), w in sorted(rows.items()) if w
        )
        agree(C / "moments.txt" if not j else HERE / f"m{j}.txt", output)
        print("matched connected coefficients", j, output.count("\n"))


def main():
    with TemporaryDirectory() as d:
        raw = shapes(Path(d))
        a = signed(raw)
        agree(HERE / "signed7.txt", "".join(" ".join(map(str, r)) + "\n" for r in a))
        print(
            "words", len(a), "signed sums", *map(sum, zip(*a, strict=True)), flush=True
        )
        logs(a)


if __name__ == "__main__":
    main()
