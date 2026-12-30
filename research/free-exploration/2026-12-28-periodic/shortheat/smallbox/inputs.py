"""Parameters for the second geometry. Supply only the 384 isometries,
face incidence and local squared norms from highest-weight contractions.
No orbit label, orbit size or graph transition is used as input here.
"""

from pathlib import Path
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from tempfile import TemporaryDirectory
import subprocess
import sys
import os
import shlex

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "cube2"))
from validate import ENDS, MAPS, FACES, LEGS, local, verify


def prepare(path):
    with path.open("x") as out:
        for site, perms in enumerate(MAPS):
            for z in perms:
                inv = [z.index(k) for k in range(24)]
                verify(set(inv[e] for e in LEGS[0]) == set(LEGS[site]), "anchor")
                print(*inv, file=out)
        for pair in ENDS.values():
            print(*pair, file=out)
        for row in LEGS:
            print(*row, file=out)
        for paths, sites in FACES:
            print(*paths, *sites, file=out)
        # 8*10=80. Every input edge label is at most 7.
        for a, b in product(range(8), repeat=2):
            for rest in combinations_with_replacement(range(8), 4):
                x = (a, b) + rest
                if (
                    sum(n * (n + 2) for n in x) > 76
                    or sum(x) % 2
                    or 2 * max(x) > sum(x)
                ):
                    continue
                for s, t in product((-1, 1), repeat=2):
                    if a + s < 0 or b + t < 0:
                        continue
                    v = local(a, b, s, t, rest) * F(a + 1, a + s + 1)
                    print(
                        a,
                        b,
                        *rest,
                        int(s > 0),
                        int(t > 0),
                        v.numerator,
                        v.denominator,
                        file=out,
                    )
    print("independent local norms", local.cache_info().currsize, flush=True)


def run(raw, cut, neutral=False):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        tab = root / "highest.txt"
        prepare(tab)
        exe = root / "audit"
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                HERE / "audit.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        subprocess.run([exe, tab, str(cut), str(int(neutral))], cwd=raw, check=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), int(sys.argv[2]), sys.argv[3:] == ["--neutral"])
