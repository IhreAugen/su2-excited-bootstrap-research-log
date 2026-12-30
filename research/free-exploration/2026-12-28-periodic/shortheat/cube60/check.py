"""Neutral C=(2,2,2) pressure at q<=60. Rebuild raw data in a disposable
directory by default. --raw DIR accepts a verified graph instead. --keep DIR
writes the regenerated graph to a new directory. No old source is edited.
"""

import argparse
import gzip
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
OLD = D / "cube2"
WINDOW = D / "window52"
NAMES = ("1065", "1072")


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError(("source changed", a))
    return s.replace(a, b)


def make(root):
    for stem in ["graph", "count"]:
        code = (OLD / (stem + ".cpp")).read_text()
        if stem == "graph":
            code = once(code, "cut==44", "cut==60")
            code = once(code, "energy(states[i])<=44", "energy(states[i])<=60")
        else:
            code = once(code, "limit=44;", "limit=60;")
        src = root / (stem + ".cpp")
        src.write_text(code)
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-O3",
                src,
                "-o",
                root / stem,
            ],
            check=True,
        )
    for name, cmd in [
        ("graph.txt.gz", ["graph", "60"]),
        ("corners.gz", ["graph", "60", "--corners"]),
        ("census.txt", ["count"]),
    ]:
        data = subprocess.check_output([root / cmd[0], *cmd[1:]])
        out = (
            gzip.compress(data, compresslevel=6, mtime=0)
            if name.endswith(".gz")
            else data
        )
        (root / name).write_bytes(out)
        print("generated", name, len(data), flush=True)


def verify_raw(root, raw, keep, *, checks=None):
    if checks is None:
        checks = json.loads((HERE / "geometry.json").read_text())
    if set(checks) != {"graph.txt.gz", "corners.gz", "census.txt"}:
        raise ValueError("inventory")
    if raw:
        for name in checks:
            shutil.copyfile(raw / name, root / name)
    else:
        make(root)
    for name, digest in checks.items():
        with (gzip.open if name.endswith(".gz") else open)(root / name, "rb") as f:
            actual = hashlib.file_digest(f, "sha256").hexdigest()
        if actual != digest:
            raise ArithmeticError((name, actual))
        print("verified", name, actual, flush=True)
    if keep:
        keep.mkdir()
        for name in checks:
            shutil.copyfile(root / name, keep / name)


def angles(root):
    code = once((OLD / "validate.py").read_text(), "if limit == 44:", "if limit == 60:")
    code = once(code, 'HERE.parent / "recouple"', f"Path({str(D / 'recouple')!r})")
    py = root / "angular.py"
    py.write_text(code)
    subprocess.run(
        [sys.executable, "-BOS", py, root / "graph.txt.gz", "60"], check=True
    )


def setup(root, *, gradient=False, cut=60):
    code = (WINDOW / "form.py").read_text()
    code = once(code, "D = HERE.parent", f"D = Path({str(D)!r})")
    code = once(code, "CUT = 52", f"CUT = {cut}")
    if gradient:
        code = once(code, "STAR = Q(3, 2)", "STAR = Q(19, 10)")
        code = once(code, "24 * Q(30931, 100000)", "24 * Q(50792, 100000)")
    (root / "form.py").write_text(code)
    shutil.copyfile(WINDOW / "rows52.py", root / "rows52.py")
    other = (WINDOW / "alternate.py").read_text()
    other = once(other, 'BASE.parent / "cube2"', f"Path({str(OLD)!r})")
    for pattern in ["h <= 52", "s > 52", "e > 52", "F(54, 4)", "L[54]"]:
        other = once(
            other, pattern, pattern.replace("52", str(cut)).replace("54", str(cut + 2))
        )
    other = once(other, "def rows(case, meta):", "def rows(case, meta, name):")
    other = once(other, 'BASE / "106.gz"', 'BASE / (name + ".gz")')
    if gradient:
        for arithmetic in ("F", "Q"):
            old = f"24 * {arithmetic}(30931, 100000))"
            new = f"24 * {arithmetic}(50792, 100000))"
            mid = " * den" if arithmetic == "F" else ""
            other = once(other, old + mid + " * 2 / 3", new + mid + " * 10 / 19")
    (root / "alternate.py").write_text(other)
    for name in NAMES:
        for ext in [".json", ".gz"]:
            shutil.copyfile(HERE / (name + ext), root / (name + ext))


def certify(root, alternate):
    sys.path.insert(0, str(root))
    from rows52 import check, input_data, cost, pairs

    if alternate:
        import alternate as alt
    print(
        "lambda b #low #high #rejected_if_scalar slack #levels projection room price net; floor x1e12",
        flush=True,
    )
    primary = {}
    for name in NAMES:
        key = input_data(name)
        if key[0] != Fraction(int(name), 1000):
            raise ArithmeticError(name)
        vals = check(key, pairs(name))
        vac = cost(key)
        primary[name] = vals, vac
        print(*key[:2], *vals, *vac, flush=True)
    if alternate:
        from rows52 import geometry

        geometry.cache_clear()
        mat, weights = alt.geometry(), alt.gram()
        print("exact high weights and independent polar/Gram calculations", flush=True)
        for name in NAMES:
            case = json.loads((root / (name + ".json")).read_text())
            count, slack = alt.rows(case, mat, name)
            val = alt.audit(case, weights)
            if val != list(primary[name][1][1:]) or slack <= 0:
                raise ArithmeticError(("alternate", name))
            print(name, count, slack, *val, flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    choice = cli.add_mutually_exclusive_group()
    choice.add_argument("--raw", type=Path)
    choice.add_argument("--keep", type=Path)
    cli.add_argument("--angles", action="store_true")
    cli.add_argument("--alternate", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as temp:
        root = Path(temp)
        verify_raw(root, args.raw, args.keep)
        if args.angles:
            angles(root)
        setup(root)
        certify(root, args.alternate)


if __name__ == "__main__":
    main()
