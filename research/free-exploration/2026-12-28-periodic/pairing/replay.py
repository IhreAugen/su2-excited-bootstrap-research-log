"""Rebuild graded moments, including an independent trace implementation if requested."""

from tempfile import TemporaryDirectory
from pathlib import Path
import sys
import os
import shlex
import subprocess
import argparse
from io import StringIO
from shift import HERE, source, archive, need, frozen, parse


def compile_kernel(d, name, sanitized=False):
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    flags = shlex.split(os.environ.get("CPPFLAGS", ""))
    links = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        flags += ["-isystem", "/opt/homebrew/include"]
        links += ["-L/opt/homebrew/lib"]
    flags += ["-std=c++17", "-Wall", "-Wextra"]
    flags += (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitized
        else ["-O3"]
    )
    mode = {"coord": ["-DMONOMIALS"], "all": ["-DWHOLE_WORD"], "parts": [], "response": []}[name]
    src = HERE / ("response.cpp" if name == "response" else "meet.cpp")
    out = d / (name + ("-san" if sanitized else ""))
    subprocess.run([*cxx, *flags, *mode, src, *links, "-lgmpxx", "-lgmp", "-o", out], check=True)
    return out


def kernels(k, opt):
    feed = frozen("feed.in").splitlines(keepends=True)[: len(source(k))]
    expected = archive(k).splitlines(keepends=True)
    need(len(feed) == len(expected), "length")
    with TemporaryDirectory() as d:
        for name in ("parts", "coord", "response", "all"):
            if opt.full and (name != "all" or k == 5):
                tool = compile_kernel(Path(d), name)
                got = subprocess.check_output([tool, str(k)], input=b"".join(feed))
                need(got == b"".join(expected), name)
                print("PASS", name, len(expected), flush=True)
            if opt.sanitize:
                tool = compile_kernel(Path(d), name, True)
                sample = [
                    0,
                    1,
                    2,
                    3,
                    4,
                    12,
                    17,
                    23,
                    len(feed) // 4,
                    len(feed) // 2,
                    len(feed) - 2,
                    len(feed) - 1,
                ]
                got = subprocess.check_output([tool, str(k)], input=b"".join(feed[i] for i in sample))
                need(got == b"".join(expected[i] for i in sample), name)
                for bad in (b"0 0 2 1 2 3 3 1 2 3 3\n", b"0 0 2 1 2 3 4 1 2 3 5\n"):
                    proc = subprocess.run([tool, str(k)], input=bad, capture_output=True)
                    need(
                        proc.returncode == 2 and not proc.stdout and b"Sanitizer" not in proc.stderr,
                        "bad input",
                    )
                print("PASS sanitized", name, len(sample), flush=True)


def perturb(k):
    data = archive(k).decode()
    items = data.splitlines()
    # Move mass to a different admissible energy without changing the column sum.
    x = "2:24:-1/2592"
    need(x in items[1], "example")
    for old, new in [(x, "2:22:-1/2592"), (x, "2:24:1/2592"), (x, x + " " + x)]:
        try:
            parse(StringIO(data.replace(old, new, 1)), k)
        except ArithmeticError:
            continue
        raise ArithmeticError("modified word accepted")
    print("PASS three damaged moment tables", flush=True)


def run(k, opt):
    data = subprocess.check_output([sys.executable, "-BOS", HERE / "shift.py", str(k)])
    name = "inverse.txt" if k == 5 else "inverse6.txt"
    need(data == (HERE / name).read_bytes(), "moments")
    print("PASS", data.decode().splitlines()[0], flush=True)
    perturb(k)
    if opt.alternate:
        subprocess.run([sys.executable, "-BO", HERE / "transform.py", str(k)], check=True)
    if opt.full or opt.sanitize:
        kernels(k, opt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("alternate", "full", "sanitize"):
        parser.add_argument("--" + key, action="store_true")
    parser.add_argument("--order", type=int, choices=(5, 6), default=5)
    options = parser.parse_args()
    run(options.order, options)
